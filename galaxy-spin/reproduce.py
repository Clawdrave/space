#!/usr/bin/env python3
"""Recompute every number, table and figure of the galaxy spin study from the files in data/.

    pip install -r requirements.txt
    python reproduce.py

Works offline and takes about a minute. It writes numbers.json, tables/, figures/ and
paper/numbers.tex (the numbers quoted in both papers).
"""

import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import plots
import spinlib as S
from scipy import stats

ROOT = Path(__file__).resolve().parent
DATA, TABLES = ROOT / "data", ROOT / "tables"
FIELDS = ["GOODS-S", "UDS", "A2744", "COSMOS", "GOODS-N", "NEP", "EGS"]
Z_BINS = [(0, 0.5), (0.5, 1.5), (1.5, 3)]
NEAR_BINS = [(0, 0.05), (0.05, 0.10), (0.10, 0.20), (0.20, 9)]
SOUTH, NORTH = ["GOODS-S", "UDS", "A2744"], ["GOODS-N", "EGS", "NEP"]


def jwst(d):
    """The seven deep fields."""
    off = d[~d.on_published_list]
    out = {"all": S.share(d), "beyond z=1": S.share(d[d.z > 1])}
    out["fields"] = {f: S.share(d[d.field == f]) for f in FIELDS}
    centre = {f: S.unit(d.ra[d.field == f].mean(), d.dec[d.field == f].mean()) for f in FIELDS}
    out["angle from GOODS-S"] = {f: float(np.degrees(np.arccos(min(1, centre[f] @ centre["GOODS-S"])))) for f in FIELDS}
    cuts = {
        "main": off,
        "six other fields": off[off.field != "GOODS-S"],
        "no North Ecliptic Pole": off[off.field != "NEP"],
    }
    cuts |= {f"z {a} to {b}": off[(off.z > a) & (off.z <= b)] for a, b in Z_BINS}
    with ThreadPoolExecutor(3) as pool:
        out["predicted excess toward GOODS-S"] = dict(zip(cuts, pool.map(S.joint, cuts.values())))
    pole = S.axis_from_galactic(0, -90)
    out["dipole along the South Galactic Pole"] = out["predicted excess toward GOODS-S"]["main"]["along"](
        np.r_[0, pole]
    )
    a, b = S.share(off[off.field.isin(SOUTH)]), S.share(off[off.field.isin(NORTH)])
    out["south minus north"] = [a["share"] - b["share"], float(np.hypot(a["err"], b["err"]))]
    out["redshifts"] = {
        "measured": int((d.z_kind == "spec").sum()),
        "none": int(d.z.isna().sum()),
        "beyond3": int((d.z > 3).sum()),
    }
    g = out["fields"]["GOODS-S"]
    out["GOODS-S against the claim"] = {
        "p_fixed": float(stats.binomtest(g["cw"], g["N"], S.CLAIM).pvalue),
        "sigma_both": (S.CLAIM - g["share"]) / float(np.hypot(S.CLAIM_ERR, g["err"])),
    }
    return out


def looser(d):
    off = d[~d.on_published_list]
    return {"all": S.share(d), "goods_s": S.share(d[d.field == "GOODS-S"]), "main": S.joint(off)}


def plain(d, own):
    """Directions from a fixed formula (tools/plain_direction.py), with no trained network."""
    mean = d[["plain_short", "plain_long"]].mean(axis=1)
    same = np.sign(d.plain_short) * np.sign(d.plain_long) >= 0
    out = {}
    for t in (0.2, 0.3, 0.4, 0.5):
        k = d[(mean.abs() > t) & same & mean.notna()].copy()
        k["network"], k["spin"] = k.spin, np.sign(mean[k.index]).astype(int)
        off = k[~k.on_published_list]
        agree = float((off.spin == off.network).mean())  # a wrong direction dilutes any real lean
        out[f"score above {t}"] = {
            "agree": float((k.spin == k.network).mean()),
            "share": S.share(k),
            "goods_s": S.share(k[k.field == "GOODS-S"]),
            "main": S.joint(off, nmock=1000, dilution=2 * agree - 1),
        }
    out["own choice of galaxies"] = {"all": S.share(own), "goods_s": S.share(own[own.field == "GOODS-S"])}
    return out


def published(p):
    """Do we see the directions printed in the 2025 paper?"""
    m = p[p.counted_in_paper]
    clear, seen = m[m.clear_to_network], m[m.blind_visual_spin != 0]
    unclear = m[~m.clear_to_network]
    return {
        "n": len(m),
        "cw": int((m.published_spin > 0).sum()),
        "ccw": int((m.published_spin < 0).sum()),
        "network_same": int((clear.network_spin == clear.published_spin).sum()),
        "network": len(clear),
        "visual_same": int((seen.blind_visual_spin == seen.published_spin).sum()),
        "visual": len(seen),
        "unclear": len(unclear),
        "unclear_cw": int((unclear.published_spin > 0).sum()),
    }


def listing(d):
    """Which clear GOODS-S spirals are on the published list, and which are missing?"""
    g = d[d.field == "GOODS-S"]
    out = {}
    for name, k in (("whole field", g), ("area the paper could use", g[g.in_colour_area])):
        t = [[int(((k.on_published_list == a) & (k.spin == b)).sum()) for b in (1, -1)] for a in (True, False)]
        out[name] = {"listed": t[0], "missing": t[1], "p": float(stats.fisher_exact(t)[1])}
    k = g[g.in_colour_area & g.z.notna()]
    X = k[["mag", "r50_arcsec", "axis_ratio", "z"]]
    X = np.c_[(k.spin > 0).astype(float), (X - X.mean()) / X.std()]
    y = k.on_published_list.values.astype(float)
    for name, x in (("direction alone", X[:, :1]), ("with brightness, size, tilt and redshift", X)):
        b, e = S.logit(x, y)
        out["odds, " + name] = {
            "odds": float(np.exp(b[1])),
            "p": float(2 * stats.norm.sf(abs(b[1] / e[1]))),
            "n": len(k),
        }
    return out


def code(d, m):
    """The public Ganalyzer code, as written and with one line changed."""
    out = {}
    for tag, col in (("as written", "code_views"), ("one line changed", "code_views_fixed")):
        V = S.views(d[col])
        shown = d.spin.values[:, None] * np.array([1] * 4 + [-1] * 4)
        ok = V == shown
        out[f"clear spirals, {tag}"] = S.even_sky((ok & (shown > 0)).sum(1), (ok & (shown < 0)).sum(1))
        V = S.views(m[col])
        out[f"whole mosaic, {tag}"] = S.even_sky((V > 0).sum(1), (V < 0).sum(1))
        a, b = V[:, 0], V[:, 4]
        out[f"one view, {tag}"] = {
            "real": [int((a > 0).sum()), int((a < 0).sum())],
            "mirrored": [int((b > 0).sum()), int((b < 0).sum())],
            "exact_opposites": float((a == -b)[(a != 0) | (b != 0)].mean()),
        }
    base = out["whole mosaic, as written"]["share"]
    out["chance of 158 to 105"] = {
        k: float(stats.binomtest(158, 263, q).pvalue) for k, q in (("even", 0.5), ("with the lean of the code", base))
    }
    return out


def nearby(d):
    """164,375 spirals over both hemispheres, mostly within redshift 0.25."""
    cuts = {"all": d} | {f"z {a} to {b}" if b < 9 else f"z above {a}": d[(d.z >= a) & (d.z < b)] for a, b in NEAR_BINS}
    cuts |= {"measured redshifts": d[d.z.notna() & d.z_is_spec], "estimated redshifts": d[d.z.notna() & ~d.z_is_spec]}
    with ThreadPoolExecutor(3) as pool:
        out = dict(zip(cuts, pool.map(S.sky, cuts.values())))
    axes = {
        "CMB dipole": S.axis_from_galactic(264, 48),
        "CMB quadrupole and octupole": S.axis_from_galactic(250, 60),
        "Galactic pole": S.axis_from_galactic(0, 90),
        "Longo 2011": S.axis_from_galactic(52, 68.5),
        "Shamir 2022 (DESI)": S.unit(63, -39),
        "Shamir 2021 (DECaLS)": S.unit(57, -10),
        "GOODS-S": S.GOODS_S,
    }
    out["along known axes"] = {k: out["all"]["along"](v) for k, v in axes.items()}
    deep = S.sky(d[d.z < 0.085], nmock=200)
    out["Longo axis at z < 0.085"] = [*deep["along"](axes["Longo 2011"]), deep["N"]]
    k = S.unit(d.ra, d.dec) @ S.GOODS_S > np.cos(np.radians(10))
    out["within 10 degrees of GOODS-S"] = {
        "N": int(k.sum()),
        "share": float((d.spin[k] > 0).mean()),
        "err": float(0.5 / np.sqrt(k.sum())),
    }
    s, n = [(d.spin[h] > 0).mean() for h in (d.dec < 0, d.dec >= 0)], [(d.dec < 0).sum(), (d.dec >= 0).sum()]
    out["south minus north"] = [float(s[0] - s[1]), float(0.5 * np.sqrt(1 / n[0] + 1 / n[1]))]
    a, b = np.array([229900, 228461]), np.array([411808, 416925])  # Shamir 2022, hemisphere counts
    out["south minus north, Shamir 2022"] = [
        float(a[0] / a.sum() - b[0] / b.sum()),
        float(0.5 * np.sqrt(1 / a.sum() + 1 / b.sum())),
    ]
    return out


def human_bias(g):
    """Same SDSS galaxies, judged by people and by a mirror-symmetric network (Jia et al. 2023)."""
    out = {}
    for who, k in g.groupby("judge"):
        s = k.spin.values.astype(float)
        fits = [S.SkyFit(k.ra.values, k.dec.values, constant=c).solve(s) for c in (False, True)]
        out[who] = {
            "N": len(k),
            "share": float((s > 0).mean()),
            "dipole_only": [fits[0]["A"], fits[0]["sigma"]],
            "with_constant": [fits[1]["A"], fits[1]["sigma"]],
        }
    return out


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items() if k != "along"}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    return (
        round(float(x), 6)
        if isinstance(x, (float, np.floating)) and abs(x) > 1e-3
        else float(f"{x:.3g}")
        if isinstance(x, (float, np.floating))
        else x
    )


def main():
    start = time.time()
    spirals = pd.read_csv(DATA / "jwst_spirals.csv", dtype={"code_views": str, "code_views_fixed": str})
    mosaic = pd.read_csv(DATA / "mosaic_objects.csv", dtype={"code_views": str, "code_views_fixed": str})
    near = pd.read_csv(DATA / "nearby_spirals.csv.gz")
    r = {"claim": {"cw": S.CLAIM_CW, "ccw": S.CLAIM_CCW, "share": S.CLAIM, "err": S.CLAIM_ERR}}
    r["jwst"] = jwst(spirals)
    r["looser cut"] = looser(pd.read_csv(DATA / "jwst_spirals_looser_cut.csv"))
    r["plain method"] = plain(spirals, pd.read_csv(DATA / "jwst_plain_method_only.csv"))
    r["published list"] = published(pd.read_csv(DATA / "published_list_check.csv"))
    r["on and off the list"] = listing(spirals)
    r["public code"] = code(spirals, mosaic)
    r["nearby"] = nearby(near)
    r["human bias"] = human_bias(pd.read_csv(DATA / "galaxy_zoo1_demo.csv.gz"))
    r = clean(r)
    (ROOT / "numbers.json").write_text(json.dumps(r, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(f"numbers done after {time.time() - start:.0f} s")
    plots.tables(r, TABLES)
    plots.macros(r, ROOT / "paper" / "numbers.tex")
    plots.figures(r, near, ROOT / "figures")
    j, n = r["jwst"], r["nearby"]["all"]
    e = j["predicted excess toward GOODS-S"]["main"]
    print(
        f"deep fields: {j['all']['N']:,} spirals, {100 * j['all']['share']:.1f} ± {100 * j['all']['err']:.1f}% clockwise"
    )
    print(
        f"excess toward GOODS-S: {100 * e['E']:+.1f} ± {100 * e['sE']:.1f} points (claim: +10.1 ± {100 * S.CLAIM_ERR:.1f})"
    )
    print(f"nearby sky: {n['N']:,} spirals, dipole {n['A']:.4f} ± {n['err']:.4f}, below {n['limit']:.4f} (95%)")
    print(f"all done in {time.time() - start:.0f} s")


if __name__ == "__main__":
    main()
