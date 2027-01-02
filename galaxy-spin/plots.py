"""Tables, figures and LaTeX numbers, all made from the results in numbers.json.

Colours are Okabe-Ito blue and orange, which stay distinct for colour-blind readers and in grey.
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

BLUE, ORANGE, INK, SOFT, GRID = "#0072B2", "#D55E00", "#1b1b1b", "#555555", "#d9d9d9"
LONG = {
    "GOODS-S": "GOODS-S",
    "UDS": "UDS",
    "A2744": "Abell 2744",
    "COSMOS": "COSMOS",
    "GOODS-N": "GOODS-N",
    "NEP": "North Ecliptic Pole",
    "EGS": "EGS",
}
Z = ["z 0 to 0.5", "z 0.5 to 1.5", "z 1.5 to 3"]
NEAR = ["z 0 to 0.05", "z 0.05 to 0.1", "z 0.1 to 0.2", "z above 0.2"]
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.titlesize": 9.5,
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.edgecolor": SOFT,
        "svg.hashsalt": "galaxy-spin",
        "pdf.fonttype": 42,
    }
)


def pct(x, d=1):
    return f"{100 * x:.{d}f}"


# ---------- tables ----------
def tables(r, folder):
    folder.mkdir(exist_ok=True)
    j = r["jwst"]
    rows = [
        {
            "field": LONG[f],
            "degrees_from_goods_s": round(j["angle from GOODS-S"][f]),
            "spirals": v["N"],
            "clockwise": v["cw"],
            "counterclockwise": v["ccw"],
            "clockwise_percent": pct(v["share"]),
            "error": pct(v["err"]),
        }
        for f, v in j["fields"].items()
    ]
    v = j["all"]
    rows.append(
        {
            "field": "All seven",
            "degrees_from_goods_s": "",
            "spirals": v["N"],
            "clockwise": v["cw"],
            "counterclockwise": v["ccw"],
            "clockwise_percent": pct(v["share"]),
            "error": pct(v["err"]),
        }
    )
    save(rows, folder / "deep_fields.csv")
    cuts = dict(j["predicted excess toward GOODS-S"])
    cuts["looser cut from the first plan"] = r["looser cut"]["main"]
    cuts |= {"plain method, " + k: v["main"] for k, v in r["plain method"].items() if "main" in v}
    save(
        [
            {
                "sample": k,
                "spirals": v["N"],
                "excess_points": pct(v["E"]),
                "error": pct(v["sE"]),
                "overall_lean": pct(v["M"]),
                "lean_error": pct(v["sM"]),
                "dipole": pct(v["A"]),
                "dipole_from_chance": pct(v["A_noise"]),
                "dipole_p": round(v["pA"], 3),
                "sigma_from_10_points": round(v["sigma_fixed"], 1),
                "sigma_from_claim_with_its_error": round(v["sigma_both"], 1),
            }
            for k, v in cuts.items()
        ],
        folder / "predicted_excess.csv",
    )
    save(
        [
            {
                "sample": k,
                "spirals": v["N"],
                "clockwise_percent": pct(v["share"], 2),
                "dipole": f"{v['A']:.4f}",
                "error": f"{v['err']:.4f}",
                "dipole_from_chance": f"{v['A_noise']:.4f}",
                "p": round(v["p"], 3),
                "limit_95": f"{v['limit']:.4f}",
            }
            for k, v in r["nearby"].items()
            if isinstance(v, dict) and "limit" in v
        ],
        folder / "nearby_sky.csv",
    )
    save(
        [
            {"axis": k, "dipole": f"{v[0]:+.4f}", "error": f"{v[1]:.4f}"}
            for k, v in r["nearby"]["along known axes"].items()
        ],
        folder / "nearby_axes.csv",
    )
    save(
        [
            {"test": k, "even_sky_reads_percent_clockwise": pct(v["share"]), "low": pct(v["lo"]), "high": pct(v["hi"])}
            for k, v in r["public code"].items()
            if "lo" in v
        ],
        folder / "public_code.csv",
    )


def save(rows, path):
    pd.DataFrame(rows).to_csv(path, index=False, lineterminator="\n")


# ---------- figures ----------
def tidy(ax, title=None):
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.grid(axis="x", color=GRID, lw=0.7)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)
    if title:
        ax.set_title(title, loc="left", weight="bold")


def point(ax, x, y, e, claim=False, **k):
    ax.errorbar(
        x,
        y,
        xerr=e,
        fmt="D" if claim else "o",
        ms=6,
        lw=1.8,
        color=ORANGE if claim else BLUE,
        mec="white",
        mew=0.8,
        **k,
    )


def fields_panel(ax, r, title, text=True):
    j = r["jwst"]
    rows = [("2025 claim, GOODS-S", r["claim"]["share"], r["claim"]["err"], r["claim"]["cw"] + r["claim"]["ccw"], True)]
    rows += [(LONG[f], v["share"], v["err"], v["N"], False) for f, v in j["fields"].items()]
    rows.append(("All seven fields", j["all"]["share"], j["all"]["err"], j["all"]["N"], False))
    ys = [0, -1.4, -2.4, -3.4, -4.4, -5.4, -6.4, -7.4, -8.8]
    for (name, s, e, n, claim), y in zip(rows, ys):
        point(ax, 100 * s, y, 100 * e, claim)
        if text:
            ax.text(
                1.02,
                y,
                f"{100 * s:.1f} ± {100 * e:.1f}%   {n:,}",
                transform=ax.get_yaxis_transform(),
                va="center",
                color=SOFT,
                fontsize=8,
            )
    ax.axvline(50, color=INK, lw=1)
    ax.axvline(100 * r["claim"]["share"], color=ORANGE, lw=1, ls=(0, (4, 3)))
    ax.set_yticks(ys, [q[0] for q in rows])
    ax.set_ylim(-9.4, 0.7)
    ax.set_xlim(40, 65)
    ax.set_xlabel("Share spinning clockwise (%)")
    tidy(ax, title)


def excess_panel(ax, r, title):
    p, c = r["jwst"]["predicted excess toward GOODS-S"], r["claim"]
    rows = [
        ("2025 claim", c["share"] - 0.5, c["err"], True),
        ("Main test", p["main"]["E"], p["main"]["sE"], False),
        ("Six other fields", p["six other fields"]["E"], p["six other fields"]["sE"], False),
    ]
    rows += [(k.replace("z ", "z = ").replace(" to ", "–"), p[k]["E"], p[k]["sE"], False) for k in Z]
    ys = [0, -1.4, -2.4, -3.8, -4.8, -5.8]
    for (name, e, s, claim), y in zip(rows, ys):
        point(ax, 100 * e, y, 100 * s, claim)
    ax.axvline(0, color=INK, lw=1)
    ax.axvline(100 * (c["share"] - 0.5), color=ORANGE, lw=1, ls=(0, (4, 3)))
    ax.set_yticks(ys, [q[0] for q in rows])
    ax.set_ylim(-6.4, 0.7)
    ax.set_xlim(-14, 16)
    ax.set_xlabel("Clockwise excess toward GOODS-S (points),\nfrom galaxies not on the 2025 list")
    tidy(ax, title)


def near_panel(ax, r, title):
    n = r["nearby"]
    rows = [("All", n["all"])] + [
        (name, n[k]) for name, k in zip(("z < 0.05", "z = 0.05–0.10", "z = 0.10–0.20", "z > 0.20"), NEAR)
    ]
    ys = [0, -2.0, -3.0, -4.0, -5.0]
    for (name, v), y in zip(rows, ys):
        ax.plot(
            [100 * v["lo"], 100 * v["hi"]],
            [y, y],
            color=GRID,
            lw=9,
            solid_capstyle="butt",
            label="95% of random skies" if y == 0 else None,
        )
        point(ax, 100 * v["A"], y, 100 * v["err"], label="Measured" if y == 0 else None)
        ax.plot(
            [100 * v["limit"]] * 2, [y - 0.3, y + 0.3], color=INK, lw=1.6, label="95% upper limit" if y == 0 else None
        )
    ax.set_yticks(ys, [q[0] for q in rows])
    ax.set_ylim(-5.6, 0.8)
    ax.set_xlim(-0.12, 3)
    ax.set_xlabel("Size of the dipole (points)")
    ax.legend(frameon=False, fontsize=7.5, loc="upper right", bbox_to_anchor=(1.04, 1.02), handlelength=1.6)
    tidy(ax, title)


def sky_panel(fig, spec, near, title):
    """Clockwise share in 25-degree circles, drawn in units of the coin-toss error."""
    from spinlib import unit

    ax = fig.add_subplot(spec, projection="mollweide")
    lon, lat = np.radians(np.linspace(-179, 179, 120)), np.radians(np.linspace(-89, 89, 60))
    g = np.stack(np.meshgrid(lon, lat), -1).reshape(-1, 2)
    centre = unit(np.degrees(-g[:, 0]) + 180, np.degrees(g[:, 1]))
    x, s = unit(near.ra, near.dec).astype(np.float32), near.spin.values.astype(np.float32)
    z = np.full(len(g), np.nan)
    for i in range(0, len(g), 400):
        w = (centre[i : i + 400].astype(np.float32) @ x.T) > np.cos(np.radians(12.5))
        n = w.sum(1)
        ok = n > 400
        z[i : i + 400][ok] = (w[ok] @ s) / np.sqrt(n[ok])
    ramp = LinearSegmentedColormap.from_list("spin", [ORANGE, "#f2f2f2", BLUE])
    im = ax.pcolormesh(lon, lat, np.ma.masked_invalid(z.reshape(60, 120)), cmap=ramp, vmin=-4, vmax=4, rasterized=True)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    ax.set_title(title, loc="left", weight="bold")
    c = fig.colorbar(im, ax=ax, orientation="horizontal", shrink=0.6, pad=0.04, aspect=28)
    c.set_label("More counterclockwise        (coin-toss sigma)        more clockwise", fontsize=8)
    c.outline.set_visible(False)


def list_panel(ax, r, title):
    t = r["on and off the list"]["area the paper could use"]
    for y, (name, (a, b)) in zip(
        (0, -1, -2.3),
        (
            ("On the 2025 list", t["listed"]),
            ("Missing from it", t["missing"]),
            ("Together", [t["listed"][i] + t["missing"][i] for i in (0, 1)]),
        ),
    ):
        n = a + b
        ax.barh(y, 100 * a / n - 0.3, color=BLUE, height=0.62)
        ax.barh(
            y,
            100 * b / n - 0.3,
            left=100 * a / n + 0.3,
            color=ORANGE,
            height=0.62,
            hatch="///",
            edgecolor="white",
            lw=0,
        )
        ax.text(2, y, f"{a} clockwise", color="white", va="center", fontsize=8, weight="bold")
        ax.text(
            98,
            y,
            f"{b} counter",
            color=INK,
            va="center",
            ha="right",
            fontsize=8,
            weight="bold",
            bbox={"fc": "white", "ec": "none", "pad": 1.2, "alpha": 0.9},
        )
    ax.axvline(50, color=INK, lw=1)
    ax.set_yticks((0, -1, -2.3), ("On the 2025 list", "Missing from it", "Together"))
    ax.set_xlim(0, 100)
    ax.set_xlabel("Share of clear GOODS-S spirals (%)")
    tidy(ax, title)
    ax.grid(False)


def code_panel(ax, r, title):
    c = r["public code"]
    rows = [
        (a + b, c[k], k)
        for a, b, k in (
            ("Clear spirals,\n", "as written", "clear spirals, as written"),
            ("", "one line changed", "clear spirals, one line changed"),
            ("Whole mosaic,\n", "as written", "whole mosaic, as written"),
            ("", "one line changed", "whole mosaic, one line changed"),
        )
    ]
    ys = (0, -1, -2.4, -3.4)
    for (name, v, k), y in zip(rows, ys):
        m = 100 * v["share"]
        ax.errorbar(
            m,
            y,
            xerr=[[m - 100 * v["lo"]], [100 * v["hi"] - m]],
            fmt="o" if "changed" in k else "s",
            ms=6,
            lw=1.8,
            color=BLUE if "changed" in k else ORANGE,
            mec="white",
            mew=0.8,
        )
    ax.axvline(50, color=INK, lw=1)
    ax.set_yticks(ys, [q[0] for q in rows])
    ax.set_ylim(-4, 0.6)
    ax.set_xlim(49, 54)
    ax.set_xlabel("Clockwise share the code would report\nfor a perfectly even sky (%)")
    tidy(ax, title)


def write(fig, folder, name):
    fig.savefig(
        folder / f"{name}.pdf", bbox_inches="tight", metadata={"CreationDate": None, "Creator": None, "Producer": None}
    )
    fig.savefig(folder / f"{name}.png", dpi=300, bbox_inches="tight", metadata={"Software": None})
    plt.close(fig)


def figures(r, near, folder):
    folder.mkdir(exist_ok=True)
    fig, ax = plt.subplots(1, 2, figsize=(10.4, 4.1), gridspec_kw={"wspace": 1.02, "width_ratios": [1.1, 1]})
    fields_panel(ax[0], r, "(a) Seven deep JWST fields")
    excess_panel(ax[1], r, "(b) What GOODS-S should show")
    write(fig, folder, "deep_fields")

    fig = plt.figure(figsize=(10.4, 3.7))
    grid = fig.add_gridspec(1, 2, width_ratios=[1.25, 1], wspace=0.28)
    sky_panel(fig, grid[0], near, "(a) 164,375 nearby spirals")
    near_panel(fig.add_subplot(grid[1]), r, "(b) Dipole by distance")
    write(fig, folder, "nearby_sky")

    fig, ax = plt.subplots(1, 2, figsize=(10.4, 2.7), gridspec_kw={"wspace": 0.5, "width_ratios": [1.15, 1]})
    list_panel(ax[0], r, "(a) Clear spirals on and off the 2025 list")
    code_panel(ax[1], r, "(b) The public code, tested on mirror images")
    write(fig, folder, "list_and_code")

    fig, ax = plt.subplots(1, 3, figsize=(13.2, 3.9), gridspec_kw={"wspace": 0.62, "width_ratios": [1, 1, 0.95]})
    fields_panel(ax[0], r, "(a) Seven deep JWST fields", text=False)
    excess_panel(ax[1], r, "(b) What GOODS-S should show")
    near_panel(ax[2], r, "(c) Nearby sky, 164,375 spirals")
    write(fig, folder, "summary")


# ---------- numbers for the papers ----------
def sign(x, d=1):
    return f"{100 * x:+.{d}f}"


def macros(r, path):
    """One LaTeX command per number, so that nothing in the papers is typed by hand."""
    j, n, c = r["jwst"], r["nearby"], r["public code"]
    e = j["predicted excess toward GOODS-S"]
    t, f = r["on and off the list"], j["fields"]
    m = {
        "claimShare": pct(r["claim"]["share"]),
        "claimErr": pct(r["claim"]["err"]),
        "Ndeep": f"{j['all']['N']:,}",
        "deepShare": pct(j["all"]["share"]),
        "deepErr": pct(j["all"]["err"]),
        "NdeepFar": f"{j['beyond z=1']['N']:,}",
        "farShare": pct(j["beyond z=1"]["share"]),
        "farErr": pct(j["beyond z=1"]["err"]),
        "gsN": str(f["GOODS-S"]["N"]),
        "gsCW": str(f["GOODS-S"]["cw"]),
        "gsCCW": str(f["GOODS-S"]["ccw"]),
        "gsShare": pct(f["GOODS-S"]["share"]),
        "gsErr": pct(f["GOODS-S"]["err"]),
        "gsDirectSigma": f"{j['GOODS-S against the claim']['sigma_both']:.1f}",
        "Nmain": f"{e['main']['N']:,}",
        "mainE": sign(e["main"]["E"]),
        "mainErr": pct(e["main"]["sE"]),
        "mainFixed": f"{e['main']['sigma_fixed']:.1f}",
        "mainBoth": f"{e['main']['sigma_both']:.1f}",
        "mainM": sign(e["main"]["M"]),
        "mainMErr": pct(e["main"]["sM"]),
        "mainA": pct(e["main"]["A"]),
        "mainAp": f"{e['main']['pA']:.2f}",
        "mainAnoise": pct(e["main"]["A_noise"]),
        "sixE": sign(e["six other fields"]["E"]),
        "sixErr": pct(e["six other fields"]["sE"]),
        "sixFixed": f"{e['six other fields']['sigma_fixed']:.1f}",
        "sixBoth": f"{e['six other fields']['sigma_both']:.1f}",
        "nepE": sign(e["no North Ecliptic Pole"]["E"]),
        "nepErr": pct(e["no North Ecliptic Pole"]["sE"]),
        "poleD": sign(j["dipole along the South Galactic Pole"][0]),
        "poleErr": pct(j["dipole along the South Galactic Pole"][1]),
        "snD": sign(j["south minus north"][0]),
        "snErr": pct(j["south minus north"][1]),
        "Nspec": str(j["redshifts"]["measured"]),
        "Nnoz": str(j["redshifts"]["none"]),
        "NzThree": str(j["redshifts"]["beyond3"]),
        "Nloose": f"{r['looser cut']['all']['N']:,}",
        "looseShare": pct(r["looser cut"]["all"]["share"]),
        "looseErr": pct(r["looser cut"]["all"]["err"]),
        "looseGS": pct(r["looser cut"]["goods_s"]["share"]),
        "looseE": sign(r["looser cut"]["main"]["E"]),
        "looseEErr": pct(r["looser cut"]["main"]["sE"]),
    }
    for tag, k in zip(("zA", "zB", "zC"), Z):
        m |= {
            tag + "N": f"{e[k]['N']:,}",
            tag + "E": sign(e[k]["E"]),
            tag + "Err": pct(e[k]["sE"]),
            tag + "Fixed": f"{e[k]['sigma_fixed']:.1f}",
            tag + "Both": f"{e[k]['sigma_both']:.1f}",
        }
    p = r["plain method"]
    for tag, k in (
        ("plA", "score above 0.2"),
        ("plB", "score above 0.3"),
        ("plC", "score above 0.4"),
        ("plD", "score above 0.5"),
    ):
        v = p[k]
        m |= {
            tag + "N": f"{v['share']['N']:,}",
            tag + "Agree": pct(v["agree"]),
            tag + "Share": pct(v["share"]["share"]),
            tag + "ShareErr": pct(v["share"]["err"]),
            tag + "E": sign(v["main"]["E"]),
            tag + "Err": pct(v["main"]["sE"]),
            tag + "Fixed": f"{v['main']['sigma_fixed']:.1f}",
        }
    v = p["own choice of galaxies"]
    m |= {
        "ownN": f"{v['all']['N']:,}",
        "ownShare": pct(v["all"]["share"]),
        "ownErr": pct(v["all"]["err"]),
        "ownGSN": str(v["goods_s"]["N"]),
        "ownGS": pct(v["goods_s"]["share"]),
        "ownGSErr": pct(v["goods_s"]["err"]),
    }
    v = r["published list"]
    m |= {
        "pubNet": str(v["network"]),
        "pubNetSame": str(v["network_same"]),
        "pubVis": str(v["visual"]),
        "pubVisSame": str(v["visual_same"]),
        "pubUnclear": str(v["unclear"]),
        "pubUnclearShare": f"{100 * v['unclear_cw'] / v['unclear']:.0f}",
    }
    a = t["area the paper could use"]
    m |= {
        "areaN": str(sum(a["listed"]) + sum(a["missing"])),
        "lisCW": str(a["listed"][0]),
        "lisCCW": str(a["listed"][1]),
        "misCW": str(a["missing"][0]),
        "misCCW": str(a["missing"][1]),
        "areaP": f"{a['p']:.3f}",
        "lisRateCW": f"{100 * a['listed'][0] / (a['listed'][0] + a['missing'][0]):.0f}",
        "lisRateCCW": f"{100 * a['listed'][1] / (a['listed'][1] + a['missing'][1]):.0f}",
        "oddsA": f"{t['odds, direction alone']['odds']:.1f}",
        "oddsAp": f"{t['odds, direction alone']['p']:.3f}",
        "oddsB": f"{t['odds, with brightness, size, tilt and redshift']['odds']:.1f}",
        "oddsBp": f"{t['odds, with brightness, size, tilt and redshift']['p']:.3f}",
    }
    for tag, k in (
        ("codeA", "clear spirals, as written"),
        ("codeB", "clear spirals, one line changed"),
        ("codeC", "whole mosaic, as written"),
        ("codeD", "whole mosaic, one line changed"),
    ):
        m |= {tag: pct(c[k]["share"]), tag + "Lo": pct(c[k]["lo"]), tag + "Hi": pct(c[k]["hi"])}
    o = c["one view, as written"]
    m |= {
        "mosReal": f"{o['real'][0]} to {o['real'][1]}",
        "mosMirror": f"{o['mirrored'][0]} to {o['mirrored'][1]}",
        "mosExact": f"{100 * o['exact_opposites']:.0f}",
        "claimPeven": f"{c['chance of 158 to 105']['even']:.4f}",
        "claimPlean": f"{c['chance of 158 to 105']['with the lean of the code']:.3f}",
    }
    v = n["all"]
    m |= {
        "Nnear": f"{v['N']:,}",
        "nearShare": pct(v["share"], 2),
        "nearA": f"{v['A']:.4f}",
        "nearErr": f"{v['err']:.4f}",
        "nearNoise": f"{v['A_noise']:.4f}",
        "nearP": f"{v['p']:.2f}",
        "nearPpc": f"{100 * v['p']:.0f}",
        "nearLimit": f"{v['limit']:.4f}",
        "nearLimitPts": f"{100 * v['limit']:.1f}",
    }
    for tag, k in zip(("nA", "nB", "nC", "nD"), NEAR):
        m |= {
            tag + "N": f"{n[k]['N']:,}",
            tag + "A": f"{n[k]['A']:.4f}",
            tag + "Err": f"{n[k]['err']:.4f}",
            tag + "P": f"{n[k]['p']:.2f}",
            tag + "L": f"{n[k]['limit']:.4f}",
        }
    for tag, k in (
        ("axCMB", "CMB dipole"),
        ("axQO", "CMB quadrupole and octupole"),
        ("axLongo", "Longo 2011"),
        ("axDESI", "Shamir 2022 (DESI)"),
        ("axDEC", "Shamir 2021 (DECaLS)"),
        ("axGS", "GOODS-S"),
    ):
        m |= {tag: f"{n['along known axes'][k][0]:+.4f}", tag + "Err": f"{n['along known axes'][k][1]:.4f}"}
    L, h = n["Longo axis at z < 0.085"], r["human bias"]
    m |= {
        "longoD": f"{L[0]:+.4f}",
        "longoErr": f"{L[1]:.4f}",
        "longoSig": f"{(0.0204 + L[0]) / L[1]:.1f}",
        "longoSigBoth": f"{(0.0204 + L[0]) / np.hypot(L[1], 0.0055):.1f}",
        "nearGSN": f"{n['within 10 degrees of GOODS-S']['N']:,}",
        "nearGS": pct(n["within 10 degrees of GOODS-S"]["share"]),
        "nearGSErr": pct(n["within 10 degrees of GOODS-S"]["err"]),
        "hemD": pct(n["south minus north"][0], 2),
        "hemErr": pct(n["south minus north"][1], 2),
        "hemSD": pct(n["south minus north, Shamir 2022"][0], 2),
        "hemSErr": pct(n["south minus north, Shamir 2022"][1], 2),
        "votN": f"{h['votes']['N']:,}",
        "votShare": pct(h["votes"]["share"]),
        "votA": f"{h['votes']['dipole_only'][0]:.3f}",
        "votS": f"{h['votes']['dipole_only'][1]:.1f}",
        "votJA": f"{h['votes']['with_constant'][0]:.3f}",
        "votJS": f"{h['votes']['with_constant'][1]:.1f}",
        "netA": f"{h['network']['dipole_only'][0]:.3f}",
        "netS": f"{h['network']['dipole_only'][1]:.1f}",
    }
    lines = ["% Written by reproduce.py. Do not edit."] + [f"\\newcommand{{\\{k}}}{{{v}}}" for k, v in m.items()]
    path.parent.mkdir(exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    rows = [(LONG[k], f"{j['angle from GOODS-S'][k]:.0f}", v) for k, v in f.items()] + [("All seven", "", j["all"])]
    text = [
        f"{k} & {deg} & {v['cw']:,} & {v['ccw']:,} & ${pct(v['share'])}\\pm{pct(v['err'])}$ \\\\" for k, deg, v in rows
    ]
    (path.parent / "fields_rows.tex").write_text("\n".join(text) + "\n", encoding="utf-8", newline="\n")
