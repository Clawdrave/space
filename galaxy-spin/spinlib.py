"""Statistics used by reproduce.py.

Spin is +1 for clockwise (arms like the letter Z) and -1 for counterclockwise, seen on the
sky with north up and east left. The model is P(clockwise) = 0.5 + M + d.n, where M is a lean
shared by the whole sky and d is a dipole. All fits solve for M and d together.
"""

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy_healpix import HEALPix
from scipy import stats


def unit(ra, dec):
    r, d = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float))
    return np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], -1)


def axis_from_galactic(l, b):
    c = SkyCoord(l * u.deg, b * u.deg, frame="galactic").icrs
    return unit(c.ra.deg, c.dec.deg)


GOODS_S = unit(53.13, -27.83)
CLAIM_CW, CLAIM_CCW = 158, 105
CLAIM = CLAIM_CW / (CLAIM_CW + CLAIM_CCW)
CLAIM_ERR = np.sqrt(CLAIM * (1 - CLAIM) / (CLAIM_CW + CLAIM_CCW))


# ---------- JWST fields ----------
def blocks(d, arcmin=2.0):
    """Sky squares 2 arcmin wide, so that neighbours are resampled together."""
    row = np.floor(d.dec * 60 / arcmin).astype(int).astype(str)
    col = np.floor(d.ra * np.cos(np.radians(d.dec.round(0))) * 60 / arcmin).astype(int).astype(str)
    return pd.factorize(d.field.astype(str) + "_" + row + "_" + col)[0]


def share(d, nboot=4000, seed=1):
    """Clockwise share; the error is the larger of the block bootstrap and the coin-toss one."""
    s, bl = d.spin.values, blocks(d)
    k = bl.max() + 1
    cw = np.bincount(bl, s > 0, k).astype(float)
    n = np.bincount(bl, minlength=k).astype(float)
    w = np.random.default_rng(seed).multinomial(k, np.full(k, 1 / k), size=nboot)
    boot = float(((w @ cw) / np.maximum(w @ n, 1)).std())
    N, c = len(s), int((s > 0).sum())
    return {"N": N, "cw": c, "ccw": N - c, "share": c / N, "err": max(boot, 0.5 / np.sqrt(N))}


def joint(d, spin=None, nmock=10000, nboot=4000, seed=2, dilution=1.0):
    """Fit M and d. E = M + d.n(GOODS-S) is the clockwise excess predicted toward GOODS-S."""
    s = (d.spin.values if spin is None else spin).astype(float)
    x = np.c_[np.ones(len(d)), unit(d.ra.values, d.dec.values)]
    P = np.linalg.inv(x.T @ x)
    beta = P @ (x.T @ s) / 2 / dilution
    rng = np.random.default_rng(seed)
    flips = np.empty((nmock, 4))
    for i in range(0, nmock, 500):
        flips[i : i + 500] = (rng.integers(0, 2, (500, len(s)), dtype=np.int8) * 2.0 - 1) @ x @ P.T / 2
    bl = blocks(d)
    k = bl.max() + 1
    H, G, W = np.zeros((k, 4, 4)), np.zeros((k, 4)), np.zeros((nboot, k))
    np.add.at(H, bl, x[:, :, None] * x[:, None, :])
    np.add.at(G, bl, x * s[:, None])
    home = pd.Series(d.field.values).groupby(bl).first().values
    for f in np.unique(home):  # resample squares inside each field
        j = np.where(home == f)[0]
        W[:, j] = rng.multinomial(len(j), np.full(len(j), 1 / len(j)), size=nboot)
    B = (
        np.linalg.solve(np.einsum("bk,kij->bij", W, H) + 1e-6 * np.eye(4), np.einsum("bk,ki->bi", W, G)[..., None])[
            ..., 0
        ]
        / 2
        / dilution
    )
    C, C0 = np.cov(B.T), P / 4 / dilution**2

    def along(v):
        return float(v @ beta), float(np.sqrt(max(v @ C @ v, v @ C0 @ v)))

    E, sE = along(np.r_[1, GOODS_S])
    M, sM = along(np.r_[1, 0, 0, 0])
    A = float(np.linalg.norm(beta[1:]))
    null = np.linalg.norm(flips[:, 1:], axis=1)
    return {
        "N": len(s),
        "E": E,
        "sE": sE,
        "M": M,
        "sM": sM,
        "A": A,
        "A_noise": float(np.median(null)),
        "pA": float((1 + (null >= A).sum()) / (nmock + 1)),
        "sigma_fixed": (0.10 - E) / sE,
        "sigma_both": (CLAIM - 0.5 - E) / float(np.hypot(sE, CLAIM_ERR)),
        "along": along,
    }


# ---------- nearby full-sky sample ----------
class SkyFit:
    """M and dipole fitted to spins averaged in HEALPix cells (nside 16, weight = number of galaxies)."""

    def __init__(self, ra, dec, nside=16, constant=True, block_nside=4):
        def cell(r, d, n):
            return HEALPix(nside=n, order="ring").lonlat_to_healpix(np.asarray(r) * u.deg, np.asarray(d) * u.deg)

        _, self.ix = np.unique(cell(ra, dec, nside), return_inverse=True)
        self.N = np.bincount(self.ix).astype(float)
        n = unit(ra, dec)
        C = np.stack([np.bincount(self.ix, n[:, k]) / self.N for k in range(3)], 1)
        self.X = np.c_[np.ones(len(C)), C] if constant else C
        XW = (self.X * self.N[:, None]).T
        self.P = np.linalg.inv(XW @ self.X) @ XW
        self.cov = self.P @ np.diag(1 / self.N) @ self.P.T / 4
        c = C / np.linalg.norm(C, axis=1)[:, None]
        lon, lat = np.degrees(np.arctan2(c[:, 1], c[:, 0])) % 360, np.degrees(np.arcsin(c[:, 2]))
        self.block = np.unique(cell(lon, lat, block_nside), return_inverse=True)[1]

    def solve(self, spin):
        b = self.P @ (np.bincount(self.ix, spin) / self.N) / 2
        v = b[-3:]
        chi2 = float(v @ np.linalg.solve(self.cov[-3:, -3:], v))
        return {
            "beta": b,
            "v": v,
            "A": float(np.linalg.norm(v)),
            "sigma": float(stats.norm.isf(stats.chi2.sf(chi2, 3) / 2)),
        }

    def null_amplitudes(self, n=10000, seed=0):
        y = 2 * np.random.default_rng(seed).binomial(self.N.astype(int), 0.5, size=(n, len(self.N))) / self.N - 1
        return np.linalg.norm((y @ self.P.T)[:, -3:] / 2, axis=1)

    def jackknife(self, spin):
        y, X, k = np.bincount(self.ix, spin) / self.N, self.X, self.block.max() + 1
        H, G = np.zeros((k, 4, 4)), np.zeros((k, 4))
        np.add.at(H, self.block, self.N[:, None, None] * X[:, :, None] * X[:, None, :])
        np.add.at(G, self.block, X * (self.N * y)[:, None])
        J = np.linalg.solve(H.sum(0) - H, (G.sum(0) - G)[..., None])[..., 0] / 2
        return (k - 1) / k * (J - J.mean(0)).T @ (J - J.mean(0))


def upper_limit(v, C, cl=0.95, seed=3):
    """95% limit on the amplitude: flat prior in A, any axis equally likely."""
    rng = np.random.default_rng(seed)
    n = rng.normal(size=(3000, 3))
    n /= np.linalg.norm(n, axis=1)[:, None]
    Ci = np.linalg.inv(C)
    A = np.linspace(0, min(0.3, np.linalg.norm(v) + 12 * np.sqrt(np.linalg.eigvalsh(C).max())), 3000)
    a, b = np.einsum("ni,ij,nj->n", n, Ci, n), n @ Ci @ v
    L = np.cumsum(np.exp(-0.5 * (A[:, None] ** 2 * a - 2 * A[:, None] * b)).mean(1))
    return float(A[np.searchsorted(L / L[-1], cl)])


def sky(d, nmock=10000, limits=True):
    s = d.spin.values.astype(float)
    f = SkyFit(d.ra.values, d.dec.values)
    r, null = f.solve(s), f.null_amplitudes(nmock)
    J, C0 = f.jackknife(s)[1:, 1:], f.cov[1:, 1:]
    n = r["v"] / r["A"]
    out = {
        "N": len(s),
        "share": float((s > 0).mean()),
        "M": float(r["beta"][0]),
        "A": r["A"],
        "err": float(np.sqrt(n @ J @ n)),
        "A_noise": float(np.median(null)),
        "lo": float(np.percentile(null, 2.5)),
        "hi": float(np.percentile(null, 97.5)),
        "p": float((1 + (null >= r["A"]).sum()) / (nmock + 1)),
    }
    out["limit"] = upper_limit(r["v"], C0 * max(1, np.trace(J) / np.trace(C0)))
    out["along"] = lambda a: (float(r["v"] @ a), float(np.sqrt(max(a @ C0 @ a, a @ J @ a))))
    return out


# ---------- the public Ganalyzer code, shown each picture eight ways ----------
def views(col):
    """'+-0' strings -> array. Views 1-4 are the real picture at quarter turns, 5-8 its mirror image."""
    return np.array([[{"+": 1, "-": -1, "0": 0}[c] for c in t] for t in col], dtype=np.int8)


def even_sky(cw, ccw, seed=2, n=3000):
    """Clockwise share the code would report for a perfectly even sky, with a 95% range over objects."""
    w = np.random.default_rng(seed).integers(0, len(cw), (n, len(cw)))
    a, b = cw[w].sum(1), ccw[w].sum(1)
    lo, hi = np.percentile(a / (a + b), [2.5, 97.5])
    return {"share": float(cw.sum() / (cw.sum() + ccw.sum())), "lo": float(lo), "hi": float(hi)}


def logit(X, y):
    """Plain logistic regression. Returns coefficients and standard errors."""
    X = np.c_[np.ones(len(X)), X]
    b = np.zeros(X.shape[1])
    for _ in range(60):
        p = 1 / (1 + np.exp(-X @ b))
        H = (X * (p * (1 - p))[:, None]).T @ X
        b = b + np.linalg.solve(H, X.T @ (y - p))
    return b, np.sqrt(np.diag(np.linalg.inv(H)))
