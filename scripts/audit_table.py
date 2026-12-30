#!/usr/bin/env python3
"""Re-measure every candidate in a published ephemeris table.

The printed period and epoch may move only within rounding (+/-0.0015 d and
+/-0.4 of the duration). A candidate "reproduces" when the best depth in that
window is above half the published depth and above seven sigma.

    python scripts/audit_table.py data/salinas2025_table3.csv --sectors 26
"""

import argparse
import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from multiprocessing import get_context
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from secondlight import archive, search
from secondlight import lightcurve as lc

PERIOD_TOLERANCE = 0.0015
EPOCH_TOLERANCE = 0.4


def audit(row: dict, last_sector: int) -> dict:
    tic = int(row["tic"])
    period, epoch, hours, published = (float(row[k]) for k in ("period_d", "epoch_btjd", "duration_h", "depth_ppm"))
    out = {**row, "sectors": "", "measured_ppm": "", "error_ppm": "", "sigma": "", "status": "no data"}
    curves = archive.load_target(tic, range(1, last_sector + 1), "ffi")
    if not curves:
        return out
    half = max(0.35 * hours, 0.35)
    time, flux, error = lc.stitch(curves, period, epoch, 0.75 * hours, window_days=1.25, minutes=30)
    span = max(np.ptp(time), period)
    step = max(0.15 * hours / 24 * period / span, 2e-6)
    best = (float("nan"), float("nan"), -np.inf)
    for trial in np.arange(period - PERIOD_TOLERANCE, period + PERIOD_TOLERANCE + 1e-9, step):
        for shift in np.linspace(-EPOCH_TOLERANCE, EPOCH_TOLERANCE, 5) * hours / 24:
            depth, sigma, _ = lc.box_depth(time, flux, error, trial, epoch + shift, half)
            if np.isfinite(depth) and depth / sigma > best[2]:
                best = (depth, sigma, depth / sigma)
    blind_time, blind_flux, _ = lc.stitch(curves, window_days=1.25, minutes=30)
    blind = search.repeating_dips(blind_time, blind_flux)
    reproduced = best[0] > 0.5 * published and best[2] > 7
    return out | {
        "sectors": " ".join(str(c.sector) for c in curves),
        "measured_ppm": round(best[0]),
        "error_ppm": round(best[1]),
        "sigma": round(best[2], 1),
        "blind_period_d": round(blind["period"], 4),
        "blind_snr": round(blind["snr"], 1),
        "status": "reproduced" if reproduced else "needs review",
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("table", type=Path)
    parser.add_argument("--sectors", type=int, default=26, help="use sectors 1..N")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--out", type=Path, default=Path("results/audit.csv"))
    args = parser.parse_args()

    with args.table.open() as handle:
        table = list(csv.DictReader(handle))
    # Spawn, not fork: a forked worker would share the parent's open network connections.
    with ProcessPoolExecutor(args.workers, mp_context=get_context("spawn")) as pool:
        rows = list(pool.map(partial(audit, last_sector=args.sectors), table))
    fields = list(max(rows, key=len))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields)
        writer.writeheader()
        writer.writerows(rows)
    print(f"{sum(r['status'] == 'reproduced' for r in rows)} of {len(rows)} reproduced -> {args.out}")


if __name__ == "__main__":
    main()
