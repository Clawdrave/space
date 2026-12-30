#!/usr/bin/env python3
"""Test one star's ephemeris against every TESS sector that observed it.

python scripts/check_candidate.py 4809705 --period 1.464512 --epoch 4345.7598
python scripts/check_candidate.py 4809705 --period 4.461 --epoch 1549.352 --duration 3.12
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import requests

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from secondlight import archive, catalogs, search
from secondlight import lightcurve as lc


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("tic", type=int)
    parser.add_argument("--period", type=float, required=True, help="days")
    parser.add_argument("--epoch", type=float, required=True, help="BTJD of one dip")
    parser.add_argument("--duration", type=float, default=1.0, help="hours")
    parser.add_argument("--sectors", type=int, default=110, help="search sectors 1..N")
    parser.add_argument("--source", choices=("auto", "2min", "ffi", "qlp"), default="auto")
    args = parser.parse_args()

    curves = archive.load_target(args.tic, range(1, args.sectors + 1), args.source)
    if not curves:
        sys.exit("no light curves found")
    half, mask = 0.35 * args.duration, max(0.75 * args.duration, 1.0)
    print(f"TIC {args.tic}: depth at P={args.period} d, T0={args.epoch}")
    for curve in curves:
        time, flux, error = lc.stitch([curve], args.period, args.epoch, mask)
        depth, sigma, events = lc.box_depth(time, flux, error, args.period, args.epoch, half)
        blind = search.repeating_dips(time, lc.flatten(*lc.bin_time(curve.time, curve.flux)))
        print(
            f"  S{curve.sector:<3} {curve.source:<4} {depth:7.0f} +/- {sigma:4.0f} ppm over {events:2d} dips"
            f"   | blind search: P={blind['period']:.4f} d, S/N {blind['snr']:.1f}"
        )
    time, flux, error = lc.stitch(curves, args.period, args.epoch, mask)
    print(
        "  all      {:7.0f} +/- {:4.0f} ppm over {} dips".format(
            *lc.box_depth(time, flux, error, args.period, args.epoch, half)
        )
    )
    odd = np.round((time - args.epoch) / args.period).astype(int) % 2 == 1
    first = lc.box_depth(time, flux, error, args.period, args.epoch, half, exclude=odd)
    second = lc.box_depth(time, flux, error, args.period, args.epoch, half, exclude=~odd)
    print(f"  even {first[0]:.0f} +/- {first[1]:.0f}, odd {second[0]:.0f} +/- {second[1]:.0f} ppm (white-noise errors)")
    try:
        known = catalogs.exofop(args.tic)
        print(
            f"  ExoFOP: {len(known['tois'])} TOI, {len(known['ctois'])} CTOI. TESS EB catalogue: {catalogs.eclipsing_binary(args.tic)}"
        )
    except (requests.RequestException, ValueError) as problem:  # an outage must not hide the measurement
        print(f"  catalogue lookup failed: {problem}")


if __name__ == "__main__":
    main()
