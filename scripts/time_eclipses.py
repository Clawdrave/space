#!/usr/bin/env python3
"""Time every eclipse of one star and ask whether it is one object or two eclipsing stars.

python scripts/time_eclipses.py 262501618 --sector 110 --spacing 3.3192 --first 4346.07 --skip 3
python scripts/time_eclipses.py 49824041 --sector 109 --spacing 3.4280 --first 4319.034
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from space import archive, eclipses


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("tic", type=int)
    parser.add_argument("--sector", type=int, required=True)
    parser.add_argument("--spacing", type=float, required=True, help="days between neighbouring dips")
    parser.add_argument("--first", type=float, required=True, help="BTJD of dip 0")
    parser.add_argument("--skip", type=int, nargs="*", default=[], help="dips damaged by a jump in the data")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()

    curve = archive.load_target(args.tic, range(args.sector, args.sector + 1))[0]
    count = int((curve.time[-1] - args.first) / args.spacing) + 1
    guesses = args.first + args.spacing * np.arange(count)
    # Keep dips with data through the whole eclipse and on both sides.
    covered = [
        n for n, t in enumerate(guesses)
        if all(((curve.time > t + a) & (curve.time < t + a + 0.05)).sum() > 25 for a in (-0.12, -0.075, -0.025, 0.025, 0.07))
    ]  # fmt: skip
    fit = eclipses.measure(curve.time, curve.flux, guesses[covered])
    table = pd.DataFrame({k: fit[k] for k in ("time", "time_error", "depth_ppm", "depth_error")})
    table.insert(0, "dip", covered)
    table["used"] = ~table.dip.isin(args.skip)
    print(table.round({"time": 5, "time_error": 5, "depth_ppm": 0, "depth_error": 0}).to_string(index=False))
    print(f"\neach lasts {fit['hours']:.2f} +- {fit['hours_error']:.2f} hours")

    good = table[table.used]
    orbit = eclipses.compare_orbits(good.dip, good.time.to_numpy(), good.time_error.to_numpy())
    print(
        f"one object:  every {orbit['one_period']:.5f} d, chi-squared {orbit['one_chi2']:.1f} for {len(good) - 2} degrees of freedom"
    )
    print(
        f"two stars:   every {orbit['two_period']:.5f} +- {orbit['two_period_error']:.5f} d, chi-squared {orbit['two_chi2']:.1f} for {len(good) - 3}"
    )
    print(f"             second eclipse {orbit['shift_minutes']:+.1f} +- {orbit['shift_error']:.1f} min from halfway")
    for name, part in (("even", good[good.dip % 2 == 0]), ("odd", good[good.dip % 2 == 1])):
        weight = part.depth_error**-2.0
        print(f"{name:5} dips: {(part.depth_ppm * weight).sum() / weight.sum():.0f} +- {weight.sum() ** -0.5:.0f} ppm")
    if args.out:
        table.round(6).to_csv(args.out, index=False)


if __name__ == "__main__":
    main()
