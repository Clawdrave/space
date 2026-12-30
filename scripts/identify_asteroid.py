#!/usr/bin/env python3
"""Name the asteroid that passed a star, as seen from TESS.

python scripts/identify_asteroid.py 84.93524 5.34354 "2026-11-20 23:04"
"""

import argparse
import sys
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from secondlight import asteroids


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("ra", type=float, help="degrees")
    parser.add_argument("dec", type=float, help="degrees")
    parser.add_argument("when", type=datetime.fromisoformat, help="UT")
    parser.add_argument("--faintest", type=float, default=18)
    args = parser.parse_args()
    names = asteroids.near_position(args.ra, args.dec, args.when, faintest=args.faintest)
    if not names:
        print("no known asteroid nearby")
    for name in names:
        hit = asteroids.closest_approach(name, args.ra, args.dec, args.when)
        print(f"{hit['name']}: {hit['arcsec']:.0f} arcsec at {hit['time_ut']} UT, V={hit['v_mag']:.1f}")


if __name__ == "__main__":
    main()
