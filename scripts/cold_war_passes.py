#!/usr/bin/env python3
"""Could anyone in orbit see an atmospheric nuclear test? Works offline.

python scripts/cold_war_passes.py            # every test that happened under a crewed flight
python scripts/cold_war_passes.py --hours 3  # look further either side of each test
"""

import argparse
from datetime import timedelta
from pathlib import Path

import pandas as pd

from space import passes

DATA = Path(__file__).resolve().parents[1] / "data/coldwar"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--hours", type=float, default=2)
    args = parser.parse_args()
    table = pd.read_csv(DATA / "tests.csv", parse_dates=["time_utc"]).merge(pd.read_csv(DATA / "orbits.csv"))
    for row in table.itertuples():
        sat, blast = passes.load_orbit(row.line1, row.line2), row.time_utc.to_pydatetime()
        view, sun = passes.look(sat, blast, row.lat, row.lon), passes.sun_elevation(blast, row.lat, row.lon)
        state = "IN VIEW" if view["elevation"] > 0 else "hidden"
        print(f"\n{row.mission} / {row.test} ({row.yield_kt:g} kt, {blast:%Y-%m-%d %H:%M} UTC)")
        print(f"  at the blast: {state}, spacecraft {view['elevation']:+.0f} deg from horizon, Sun {sun:+.0f} deg")
        for p in passes.passes(
            sat, blast - timedelta(hours=args.hours), blast + timedelta(hours=args.hours), row.lat, row.lon
        ):
            gap = (p["best"] - blast).total_seconds() / 60
            print(
                f"  pass {p['rise']:%H:%M}-{p['set']:%H:%M}: closest {p['distance_km']:.0f} km at {p['best']:%H:%M:%S}"
                f" ({abs(gap):.0f} min {'after' if gap > 0 else 'before'}), Sun {passes.sun_elevation(p['best'], row.lat, row.lon):+.0f} deg"
            )


if __name__ == "__main__":
    main()
