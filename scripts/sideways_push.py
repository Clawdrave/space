#!/usr/bin/env python3
"""Measure the sideways push on seven small asteroids, and try to break the result.

Works offline from saved tables. With --nasa it starts again from the sightings and asks NASA's Horizons
for every position, which takes a few minutes for each asteroid.

python scripts/sideways_push.py
python scripts/sideways_push.py "2021 ER" --nasa
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from space import pushes

DATA = ROOT / "data/sideways"
MODELS = {
    "gravity only": pushes.GRAVITY,
    "with heat drift": pushes.DRIFT,
    "sunlight and heat drift": pushes.SUN_AND_DRIFT,
    "sideways push and drift": pushes.SIDEWAYS,
}
PHOTOS = {  # photos we measured ourselves: observatories, first day, and what to call them
    "2021 ER": (["J04", "V37"], 2461108, "both observatories that measured it after 9 March 2026"),
    "2013 KS1": (["W84"], 2459717, "the three photos nobody had reported"),
}


def report(name, table):
    count = table.used.sum()
    print(f"\n{name}: {count} sightings from {len(np.unique(table.code[table.used]))} observatories")
    for label, numbers in MODELS.items():
        fit = pushes.solve(table, numbers)
        found = ", ".join(f"{k} {v:+.2e} ({abs(fit.strength(k)):.1f} sigma)" for k, v in fit.value.items())
        print(f"  {label:<25} misfit {fit.misfit:6.0f} for {2 * count - len(numbers)}   {found}")
    weakest = pushes.leave_out(table, table.day)[0]
    print(
        f"  weakest without one night        {weakest[0]:.1f} sigma ({Time(int(weakest[1]) + 0.5, format='jd').iso[:10]})"
    )
    weakest = pushes.leave_out(table, table.code)[0]
    print(f"  weakest without one observatory  {weakest[0]:.1f} sigma ({weakest[1]})")
    if name in PHOTOS:
        codes, start, what = PHOTOS[name]
        new = np.isin(table.code, codes) & (table.day >= start)
        print(f"  Hide {what}, and predict them:")
        for label in ("with heat drift", "sideways push and drift"):
            miss, surprise = pushes.predict(table, MODELS[label], new & table.used)
            print(f"    {label:<25} off by {' and '.join(f'{m:.1f}' for m in miss)} arcsec, {surprise:.1f} sigma")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    orbits = pd.read_csv(DATA / "orbits.csv", index_col="name")
    parser.add_argument("names", nargs="*", default=list(orbits.index), help='such as "2021 ER"')
    parser.add_argument("--nasa", action="store_true", help="work out every position again with NASA's Horizons")
    options = parser.parse_args()
    for name in options.names:
        if name not in orbits.index:
            sys.exit(f"No asteroid called {name}. Choose from {', '.join(orbits.index)}.")
        stem = DATA / name.replace(" ", "_")
        if options.nasa:
            print(f"Asking Horizons about {name}")
            table = pushes.prepare(pd.read_csv(f"{stem}.csv"), orbits.loc[name], say=print)
            pushes.save(table, f"{stem}.npz")
        report(name, pushes.load(f"{stem}.npz"))


if __name__ == "__main__":
    main()
