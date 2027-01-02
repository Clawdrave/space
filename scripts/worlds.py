#!/usr/bin/env python3
"""Fit the orbits of Worlds 2 to 10 beyond Neptune, then hide one year and see how well the other two predict it.

Works offline from the measured positions in data/distant/five_worlds.csv and four_worlds.csv.

python scripts/worlds.py
python scripts/worlds.py Capodanno Hatsuyume
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from space import distant

# Worlds 2 to 7 turned up in 2019 and 2021, so 2022 was the test. These turned up in 2021 and 2022, so 2019 was.
FOUND_LATER = (8, 9, 10)


def fit(table):
    return distant.fit(table.mjd_utc, table.ra_deg, table.dec_deg, table.error_arcsec)


def main() -> None:
    everything = pd.concat([pd.read_csv(ROOT / f"data/distant/{name}_worlds.csv") for name in ("five", "four")])
    when = Time("2027-09-15T00:00", scale="utc").mjd
    wanted = {name.lower() for name in sys.argv[1:]}
    if unknown := wanted - {name.lower() for name in distant.NICKNAMES.values()}:
        sys.exit(f"No world called {', '.join(sorted(unknown))}. Choose from {', '.join(distant.NICKNAMES.values())}.")
    for world, table in everything.groupby("world"):
        if wanted and distant.NICKNAMES[world].lower() not in wanted:
            continue
        orbit = fit(table)
        (size, shape, tilt), errors = orbit.elements(), orbit.errors()
        nights = table.time_utc.str[:10].nunique()
        print(f"{distant.NICKNAMES[world]} (World {world}): {len(table)} positions on {nights} nights")
        print(f"  average distance    {size:.2f} +- {errors[0]:.2f} au, one orbit in {size**1.5:.0f} years")
        print(f"  closest, farthest   {size * (1 - shape):.1f}, {size * (1 + shape):.1f} au")
        print(f"  oval-ness, tilt     {shape:.3f} +- {errors[1]:.3f}, {tilt:.2f} degrees")
        print(
            f"  typical miss        {np.sqrt((orbit.residuals**2).mean()):.2f} arcsec "
            f"(chi2 {orbit.chi2:.1f} for {2 * len(table) - 6})"
        )
        year = "2019" if world in FOUND_LATER else "2022"
        hidden = table.time_utc.str.startswith(year)
        rest = fit(table[~hidden])
        gaps = [distant.miss(rest, r.mjd_utc, r.ra_deg, r.dec_deg) for r in table[hidden].itertuples()]
        across, along = np.mean([gap for gap, _ in gaps], axis=0)
        narrow, long = gaps[0][1]
        print(
            f"  {year}, when hidden   {abs(across):.2f} arcsec off the predicted line (expected error {narrow:.2f}), "
            f"{abs(along):.0f} along it (expected {long:.0f})"
        )
        ra, dec, distance, spread = orbit.predict(when)
        print(
            f"  15 September 2027   RA {ra:.3f}, Dec {dec:.3f}, {distance:.1f} au, within about "
            f"{np.sqrt(np.linalg.eigvalsh(spread)[-1]):.0f} arcsec\n"
        )


if __name__ == "__main__":
    main()
