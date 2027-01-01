#!/usr/bin/env python3
"""Fit the orbits of five candidate worlds beyond Neptune, then hide 2022 and see how well the other nights predict it.

Works offline from the measured positions in data/distant/five_worlds.csv.

python scripts/five_worlds.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from space import distant


def fit(table):
    return distant.fit(table.mjd_utc, table.ra_deg, table.dec_deg, table.error_arcsec)


def main() -> None:
    everything = pd.read_csv(ROOT / "data/distant/five_worlds.csv")
    when = Time("2027-09-15T00:00", scale="utc").mjd
    for world, table in everything.groupby("world"):
        orbit = fit(table)
        (size, shape, tilt), errors = orbit.elements(), orbit.errors()
        print(
            f"{distant.NICKNAMES[world]} (World {world}): {len(table)} positions over {np.ptp(table.mjd_utc):.0f} days"
        )
        print(f"  average distance    {size:.2f} +- {errors[0]:.2f} au, one orbit in {size**1.5:.0f} years")
        print(f"  closest, farthest   {size * (1 - shape):.1f}, {size * (1 + shape):.1f} au")
        print(f"  oval-ness, tilt     {shape:.3f} +- {errors[1]:.3f}, {tilt:.2f} degrees")
        print(
            f"  typical miss        {np.sqrt((orbit.residuals**2).mean()):.2f} arcsec "
            f"(chi2 {orbit.chi2:.1f} for {2 * len(table) - 6})"
        )
        early = fit(table[table.mjd_utc < 59500])
        hidden = table[table.mjd_utc > 59500]
        gaps = [distant.miss(early, r.mjd_utc, r.ra_deg, r.dec_deg) for r in hidden.itertuples()]
        across, along = np.mean([gap for gap, _ in gaps], axis=0)
        narrow, long = gaps[0][1]
        print(
            f"  2022, when hidden   {abs(across):.2f} arcsec off the predicted line (expected error {narrow:.2f}), "
            f"{abs(along):.0f} along it (expected {long:.0f})"
        )
        ra, dec, distance, spread = orbit.predict(when)
        print(
            f"  15 September 2027   RA {ra:.3f}, Dec {dec:.3f}, {distance:.1f} au, within about "
            f"{np.sqrt(np.linalg.eigvalsh(spread)[-1]):.0f} arcsec\n"
        )


if __name__ == "__main__":
    main()
