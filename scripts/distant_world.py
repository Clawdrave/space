#!/usr/bin/env python3
"""Fit the orbit of Hogmanay, a candidate world beyond Neptune, and test it.

Works offline: it uses the 14 measured positions, then hides the 2022 night and predicts it from 2019 and 2021.
With --stack it also downloads the 65 public pictures of 10 September 2021 (about 330 MB) and adds them up along
the object's path, so that you can see it for yourself.

python scripts/distant_world.py
python scripts/distant_world.py --stack
"""

import argparse
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from space import distant

RETRIEVE = "https://astroarchive.noirlab.edu/api/retrieve"
CHIP, SIZE = 35, 401  # the camera chip G was on that night, and the width of the patch in pixels


def fit(table):
    return distant.fit(table.mjd_utc, table.ra_deg, table.dec_deg, (table.ra_error_arcsec + table.dec_error_arcsec) / 2)


def download(name, folder):
    path = folder / f"{name}.fz"
    if not path.exists():
        reply = requests.get(f"{RETRIEVE}/{name}/", params={"hdus": f"0,{CHIP}"}, timeout=400)
        reply.raise_for_status()
        path.write_bytes(reply.content)
    return path


def stack_night(orbit, folder):
    pictures = pd.read_csv(ROOT / "data/distant/hogmanay_pictures.csv")
    pictures = pictures[pictures.mid_time_utc.str.startswith("2021-09-10")]
    folder.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(4) as pool:
        paths = list(pool.map(lambda name: download(name, folder), pictures.noirlab_md5))
    times = Time([t.rstrip("Z") for t in pictures.mid_time_utc], scale="utc").mjd
    middle = times.mean()
    here, before, after = (orbit.predict(middle + shift)[:2] for shift in (0, -0.05, 0.05))
    grid = None
    cuts = []
    for path in paths:
        with fits.open(path) as hdus:
            header, image = hdus[1].header, hdus[1].data
            if grid is None:  # the first picture sets the grid, centred on the prediction
                grid = WCS(header)
                x, y = grid.all_world2pix(*here, 0)
                grid = grid.deepcopy()
                shift = np.round([x - SIZE // 2, y - SIZE // 2])
                grid.wcs.crpix -= shift
                if grid.sip is not None:
                    raise RuntimeError("unexpected kind of sky map")
            cuts.append(distant.cut_out(image, header, grid, SIZE))
    (x0, y0), (x1, y1), (x, y) = (grid.all_world2pix(*p, 0) for p in (before, after, here))
    speed = np.array([x1 - x0, y1 - y0]) / 2.4
    hours = (times - middle) * 24
    print(f"\n{len(cuts)} pictures of 10 September 2021, added along the predicted path:")
    for name, way in (("forwards", 1), ("backwards", -1)):
        result = distant.stack(cuts, hours, way * speed)
        r, c = round(float(y)), round(float(x))
        patch = result[r - 6 : r + 7, c - 6 : c + 7]
        print(f"  {name:9s} {patch.max():5.1f} times the noise within 1.6 arcsec of the prediction")
        np.save(folder / f"stack_{name}.npy", result)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--stack", action="store_true", help="download the 2021 pictures and add them up")
    parser.add_argument("--folder", type=Path, default=ROOT / "results/hogmanay", help="where to keep the pictures")
    args = parser.parse_args()

    table = pd.read_csv(ROOT / "data/distant/hogmanay.csv")
    orbit = fit(table)
    (size, shape, tilt), errors = orbit.elements(), orbit.errors()
    print(f"{len(table)} positions on 4 nights, {table.mjd_utc.max() - table.mjd_utc.min():.0f} days")
    print(f"  typical miss        {np.sqrt((orbit.residuals**2).mean()):.3f} arcsec (chi2 {orbit.chi2:.1f} for 22)")
    print(f"  average distance    {size:.2f} +- {errors[0]:.2f} au")
    print(f"  oval-ness           {shape:.4f} +- {errors[1]:.4f}")
    print(f"  tilt                {tilt:.3f} degrees")
    print(f"  closest, farthest   {size * (1 - shape):.1f}, {size * (1 + shape):.1f} au")
    print(f"  one orbit           {size**1.5:.0f} years")

    known, hidden = table[table.mjd_utc < 59500], table[table.mjd_utc > 59500]
    early = fit(known)
    print("\nWith the 2022 night hidden, 2019 and 2021 predict a thin line on the sky. In 2022 it was:")
    for row in hidden.itertuples():
        (across, along), (narrow, long) = distant.miss(early, row.mjd_utc, row.ra_deg, row.dec_deg)
        print(
            f"  {row.time_utc[:16]}  {abs(across):.2f} arcsec off the line (expected error {narrow:.2f}), "
            f"{abs(along):.0f} along it (expected {long:.0f})"
        )
    when = Time("2027-09-15T00:00", scale="utc")
    ra, dec, distance, spread = orbit.predict(when.mjd)
    print(
        f"\n15 September 2027: RA {ra:.4f}, Dec {dec:.4f}, {distance:.1f} au, within about "
        f"{np.sqrt(np.linalg.eigvalsh(spread)[-1]):.0f} arcsec"
    )
    if args.stack:
        stack_night(orbit, args.folder)


if __name__ == "__main__":
    main()
