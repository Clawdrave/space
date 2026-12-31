#!/usr/bin/env python3
"""Show that the red dwarf TIC 35349987 eclipses every 21.48 days, not every 42.96.

Times five eclipses from 2019 to 2023, then checks the orbit against a sixth, in 2026,
that was not used to find it. Downloads about 35 MB.

python scripts/long_orbit.py
"""

import argparse
import io
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from space import archive, eclipses
from space.lightcurve import flatten

TIC, SECTORS = 35349987, (11, 12, 38, 65)
RA, DEC = 224.77926, -55.66398  # Gaia DR3, epoch 2016
PERIOD, FIRST = 21.4777, 1604.257
LISTED = 42.9560  # TESS Eclipsing Binary Catalogue, read 30 December 2026
CUTOUT = "https://mast.stsci.edu/tesscut/api/v0.1/astrocut"


def covered(time, moment, half=0.05):
    """True if there is data before, during and after this moment."""
    return all((np.abs(time - moment - shift) < half / 2).sum() >= 2 for shift in (-half, 0, half))


def raw_images(sector):
    """Brightness of the star in NASA's raw images, timed for the star rather than the chip's centre."""
    where = {"ra": RA, "dec": DEC, "x": 11, "y": 11, "units": "px"}
    reply = requests.get(CUTOUT, params=where | {"sector": sector}, timeout=170)
    reply.raise_for_status()
    archive_file = zipfile.ZipFile(io.BytesIO(reply.content))
    with fits.open(io.BytesIO(archive_file.read(archive_file.namelist()[0])), memmap=False) as hdus:
        table, x, y = hdus[1].data, *WCS(hdus[2].header).all_world2pix([[RA, DEC]], 0)[0]
        time, shift, images = (np.asarray(table[k], float) for k in ("TIME", "TIMECORR", "FLUX"))
        good = np.isfinite(time) & (table["QUALITY"] == 0) & np.isfinite(images).all((1, 2))
    time, shift, images = time[good], shift[good], images[good]
    here = EarthLocation.from_geocentric(0, 0, 0, "m")
    moments = Time(2457000 + time, format="jd", scale="tdb", location=here)
    time = time - shift + moments.light_travel_time(SkyCoord(RA, DEC, unit="deg")).to_value("day")
    rows, columns = np.mgrid[: images.shape[1], : images.shape[2]]
    sky = np.percentile(images.reshape(len(images), -1), 15, axis=1)
    flux = (images - sky[:, None, None])[:, np.hypot(columns - x, rows - y) < 1.7].sum(1)
    return time, flux / np.median(flux)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", type=Path, help="folder for the table and the points behind the figure")
    args = parser.parse_args()

    curves = {curve.sector: (curve.time, curve.flux) for curve in archive.load_target(TIC, range(11, 66))}
    curves = {sector: curves[sector] for sector in SECTORS} | {101: raw_images(101)}
    rows, points, second = [], [], []
    for sector, (time, flux) in curves.items():
        orbits = np.arange(np.ceil((time[0] - FIRST) / PERIOD), (time[-1] - FIRST) / PERIOD)
        dips = [int(n) for n in orbits if covered(time, FIRST + PERIOD * n)]
        for n in dips:
            fit = eclipses.measure(time, flux, [FIRST + PERIOD * n], width=0.09)
            rows.append((n, sector, fit["time"][0], fit["time_error"][0], fit["depth_ppm"][0] / 1e4, n % 2 == 0))
            near = np.abs(time - FIRST - PERIOD * n) < 0.2
            level = np.median(flux[near])
            points += [
                (n, 24 * (t - FIRST - PERIOD * n), 100 * (f / level - 1)) for t, f in zip(time[near], flux[near])
            ]
        flat = flatten(time, flux, 1.0)
        away = np.abs((time - FIRST + PERIOD / 2) % PERIOD - PERIOD / 2) > 0.1
        width = max(3, round(0.06 / np.median(np.diff(time))))
        second.append(100 * np.convolve((1 - flat) * away, np.ones(width) / width, "same").max())
    table = pd.DataFrame(
        rows, columns=["orbit", "sector", "time", "time_error", "depth_percent", "listed_orbit_has_it"]
    )

    known = table[table.sector < 101]
    slope, start = np.polyfit(known.orbit, known.time, 1, w=1 / known.time_error)
    table["minutes_late"] = 1440 * (table.time - start - slope * table.orbit)
    print(table.round(5).to_string(index=False))
    print(f"\nperiod from the first five: {slope:.5f} days")
    print(f"sixth eclipse arrived {table.minutes_late.iloc[-1]:+.1f} minutes from its predicted time")
    print(f"deepest dip anywhere else in the orbit: {max(second):.1f}%")
    print(
        f"eclipses the listed {LISTED:.2f}-day orbit does not predict: {(~table.listed_orbit_has_it).sum()} of {len(table)}"
    )
    if args.out:
        table.round(6).to_csv(args.out / "eclipses/tic35349987.csv", index=False)
        frame = pd.DataFrame(points, columns=["orbit", "hours", "change_percent"])
        frame.round(4).to_csv(args.out / "plots/tic35349987_eclipses.csv", index=False)


if __name__ == "__main__":
    main()
