#!/usr/bin/env python3
"""Measure how much the Moon shook when the Earth's shadow crossed the Apollo landing sites.

Needs `pip install -e ".[moonquakes]"`.

python scripts/eclipse_shaking.py                             one eclipse at Apollo 16, and one month either side
python scripts/eclipse_shaking.py --station 14 --eclipse 1974-06-04
python scripts/eclipse_shaking.py --apollo17                  the 1977 eclipse on four geophones
python scripts/eclipse_shaking.py --all --out data            every eclipse at every station (up to half an hour)
"""

import argparse
import itertools
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import units as u

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from space import moonquakes as mq

ECLIPSES = [
    "1971-02-10",
    "1971-08-06",
    "1972-01-30",
    "1972-07-26",
    "1973-01-18",
    "1973-12-10",
    "1974-06-04",
    "1974-11-29",
    "1975-05-25",
    "1975-11-18",
    "1976-05-13",
    "1976-11-06",
    "1977-04-04",
    "1977-09-27",
]
BEGAN = {14: "1971-02-06", 15: "1971-08-10", 16: "1972-04-22"}
ENDED = "1977-09-30"
MONTH = 29.5306
STEP = 10  # minutes per point in the figure


def one(job):
    """Compare one window with the shadow of an eclipse. `months` is 0 for the eclipse itself."""
    station, eclipse, months = job
    start = mq.full_moon(eclipse) - 6 * u.hour
    hidden = mq.sun_hidden(station, mq.minutes(start))
    if hidden.max() < 0.12:
        return None
    if months:
        start = mq.full_moon((start + (0.25 + months * MONTH) * u.day).isot) - 6 * u.hour
        near = [abs((start - mq.full_moon(day)).to_value("day")) < 2 for day in ECLIPSES]
        if any(near):
            return None
    if not BEGAN[station] <= start.isot[:10] <= ENDED:
        return None
    shaking = mq.record(station, start)
    row = {"station": station, "eclipse": eclipse, "months_away": months, "sun_hidden": hidden.max()}
    row |= {f"ratio_{a}_{b}_hz": mq.ratio(shaking[:, i], hidden) for i, (a, b) in enumerate(mq.BANDS)}
    row |= dict(zip(("arriving", "late_dark", "returning"), mq.bursts(shaking[:, 2], hidden)))
    middle = (np.arange(len(hidden)) + 0.5)[hidden > 0.5].mean() if hidden.max() > 0.99 else np.nan
    usual, points = np.nanmedian(shaking[hidden <= 0, 2]), []
    if np.isfinite(middle):
        bins = np.floor((np.arange(len(hidden)) + 0.5 - middle) / STEP)
        for b in np.arange(-270 // STEP, 270 // STEP):
            inside = bins == b
            if inside.any() and np.isfinite(shaking[inside, 2]).any():
                values = np.nanmedian(shaking[inside, 2]) / usual, hidden[inside].mean()
                points.append((station, months == 0, (b + 0.5) * STEP / 60, *values))
    return row, points


def apollo17(day="19770404", usual=(0, 1, 8, 9), dark=(3, 4, 5)):
    """The 4 April 1977 eclipse on the four Apollo 17 geophones, and the waves that cross between them."""
    archive = mq.geophone_archive()
    heard = {(g, h): mq.geophone_hour(archive, g, day, h) for g in (1, 2, 3, 4) for h in usual + dark}

    def level(g, h):
        samples, rate = heard[g, h]
        return np.nanmedian(mq.vibration(samples - samples.min(), rate, bands=((8, 15),)))

    for g in (1, 2, 3, 4):
        base = np.median([level(g, h) for h in usual])
        print(f"geophone {g}: " + ", ".join(f"{h:02d}:00 {level(g, h) / base:.1f}x" for h in dark))
    print("\nwaves between neighbours 57 m apart, during the eclipse:")
    for a, b in ((1, 3), (2, 3), (3, 4)):
        parts = [mq.crossing([heard[a, h][0], heard[b, h][0]], heard[a, h][1]) for h in dark]
        delay, match = parts[0][0], np.abs(np.mean([p[1] for p in parts], axis=0))
        for name, sign in ((f"{b} to {a}", 1), (f"{a} to {b}", -1)):
            near = (sign * delay > 57 / 60) & (sign * delay < 57 / 28)
            peak, noise = match[near].max(), np.median(match[np.abs(delay) > 3.2])
            speed = 57 / abs(delay[near][match[near].argmax()])
            print(f"  geophone {name}: {speed:.0f} m/s, {peak / noise:.0f} times the noise")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--station", type=int, choices=(14, 15, 16), default=16)
    parser.add_argument("--eclipse", choices=ECLIPSES, default="1974-11-29")
    parser.add_argument("--apollo17", action="store_true", help="use the Apollo 17 geophones instead")
    parser.add_argument("--all", action="store_true", help="every eclipse, with two months either side")
    parser.add_argument("--out", type=Path, help="with --all: folder for the tables behind the page and the figure")
    args = parser.parse_args()
    if args.apollo17:
        return apollo17()

    if args.all:
        jobs = list(itertools.product((14, 15, 16), ECLIPSES, (-2, -1, 0, 1, 2)))
    else:
        jobs = [(args.station, args.eclipse, months) for months in (-1, 0, 1)]
    with ProcessPoolExecutor(min(5, len(jobs))) as pool:
        done = [result for result in pool.map(one, jobs) if result]
    if not done:
        sys.exit("That station has no data for this eclipse, or saw too little of it.")
    table = pd.DataFrame([row for row, _ in done])
    table["sun_hidden"] = table.sun_hidden.round(2)
    print(table.round(2).to_string(index=False))
    if args.all:
        total = table[(table.months_away == 0) & (table.sun_hidden > 0.99)]
        for station, group in total.groupby("station"):
            plain = table[(table.station == station) & (table.months_away != 0)].ratio_10_20_hz
            low, middle, high = group.ratio_10_20_hz.quantile([0, 0.5, 1])
            print(
                f"Apollo {station}: {len(group)} total eclipses {low:.2f} to {high:.2f}, middle {middle:.1f};", end=" "
            )
            print(f"{plain.notna().sum()} ordinary months {plain.min():.2f} to {plain.max():.2f}")
        if args.out:
            (args.out / "moonquakes").mkdir(exist_ok=True)
            table.round(3).to_csv(args.out / "moonquakes/eclipses.csv", index=False)
            columns = ["station", "total_eclipse", "hours", "shaking", "sun_hidden"]
            points = pd.DataFrame([p for _, part in done for p in part], columns=columns)
            points = points.groupby(["station", "total_eclipse", "hours"], as_index=False).median()
            points.round(4).to_csv(args.out / "plots/eclipse_shaking.csv", index=False)


if __name__ == "__main__":
    main()
