#!/usr/bin/env python3
"""Ask what the shaking in a total eclipse follows: the dark, the cold, or how fast the ground changes temperature.

Needs `pip install -e ".[moonquakes]"`. Takes about a minute.

python scripts/shaking_and_temperature.py               every total eclipse, with a model of the soil
python scripts/shaking_and_temperature.py --measured    two eclipses in 1974, with Apollo 15's own thermometers
"""

import argparse
import itertools
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import units as u
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from eclipse_shaking import BEGAN, ECLIPSES

from space import moonquakes as mq
from space.temperature import surface

THERMOMETERS = "https://pds-geosciences.wustl.edu/lunar/urn-nasa-pds-a15_17_hfe_concatenated/data/split/"


def smooth(values, width=11):
    """Running median that ignores gaps."""
    padded = np.pad(values, width // 2, constant_values=np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmedian(np.lib.stride_tricks.sliding_window_view(padded, width), axis=1)


def match(shaking, hidden, warm):
    """Rank correlation of the shaking with change, dark and cold, from first shadow to 30 minutes after the last."""
    use = np.isfinite(shaking) & ((hidden > 0) | (np.roll(hidden, 30) > 0))
    ideas = {"change": np.abs(np.gradient(warm)), "dark": hidden, "cold": -warm}
    return {name: spearmanr(idea[use], shaking[use])[0] for name, idea in ideas.items()}


def one(job):
    """One total eclipse at one station, or None."""
    station, eclipse = job
    start = mq.full_moon(eclipse) - 6 * u.hour
    if start.isot[:10] < BEGAN[station]:
        return None
    hidden = mq.sun_hidden(station, mq.minutes(start))
    if hidden.max() < 0.99:
        return None
    shaking = mq.record(station, start)[:, 2]
    shaking[~(shaking > 0)] = np.nan
    if np.isfinite(shaking[hidden > 0.1]).sum() < 20:
        return None
    north, east = mq.SITES[station]
    warm = surface(north, np.radians(east) - 2 * np.pi * 6 / (29.5306 * 24), hidden)
    return station, eclipse, start.isot, smooth(shaking), hidden, warm


def measured(results):
    """The same test with thermometers lying on the ground at Apollo 15."""
    for file, sensor in (("a15p1f3", "TC11"), ("a15p2f3", "TC21")):
        table = pd.read_csv(f"{THERMOMETERS}{file}_split.tab")
        times = pd.to_datetime(table.Time, utc=True).dt.tz_localize(None)
        for _, eclipse, start, shaking, hidden, _ in results:
            minute = (times - pd.Timestamp(start)).dt.total_seconds().to_numpy() / 60
            near = (minute > 0) & (minute < 719)
            warm = np.interp(np.arange(720) + 0.5, minute[near], table[sensor].to_numpy()[near])
            scores = match(shaking, hidden, smooth(warm, 15))
            print(eclipse, sensor, f"{warm.max():.0f} to {warm.min():.0f} K", end="  ")
            print(", ".join(f"{name} {score:+.2f}" for name, score in scores.items()))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--measured", action="store_true", help="use Apollo 15's thermometers instead of the model")
    parser.add_argument("--out", type=Path, help="save the table here")
    args = parser.parse_args()
    jobs = [(15, "1974-06-04"), (15, "1974-11-29")] if args.measured else itertools.product((14, 15, 16), ECLIPSES)
    with ProcessPoolExecutor(5) as pool:
        results = [result for result in pool.map(one, jobs) if result]
    if args.measured:
        return measured(results)
    rows = [{"station": r[0], "eclipse": r[1]} | match(*r[3:]) for r in results]
    table = pd.DataFrame(rows).round(2)
    print(table.to_string(index=False))
    print(table.groupby("station")[["change", "dark", "cold"]].median().round(2))
    if args.out:
        table.to_csv(args.out, index=False)


if __name__ == "__main__":
    main()
