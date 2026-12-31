#!/usr/bin/env python3
"""Find the same moonquakes coming back at one eclipse after another.

Needs `pip install -e ".[moonquakes]"`.

python scripts/repeating_quakes.py                 one source near Apollo 14, in seven eclipses
python scripts/repeating_quakes.py --all           every fingerprint, eclipses against ordinary full moons
"""

import argparse
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import units as u

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from space import moonquakes as mq

ECLIPSES = ["1971-08-06", "1972-01-30", "1972-07-26", "1974-06-04", "1974-11-29", "1975-05-25", "1975-11-18"]
MISSED = {(15, "1971-08-06"), (15, "1972-07-26"), (16, "1971-08-06"), (16, "1972-01-30")}  # not total, or no data
ORDINARY = [
    *("1971-09-05", "1971-10-04", "1972-02-29", "1972-03-29", "1972-05-28", "1972-06-26", "1972-08-24", "1972-09-23"),
    *("1974-04-06", "1974-05-06", "1974-07-04", "1974-08-03", "1974-09-30", "1974-10-30", "1974-12-29", "1975-01-27"),
    *("1975-03-27", "1975-04-25", "1975-06-23", "1975-07-23", "1975-09-20", "1975-10-20", "1975-12-18", "1976-01-17"),
]
SOURCE = "S14_1971-08-06_+2.38"  # the source in the figure
SPAN, LENGTH = 7, 10 * mq.RATE  # hours around full moon, and samples in a fingerprint


def load(job):
    station, day = job
    return job, mq.waveform(station, mq.full_moon(day) - SPAN / 2 * u.hour, SPAN)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--all", action="store_true", help="run the full test at all three stations")
    parser.add_argument("--out", type=Path, help="folder for the tables behind the page and the figure")
    args = parser.parse_args()

    prints = np.load(ROOT / "data/moonquakes/fingerprints.npz")
    stations, days = ((14, 15, 16), ECLIPSES + ORDINARY) if args.all else ((14,), ECLIPSES)
    jobs = [(station, day) for station in stations for day in days if (station, day) not in MISSED]
    with ThreadPoolExecutor(4) as pool:
        signals = {job: signal for job, signal in pool.map(load, jobs) if signal is not None}

    times, waves = [], {}
    for day in ECLIPSES:
        signal = signals[14, day]
        found = [hit for hit in mq.repeats(signal, [prints[SOURCE][:LENGTH]]) if hit[1] > 0]
        times += [(day, at / mq.RATE / 3600 - SPAN / 2, match) for at, match in found]
        at = max(found, key=lambda hit: hit[1])[0]
        waves[day] = signal[at : at + 8 * mq.RATE] / np.abs(signal[at : at + 8 * mq.RATE]).max()
    times = pd.DataFrame(times, columns=["eclipse", "hours_from_full_moon", "match"])
    print("one source near Apollo 14, hours from full moon:")
    for day, group in times.groupby("eclipse"):
        print(f"  {day}: " + " ".join(f"{hour:+.2f}" for hour in group.hours_from_full_moon))

    if args.all:
        rows, tally = [], []
        for (station, day), signal in signals.items():
            # An eclipse is never matched with fingerprints taken from itself.
            others = [prints[k][:LENGTH] for k in prints if k.startswith(f"S{station}") and day not in k]
            found = mq.repeats(signal, others)
            rows += [(station, day, day in ECLIPSES, at / mq.RATE / 3600 - SPAN / 2, match) for at, match in found]
            tally.append((station, day in ECLIPSES, sum(m > 0 for _, m in found), sum(m < 0 for _, m in found)))
        tally = pd.DataFrame(tally, columns=["station", "eclipse", "repeats", "upside_down"])
        total = tally.groupby(["station", "eclipse"]).agg(["sum", "count"])
        print("\n", total.drop(columns=[("upside_down", "count")]).to_string())
        if args.out:
            table = pd.DataFrame(rows, columns=["station", "date", "eclipse", "hours_from_full_moon", "match"])
            table.round(3).to_csv(args.out / "moonquakes/repeats.csv", index=False)
    if args.out:
        times.round(3).to_csv(args.out / "plots/repeat_times.csv", index=False)
        pd.DataFrame(waves).round(3).to_csv(args.out / "plots/repeat_waves.csv", index=False)


if __name__ == "__main__":
    main()
