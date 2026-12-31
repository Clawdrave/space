#!/usr/bin/env python3
"""Do the repeating quakes travel through the ground, or are they creaks right at the sensor?

A creak at the sensor starts at every pitch at once. Waves that cross layered ground spread out, so some
pitches arrive later. This adds up the repeats of each quake, times each pitch, and compares the delay with
made-up creaks put through the same steps. Needs `pip install -e ".[moonquakes]"`.

python scripts/ground_or_creak.py
"""

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import units as u

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts")]

from repeating_quakes import ECLIPSES, LENGTH, MISSED, SPAN

from space import moonquakes as mq

LEVELS = (0.15, 0.25, 0.4)
CREAKS = 300
HALF = 25 * mq.RATE
SECONDS = np.arange(2 * HALF) / mq.RATE - 25


def load(job):
    station, day = job
    return job, mq.waveform(station, mq.full_moon(day) - SPAN / 2 * u.hour, SPAN, band=(1, 24))


def stack(fingerprint, signals):
    """The typical shape of a quake, from every repeat of it."""
    pieces = []
    for signal in signals:
        for at, match in mq.repeats(signal, [fingerprint]):
            if match > 0 and at > HALF and at + HALF < len(signal):
                piece = signal[at - HALF : at + HALF]
                pieces.append(piece / np.sqrt((piece[HALF : HALF + 8 * mq.RATE] ** 2).mean()))
    return np.median(pieces, axis=0) if len(pieces) >= 5 else None, len(pieces)


def measure(job):
    name, shape, count = job
    rng, loud, rows = np.random.default_rng(3), mq.loudness(shape), []
    fakes = [mq.loudness(mq.creak(loud, SECONDS, rng)) for _ in range(CREAKS)]
    for level in LEVELS:
        real = mq.delay(mq.starts(loud, SECONDS, level))
        fake = np.array([mq.delay(mq.starts(one, SECONDS, level)) for one in fakes])
        fake = fake[np.isfinite(fake)]
        if np.isfinite(real) and len(fake) > CREAKS / 2:
            low, high = np.percentile(fake, [2.5, 97.5])
            rows.append((name, int(name[1:3]), count, level, real, low, high, (fake >= real).mean()))
    return rows, loud, fakes[0]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", type=Path, help="folder for the tables behind the page and the figure")
    args = parser.parse_args()

    prints = np.load(ROOT / "data/moonquakes/fingerprints.npz")
    jobs = [(station, day) for station in (14, 15, 16) for day in ECLIPSES if (station, day) not in MISSED]
    with ThreadPoolExecutor(4) as pool:
        signals = {job: signal for job, signal in pool.map(load, jobs) if signal is not None}
    shapes = []
    for name in prints:
        here = [signal for (station, _), signal in signals.items() if station == int(name[1:3])]
        shape, count = stack(prints[name][:LENGTH], here)
        if shape is not None:
            shapes.append((name, shape, count))
    with ProcessPoolExecutor(4) as pool:
        done = {job[0]: result for job, result in zip(shapes, pool.map(measure, shapes))}

    columns = ["fingerprint", "station", "repeats", "level", "delay", "creak_low", "creak_high", "chance"]
    table = pd.DataFrame([row for rows, *_ in done.values() for row in rows], columns=columns)
    print("delay: seconds later for each step up in pitch. chance: share of made-up creaks with as long a delay.\n")
    print(table.round(3).to_string(index=False))
    if args.out:
        table.round(3).to_csv(args.out / "moonquakes/arrival_by_pitch.csv", index=False)
        name = "S15_1975-11-18_-0.35"
        near = (SECONDS > -2) & (SECONDS < 6)
        frame = {"seconds": SECONDS[near]}
        for kind, loud in (("quake", done[name][1]), ("creak", done[name][2])):
            frame |= {f"{kind}_{a}_{b}_hz": row[near] / row[near].max() for (a, b), row in zip(mq.PITCHES, loud)}
        pd.DataFrame(frame).round(3).to_csv(args.out / "plots/arrival_by_pitch.csv", index=False)


if __name__ == "__main__":
    main()
