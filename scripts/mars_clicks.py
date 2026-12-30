#!/usr/bin/env python3
"""Find sudden electrical clicks in Perseverance's microphone recordings.

python scripts/mars_clicks.py 1915 1916

A click is a jump in under 0.1 milliseconds, then a smooth recovery over about 10. Each recording is
compared with the average of three clean clicks. Recordings are 17 MB each and are not saved.
"""

import argparse
import io
import re
from pathlib import Path

import numpy as np
import requests
from scipy.io import wavfile
from scipy.signal import fftconvolve

ARCHIVE = "https://pds-geosciences.wustl.edu/m2020/urn-nasa-pds-mars2020_supercam/data_calibrated_audio"
SHAPE = np.loadtxt(Path(__file__).resolve().parents[1] / "data/mars/click_shape.csv")
RATE, BEFORE = 25000, 25


def find_clicks(sound, match=0.84, sharp=0.55):
    """Return (seconds, match, size) for each click. A negative match means the jump goes down."""
    sound, n = np.asarray(sound, float), len(SHAPE)
    total, square = (np.r_[0, np.cumsum(v)] for v in (sound, sound**2))
    spread = (square[n:] - square[:-n]) - (total[n:] - total[:-n]) ** 2 / n
    score = fftconvolve(sound, SHAPE[::-1], "valid") / np.sqrt(np.maximum(spread, 1e-9))
    left, found = np.abs(score), []
    while left.max() > match:
        start = int(left.argmax())
        middle = start + BEFORE
        near = sound[max(middle - 10, 0) : middle + 60]
        jump = max(abs(sound[i + 2] - sound[i]) for i in range(max(middle - 6, 0), middle + 3))
        if jump > sharp * np.ptp(near) and middle > 0.2 * RATE:
            found.append((middle / RATE, float(score[start]), float(np.ptp(near))))
        left[max(start - n, 0) : start + n] = 0
    return sorted(found)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("sol", type=int, nargs="+", help="Martian day of the mission")
    for sol in parser.parse_args().sol:
        page = requests.get(f"{ARCHIVE}/sol_{sol:05d}/", timeout=60).text
        # ca2 marks the long recordings; the short ones are of laser shots.
        for name in sorted(set(re.findall(r'ascam_sol[^"<>/]*_ca2_[^"<>/]*\.wav', page))):
            rate, sound = wavfile.read(io.BytesIO(requests.get(f"{ARCHIVE}/sol_{sol:05d}/{name}", timeout=120).content))
            clicks = find_clicks(sound) if rate == RATE else []
            print(f"sol {sol}  {name[14:24]}  {len(sound) / rate:.0f} s  {len(clicks)} clicks")
            for seconds, score, size in clicks:
                print(
                    f"    {seconds:8.3f} s   {'up' if score > 0 else 'down':4}  size {size:.3f}  match {abs(score):.2f}"
                )


if __name__ == "__main__":
    main()
