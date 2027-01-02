#!/usr/bin/env python3
"""Why one line of the public Ganalyzer code treats a spiral and its mirror image differently.

The program redraws a galaxy as rings (rows) by angle (columns, 0 to 359 degrees), marks the
bright peaks in each ring, and links peaks from ring to ring into arms. A ring where an arm has
no peak is stored as -1. The next search then uses that -1 as if it were an angle, so it also
looks between -11 and +9 degrees and can pick up a peak that belongs to another arm.

This file is our own short rewrite of that linking step, not the original source, which we do
not redistribute because we found no licence for it. The one-line change we tested is

    if (b-c>=0)                                                  as written
    if (b-c>=0 && peak_groups[peak_group_count][b-c]!=-1)        one line changed

in the function FindPeaks (Ganalyzer, ASCL 1105.011, archived copy of ganalyzer.cpp).

    python tools/gap_marker.py             draws spirals with missing peaks and links their arms
"""

import numpy as np

NO_PEAK, WINDOW, LOOK_BACK, MAX_GAP = -1, 10, 4, 3


def link(peaks, skip_gaps):
    """peaks: boolean array (rings, 360). Returns one row per arm: the angle in each ring, or -1."""
    peaks, arms = peaks.copy(), []
    rings = len(peaks)
    for a in range(rings):
        for start in range(360):
            if not peaks[a, start]:
                continue
            arm = np.full(rings, NO_PEAK)
            arm[a], peaks[a, start], gap = start, False, 0
            for b in range(a + 1, rings):
                for back in range(1, LOOK_BACK + 1):
                    if b - back < 0 or (skip_gaps and arm[b - back] == NO_PEAK):
                        continue
                    middle = arm[b - back]  # without the check, a gap is read as -1 degree
                    for angle in range(middle - WINDOW, middle + WINDOW + 1):
                        if peaks[b, angle % 360]:
                            arm[b], peaks[b, angle % 360], gap = angle, False, 0
                if arm[b] == NO_PEAK:
                    gap += 1
                if gap > MAX_GAP:
                    break
            arms.append(arm)
    return np.array(arms)


def wrong_links(arms, owner):
    """How many peaks were attached to an arm that started on a different arm?"""
    wrong = 0
    for arm in arms:
        rings = np.flatnonzero(arm != NO_PEAK)
        who = [owner[r, arm[r] % 360] for r in rings]
        wrong += sum(w != who[0] for w in who)
    return wrong


def galaxy(rng, rings=35, arms=3, missing=0.35):
    """Peaks of a drawn spiral with some peaks missing. owner says which arm each peak is from."""
    owner = np.full((rings, 360), -1)
    slope, start = rng.uniform(1.0, 3.5), rng.uniform(0, 360)
    for k in range(arms):
        for r in range(rings):
            if rng.random() > missing:
                owner[r, round(start + 360 * k / arms + slope * r + rng.normal(0, 1.5)) % 360] = k
    return owner


def mirror(owner):
    return owner[:, (-np.arange(360)) % 360]


def trial(n=400, seed=1):
    rng = np.random.default_rng(seed)
    out = {False: [0, 0], True: [0, 0]}
    for _ in range(n):
        g = galaxy(rng)
        for side, owner in enumerate((g, mirror(g))):
            for skip, count in out.items():
                count[side] += wrong_links(link(owner >= 0, skip), owner)
    return out


if __name__ == "__main__":
    for skip, (a, b) in trial().items():
        print(
            f"{'one line changed' if skip else 'as written':17s} peaks joined to the wrong arm: {a:5d} in 400 drawn spirals, {b:5d} in their mirror images"
        )
