#!/usr/bin/env python3
"""Work out when Skylab photo SL3-121-2332 was taken, from the atolls in it. Works offline.

For every daylight pass in the mission, put the camera on Skylab's orbit, let it point
anywhere, and see how closely the atolls land where the photo shows them.
"""

from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.spatial.transform import Rotation

from space import passes

DATA = Path(__file__).resolve().parents[1] / "data/coldwar"
CENTRE, FOCAL = np.array([880, 993]), 3210  # pixels: calibration crosses 10 mm apart, 100 mm lens


def miss(camera, ground, pixels):
    """Typical distance (pixels) between where atolls should appear and where they do, at the best pointing."""
    rays = np.column_stack([(pixels - CENTRE) / FOCAL, np.ones(len(pixels))])
    rays /= np.linalg.norm(rays, axis=1)[:, None]
    lines = ground - camera
    start = Rotation.align_vectors(lines / np.linalg.norm(lines, axis=1)[:, None], rays)[0]

    def error(turn):
        x, y, z = Rotation.from_rotvec(turn).inv().apply(lines).T
        return np.concatenate(
            [(x / z * FOCAL + CENTRE[0] - pixels[:, 0]) / 2, y / z * FOCAL + CENTRE[1] - pixels[:, 1]]
        )

    return np.sqrt(np.mean(least_squares(error, start.as_rotvec()).fun ** 2))


def rank_passes(start=datetime(1973, 7, 28, 20), end=datetime(1973, 9, 25, 20)):
    points = pd.read_csv(DATA / "skylab_2332_points.csv")
    ground = np.array([passes.site(a, b)[0] for a, b in zip(points.lat, points.lon)])
    pixels = points[["x_px", "y_px"]].to_numpy(float)
    orbits = [
        (passes.epoch(a), passes.load_orbit(a, b))
        for a, b in pd.read_csv(DATA / "skylab_orbits.csv").itertuples(index=False)
    ]

    def camera(when):
        return passes.position(min(orbits, key=lambda o: abs(o[0] - when))[1], when)

    def score(when):
        return miss(camera(when), ground, pixels)

    found, when = [], start
    while when < end:
        sat = min(orbits, key=lambda o: abs(o[0] - when))[1]
        for p in passes.passes(sat, when, when + timedelta(days=1), points.lat.mean(), points.lon.mean(), step=60):
            if p["elevation"] < 10 or passes.sun_elevation(p["best"], -16, -145) < 3:
                continue
            best = p["best"]
            for reach, step in ((300, 30), (30, 5), (5, 1)):
                best = min((best + timedelta(seconds=s) for s in range(-reach, reach + 1, step)), key=score)
            found.append((score(best), best, passes.sun_elevation(best, -16, -145)))
        when += timedelta(days=1)
    return sorted(found)


if __name__ == "__main__":
    print("typical miss   time (UTC)            Sun")
    for error, when, sun in rank_passes()[:8]:
        print(f"{error:8.1f} px   {when:%Y-%m-%d %H:%M:%S}   {sun:3.0f} deg")
