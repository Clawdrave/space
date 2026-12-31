"""How warm the top of the Moon's soil gets, worked out from sunlight and the heat flowing down through the soil.

The soil properties follow Hayne et al. (2017), doi:10.1002/2017JE005387.
"""

from __future__ import annotations

import numpy as np
from scipy.linalg import solve_banded

RADIATION = 5.670374e-8  # Stefan-Boltzmann constant
SUNLIGHT = 1361.0  # watts per square metre
GLOW = 0.95  # how well the soil radiates heat
MONTH = 29.5306 * 86400  # seconds from noon to noon


def absorbed(north, angle):
    """Sunlight taken in by flat ground. `angle` is how far the Sun is past noon, in radians."""
    height = max(np.cos(np.radians(north)) * np.cos(angle), 0.0)
    slant = np.arccos(height)
    reflected = 0.12 + 0.06 * (slant / (np.pi / 4)) ** 3 + 0.25 * (slant / (np.pi / 2)) ** 8
    return SUNLIGHT * height * (1 - min(reflected, 1))


def surface(north, angle, hidden, step=20.0, months=8):
    """Surface temperature in kelvin for every minute. `hidden` is the fraction of the Sun hidden in each minute."""
    gaps = 0.0015 * 1.09 ** np.arange(47)
    depth = np.concatenate([[0], np.cumsum(gaps)])
    density = 1800 - 700 * np.exp(-depth / 0.06)
    solid = 3.4e-3 - (3.4e-3 - 7.4e-4) * (1800 - density) / 700
    thick = np.concatenate([[gaps[0] / 2], (gaps[1:] + gaps[:-1]) / 2, [gaps[-1] / 2]])
    turn = 2 * np.pi / MONTH

    def advance(warm, power, seconds):
        conduct = solid * (1 + 2.7 * (warm / 350) ** 3)
        flow = (conduct[1:] + conduct[:-1]) / 2 / gaps
        heat = -3.6125 + 2.7431 * warm + 2.3616e-3 * warm**2 - 1.2340e-5 * warm**3 + 8.9093e-9 * warm**4
        store = density * heat * thick / seconds
        bands = np.zeros((3, len(warm)))
        bands[0, 1:], bands[2, :-1] = -flow, -flow
        bands[1] = store + np.append(flow, 0) + np.append(0, flow)
        known = store * warm
        bands[1, 0] += 4 * GLOW * RADIATION * warm[0] ** 3
        known[0] += power + 3 * GLOW * RADIATION * warm[0] ** 4
        known[-1] += 0.018  # heat from deep inside the Moon
        return solve_banded((1, 1), bands, known)

    warm, long = np.full(len(depth), 250.0), 1800.0
    count = int(months * MONTH / long)
    for i in range(count):
        warm = advance(warm, absorbed(north, angle - turn * (count - i) * long), long)
    out = np.empty(len(hidden))
    for minute, part in enumerate(hidden):
        for _ in range(int(60 / step)):
            warm = advance(warm, absorbed(north, angle + turn * 60 * minute) * (1 - part), step)
        out[minute] = warm[0]
    return out
