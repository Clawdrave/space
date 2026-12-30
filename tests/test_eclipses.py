import sys
from pathlib import Path

import numpy as np
import pandas as pd

from space import eclipses


def fake(centres, depth=0.0016, noise=2e-4):
    time = np.arange(0, 27, 2 / 1440)
    flux = 1 + np.random.default_rng(1).normal(0, noise, len(time)) + 5e-4 * np.sin(time / 1.3)
    for centre in centres:
        flux += eclipses.trapezoid(time, centre, depth, 0.078, 0.8)
    return time, flux


def orbit(shift):
    number = np.arange(8)
    centres = 1.5 + 3.3192 * number + shift * (number % 2)
    fit = eclipses.measure(*fake(centres), centres + 0.004)
    assert np.all(np.abs(fit["time"] - centres) < 5 * fit["time_error"])
    assert np.allclose(fit["depth_ppm"], 1600, atol=200)
    return eclipses.compare_orbits(number, fit["time"], fit["time_error"])


def test_two_stars_are_told_apart_by_timing():
    result = orbit(-0.018)
    assert result["one_chi2"] > 20 * result["two_chi2"]
    assert abs(result["two_period"] - 6.6384) < 0.002
    assert abs(result["shift_minutes"] + 25.9) < 3


def test_evenly_spaced_dips_need_only_one_object():
    result = orbit(0.0)
    assert result["one_chi2"] < 25
    assert abs(result["shift_minutes"]) < 4 * result["shift_error"]


def test_speeds_give_back_the_masses():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    from weigh_stars import fit_orbit, masses

    when = 2457000 + np.array([1.0, 3.1, 4.4, 8.0])
    wave = np.sin(2 * np.pi * (when - 2457000 - 0.5) / 6.8)
    table = pd.DataFrame(
        {"hjd": when, "speed_1": 10 + 70 * wave, "error_1": 1.0, "speed_2": 10 - 80 * wave, "error_2": 1.0}
    )
    best, _, chi2, _ = fit_orbit(table, 6.8, 0.001, 0.5)
    assert chi2 < 0.01
    # The faster star is the lighter one.
    one, two = masses(6.8, best[2], best[3])
    assert abs(one / two - 80 / 70) < 0.01
