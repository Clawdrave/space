import numpy as np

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
