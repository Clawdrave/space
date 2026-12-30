#!/usr/bin/env python3
"""Test the orbit of BD-01 454 against star speeds measured in 2016, and weigh both stars.

python scripts/weigh_stars.py

The eclipse times are from TESS in 2026. The speeds in km/s are from Kounkel et al. 2021 (APOGEE), via VizieR.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from space import eclipses

DATA = Path(__file__).resolve().parents[1] / "data/eclipses"
EXTRA = 1.0  # km/s, added to the published errors, which are usually too small


def fit_orbit(speeds, period, period_error, eclipse):
    """Fit a circular orbit whose eclipse falls at the TESS time. The period may move within its error."""
    when = speeds.hjd.to_numpy() - 2457000
    error = np.r_[np.hypot(speeds.error_1, EXTRA), np.hypot(speeds.error_2, EXTRA)]
    measured = np.r_[speeds.speed_1, speeds.speed_2]
    n = len(when)

    def residual(p):
        wave = np.sin(2 * np.pi * (when - eclipse) / (period + p[0] * period_error))
        return np.r_[(measured - np.r_[p[1] + p[2] * wave, p[1] - p[3] * wave]) / error, p[0]]

    # Several starting points, because the match can have more than one low spot.
    starts = [[shift, 13, side * 75, side * 75] for shift in np.linspace(-3, 3, 13) for side in (-1, 1)]
    best = min((least_squares(residual, start) for start in starts), key=lambda fit: fit.cost)
    covariance = np.linalg.inv(best.jac.T @ best.jac)
    return best.x, covariance, 2 * best.cost, 2 * n + 1 - 4


def masses(period, one, two):
    """Masses in Suns for an orbit seen edge-on, as it nearly is when the stars eclipse."""
    total = 1.0361e-7 * (abs(one) + abs(two)) ** 2 * period
    return total * abs(two), total * abs(one)


def main() -> None:
    speeds = pd.read_csv(DATA / "bd-01_454_speeds.csv")
    dips = pd.read_csv(DATA / "bd-01_454.csv").query("used")
    orbit = eclipses.compare_orbits(dips.dip, dips.time.to_numpy(), dips.time_error.to_numpy())
    period, error, eclipse = orbit["two_period"], orbit["two_period_error"], orbit["two_epoch"]
    for name, share in (("two eclipses per orbit", 1), ("one eclipse per orbit", 2)):
        # When the period is halved, either star may be the one labelled first on a given night.
        tries = []
        for swap in range(4):
            table = speeds.copy()
            for night in (1, 2):
                if swap >> (night - 1) & 1:
                    table.loc[night, ["speed_1", "error_1", "speed_2", "error_2"]] = table.loc[
                        night, ["speed_2", "error_2", "speed_1", "error_1"]
                    ].to_numpy()
            tries.append(fit_orbit(table, period / share, error / share, eclipse))
        best, covariance, chi2, free = min(tries, key=lambda t: t[2])
        print(f"{name}: {period / share:.4f} d, chi-squared {chi2:.1f} for {free} degrees of freedom")
        if share == 1:
            draws = np.random.default_rng(1).multivariate_normal(best, covariance, 5000)
            weights = np.array([masses(period, d[2], d[3]) for d in draws])
            one, two = masses(period, best[2], best[3])
            print(
                f"  period with the speeds: {period + best[0] * error:.5f} +- {covariance[0, 0] ** 0.5 * error:.5f} d"
            )
            print(f"  orbital speeds: {abs(best[2]):.1f} and {abs(best[3]):.1f} km/s")
            print(f"  masses: {one:.2f} +- {weights[:, 0].std():.2f} and {two:.2f} +- {weights[:, 1].std():.2f} Suns")


if __name__ == "__main__":
    main()
