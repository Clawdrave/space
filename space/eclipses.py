"""Time individual eclipses, and tell one orbiting object from two eclipsing stars."""

import numpy as np
from scipy.optimize import least_squares


def trapezoid(x, centre, depth, width, slope):
    """Flat light with one dip. `slope` is the share of the dip spent going in and out."""
    return -depth * np.clip((width / 2 - np.abs(x - centre)) / (width / 2 * slope), 0, 1)


def measure(time, flux, guesses, width=0.08, window=0.2) -> dict:
    """Fit all eclipses together: one shared shape, but a separate time and depth for each."""
    parts = []
    for guess in guesses:
        near = np.abs(time - guess) < window
        level = np.median(flux[near])
        parts.append((time[near] - guess, flux[near] / level))
    depth = max(1 - np.min([np.percentile(y, 3) for _, y in parts]), 1e-5)

    def residual(p):
        out = []
        for i, (x, y) in enumerate(parts):
            centre, deep, a, b, c = p[2 + 5 * i : 7 + 5 * i]
            out.append(
                y
                - 1
                - depth * (a + b * x / window + c * (x / window) ** 2)
                - trapezoid(x, centre, depth * deep, p[0], p[1])
            )
        return np.concatenate(out) / depth

    start = [width, 0.8] + [0, 1, 0, 0, 0] * len(parts)
    low = [width / 3, 0.05] + [-window / 3, 0, -5, -5, -5] * len(parts)
    high = [width * 3, 1.0] + [window / 3, 5, 5, 5, 5] * len(parts)
    fit = least_squares(
        residual, start, bounds=(low, high), x_scale=[width / 5, 0.2] + [width / 20, 0.1, 0.1, 0.1, 0.1] * len(parts)
    )
    error = np.sqrt(np.diag(np.linalg.pinv(fit.jac.T @ fit.jac)) * np.var(fit.fun))
    return {
        "time": np.asarray(guesses) + fit.x[2::5],
        "time_error": error[2::5],
        "depth_ppm": 1e6 * depth * fit.x[3::5],
        "depth_error": 1e6 * depth * error[3::5],
        "hours": 24 * fit.x[0],
        "hours_error": 24 * error[0],
    }


def compare_orbits(number, time, error) -> dict:
    """Fit evenly spaced dips (one object) and alternating dips (two eclipsing stars)."""
    number, weight = np.asarray(number), 1 / np.asarray(error)

    def solve(columns):
        matrix = np.column_stack(columns).astype(float) * weight[:, None]
        answer = np.linalg.lstsq(matrix, time * weight, rcond=None)[0]
        covariance = np.linalg.inv(matrix.T @ matrix)
        return answer, covariance, (time * weight - matrix @ answer) / weight

    odd = number % 2 == 1
    one, _, one_left = solve([number, np.ones(len(number))])
    two, two_cov, two_left = solve([number, ~odd, odd])
    shift = two[2] - two[1]
    return {
        "one_period": one[0],
        "one_chi2": float(np.sum((one_left * weight) ** 2)),
        "two_period": 2 * two[0],
        "two_period_error": 2 * np.sqrt(two_cov[0, 0]),
        "two_epoch": two[1],
        "two_chi2": float(np.sum((two_left * weight) ** 2)),
        "two_left_minutes": 1440 * two_left,
        "shift_minutes": 1440 * shift,
        "shift_error": 1440 * np.sqrt(two_cov[1, 1] + two_cov[2, 2] - 2 * two_cov[1, 2]),
        "second_phase": 0.5 + shift / (2 * two[0]),
    }
