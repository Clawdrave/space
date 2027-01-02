#!/usr/bin/env python3
"""Measure which way a spiral galaxy winds with a fixed formula: no training and no network.

A logarithmic spiral becomes a straight slanted line once the picture is redrawn with angle
across and log(radius) upward. The Fourier power of slants one way, minus the power of slants
the other way, gives a score from -1 to +1. Positive means clockwise (arms like the letter Z).
Mirroring the picture changes the sign of the score and nothing else.

    python tools/plain_direction.py        runs a self-test on drawn spirals
"""

import numpy as np
from scipy.ndimage import map_coordinates

ANGLES, RADII = 128, 48


def score(image, inner=5.0, outer=46.0):
    """image: 2-D array, north up and east left, row 0 at the top, galaxy centred. Radii in pixels."""
    centre_y, centre_x = (image.shape[0] - 1) / 2, (image.shape[1] - 1) / 2
    log_r = np.linspace(np.log(inner), np.log(outer), RADII)
    angle = (np.arange(ANGLES) + 0.5) * 2 * np.pi / ANGLES
    r = np.exp(log_r)[:, None]
    polar = map_coordinates(image, [centre_y - r * np.sin(angle)[None], centre_x + r * np.cos(angle)[None]], order=1)
    polar = polar - polar.mean(1, keepdims=True)
    polar /= polar.std(1, keepdims=True) + 1e-6
    polar *= np.hanning(RADII + 2)[1:-1][:, None]
    power = np.abs(np.fft.fft2(np.pad(polar, ((0, RADII), (0, 0))))) ** 2
    k = np.fft.fftfreq(2 * RADII, log_r[1] - log_r[0]) * 2 * np.pi
    clockwise = counter = 0.0
    for arms in (1, 2, 3, 4):
        pitch = np.degrees(np.arctan2(arms, np.abs(k)))
        ok = (pitch > 8) & (pitch < 50)
        weight = 0.5 if arms == 1 else 1.0
        clockwise += weight * power[ok & (k < 0), arms].sum()
        counter += weight * power[ok & (k > 0), arms].sum()
    return (clockwise - counter) / (clockwise + counter)


def draw(pitch=22.0, arms=2, noise=0.0, seed=0, size=128):
    """A drawn clockwise spiral, for testing."""
    y, x = np.mgrid[:size, :size]
    x, y = x - (size - 1) / 2, (size - 1) / 2 - y
    r, t = np.hypot(x, y) + 1e-3, np.arctan2(y, x)
    disc = np.exp(-r / 18) * (1 + 0.6 * np.cos(arms * (t - np.log(r) / np.tan(np.radians(pitch)))))
    return disc + np.random.default_rng(seed).normal(0, noise, disc.shape)


if __name__ == "__main__":
    print("arms  pitch  noise   score  mirrored")
    for arms, pitch, noise in ((2, 22, 0), (2, 12, 0.02), (3, 30, 0.02), (4, 20, 0.05)):
        s = draw(pitch, arms, noise)
        print(f"{arms:4d} {pitch:6d} {noise:6.2f} {score(s):+7.2f} {score(s[:, ::-1]):+9.2f}")
