"""Worlds beyond Neptune: fit an orbit, predict a position, and stack pictures along a moving object's path."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import least_squares

iers.conf.auto_download = False
iers.conf.iers_degraded_accuracy = "ignore"

GM_SUN = 0.01720209895**2  # au^3 / day^2
LIGHT = 173.144632674  # au / day
MASSES = {
    "sun": 1.0000059,
    "jupiter": 1 / 1047.3486,
    "saturn": 1 / 3497.9,
    "uranus": 1 / 22902.98,
    "neptune": 1 / 19412.24,
}
CERRO_TOLOLO = EarthLocation.from_geodetic(-70.80628 * u.deg, -30.16606 * u.deg, 2215 * u.m)
NICKNAMES = {  # ours, not official
    2: "Silvester",
    3: "Callie",
    4: "Samhain",
    5: "Reveillon",
    6: "Omisoka",
    7: "Capodanno",
    8: "Nochevieja",
    9: "Seollal",
    10: "Hatsuyume",
}
SCALE = np.array([1e-6, 1e-6, 1e-8, 1e-8, 0.1, 1e-5])


def observer(mjd_utc):
    """The telescope's place in the Solar System (au), and the time in TDB."""
    time = Time(np.atleast_1d(mjd_utc), format="mjd", scale="utc")
    earth = get_body_barycentric("earth", time).xyz.to_value(u.au).T
    return earth + CERRO_TOLOLO.get_gcrs_posvel(time)[0].xyz.to_value(u.au).T, time.tdb.mjd


@dataclass
class Orbit:
    """Direction (rad), its drift (rad/day), distance (au) and its drift (au/day), seen from the barycentre."""

    values: np.ndarray
    epoch: float
    covariance: np.ndarray
    chi2: float
    residuals: np.ndarray  # arcsec, one row (RA, Dec) for each position

    def state(self, values=None):
        ra, dec, ra_rate, dec_rate, distance, speed = self.values if values is None else values
        out = np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
        east = np.array([-np.sin(ra), np.cos(ra), 0])
        north = np.array([-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)])
        return distance * out, speed * out + distance * (ra_rate * east + dec_rate * north)

    def elements(self, values=None):
        """Semi-major axis (au), eccentricity and tilt to the Earth's orbit (degrees), about the barycentre."""
        x, v = self.state(values)
        gm = GM_SUN * sum(MASSES.values())
        size = 1 / (2 / np.linalg.norm(x) - v @ v / gm)
        spin = np.cross(x, v)
        shape = np.linalg.norm(np.cross(v, spin) / gm - x / np.linalg.norm(x))
        tilt = np.radians(23.4392911)
        pole = (spin[2] * np.cos(tilt) - spin[1] * np.sin(tilt)) / np.linalg.norm(spin)
        return np.array([size, shape, np.degrees(np.arccos(pole))])

    def errors(self, draws=300):
        random = (
            np.random.default_rng(0).multivariate_normal(
                self.values / SCALE, self.covariance / np.outer(SCALE, SCALE), draws
            )
            * SCALE
        )
        return np.std([self.elements(v) for v in random], axis=0)

    def predict(self, mjd_utc):
        """RA and Dec (degrees), distance (au), and the 2x2 error matrix on the sky (arcsec^2) for one moment."""
        place, time = observer(mjd_utc)
        path = _Path(self.epoch, time)
        sky, distance = path.sky(self, self.values, place, time)
        slope = np.empty((2, 6))
        for i, step in enumerate(SCALE):
            moved = self.values.copy()
            moved[i] += step
            slope[:, i] = (path.sky(self, moved, place, time)[0][0] - sky[0]) / step
        slope[0] *= np.cos(sky[0, 1])
        slope = np.degrees(slope) * 3600
        ra, dec = np.degrees(sky[0])
        return ra % 360, dec, distance[0], slope @ self.covariance @ slope.T


class _Path:
    """Moves a massless body under the pull of the Sun and the four giant planets."""

    def __init__(self, epoch, times):
        self.epoch, low, high = epoch, min(epoch, times.min()) - 30, max(epoch, times.max()) + 30
        grid = np.linspace(low, high, max(12, int((high - low) / 10)))
        clock = Time(grid, format="mjd", scale="tdb")
        self.pulls = [
            (GM_SUN * mass, CubicSpline(grid, get_body_barycentric(body, clock).xyz.to_value(u.au).T))
            for body, mass in MASSES.items()
        ]

    def _motion(self, time, state):
        pull = np.zeros(3)
        for gm, where in self.pulls:
            gap = where(time) - state[:3]
            pull += gm * gap / np.linalg.norm(gap) ** 3
        return np.r_[state[3:], pull]

    def sky(self, orbit, values, places, times):
        start, seen, distance = np.r_[orbit.state(values)], np.empty((len(times), 2)), np.empty(len(times))
        for side in (times >= self.epoch, times < self.epoch):
            if not side.any():
                continue
            end = times[side].max() + 1 if times[side][0] >= self.epoch else times[side].min() - 1
            run = solve_ivp(self._motion, (self.epoch, end), start, "DOP853", dense_output=True, rtol=1e-12, atol=1e-14)
            for k in np.where(side)[0]:
                state = run.sol(times[k])
                gap = state[:3] - places[k]
                for _ in range(2):  # we see it where it was when the light left
                    gap = state[:3] - state[3:] * np.linalg.norm(gap) / LIGHT - places[k]
                distance[k] = np.linalg.norm(gap)
                seen[k] = np.arctan2(gap[1], gap[0]), np.arcsin(gap[2] / distance[k])
        return seen, distance


def fit(mjd_utc, ra, dec, error_arcsec) -> Orbit:
    """Best orbit through positions given in degrees. Needs two or more nights."""
    places, times = observer(mjd_utc)
    ra, dec = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float))
    error = np.radians(np.asarray(error_arcsec, float) / 3600)
    epoch, narrow = float(round(times.mean())), np.cos(dec.mean())
    path, blank = _Path(epoch, times), Orbit(np.zeros(6), epoch, np.eye(6), 0, np.empty(0))

    def misses(values):
        sky, _ = path.sky(blank, values, places, times)
        east = ((sky[:, 0] - ra + np.pi) % (2 * np.pi) - np.pi) * narrow
        return np.r_[east / error, (sky[:, 1] - dec) / error]

    def slopes(values):
        return np.column_stack([(misses(values + h) - misses(values - h)) / (2 * h.sum()) for h in np.diag(SCALE)])

    tries = [
        least_squares(misses, [ra.mean(), dec.mean(), 2e-5, 8e-6, start, 0], slopes, x_scale=SCALE, max_nfev=60)
        for start in (38, 44)
    ]
    best = min(tries, key=lambda r: r.cost)
    slope = slopes(best.x) * SCALE
    covariance = np.linalg.inv(slope.T @ slope) * np.outer(SCALE, SCALE)
    arcsec = np.degrees(best.fun.reshape(2, -1) * error).T * 3600
    return Orbit(best.x, epoch, covariance, 2 * best.cost, arcsec)


def miss(orbit: Orbit, mjd_utc, ra, dec):
    """How far a position is from the prediction: (across, along) the error ellipse, and its two widths, in arcsec."""
    r, d, _, spread = orbit.predict(mjd_utc)
    size, axes = np.linalg.eigh(spread)
    gap = np.array([((ra - r + 180) % 360 - 180) * np.cos(np.radians(d)), dec - d]) * 3600
    return axes.T @ gap, np.sqrt(size)


def cut_out(image, header, sky: WCS, size: int):
    """Resample one picture onto a small common grid, so that stars line up exactly."""
    rows, columns = np.mgrid[:size, :size]
    x, y = WCS(header).all_world2pix(*sky.all_pix2world(columns, rows, 0), 0)
    return map_coordinates(np.nan_to_num(np.asarray(image, np.float32)), [y, x], order=3, cval=0, output=np.float32)


def stack(cuts, hours, speed, blur=1.8):
    """Remove everything that stays still, then add the pictures along a motion in pixels per hour.

    Returns a map in units of its own noise. An object moving at `speed` shows up as a dot.
    """
    cuts = np.array(cuts, np.float32)
    cuts -= np.median(cuts, axis=(1, 2), keepdims=True)
    still = np.median(cuts, axis=0)
    # Bright stars never subtract perfectly, so hide them.
    noise = 1.4826 * np.median(np.abs(cuts - still), axis=(1, 2))
    hidden = gaussian_filter((still > 4 * np.median(noise)).astype(float), 1.5) > 0.05
    total, weight = np.zeros(still.shape), np.zeros(still.shape)
    bright = still > 4 * np.median(noise)
    for cut, hour, sigma in zip(cuts, hours, noise):
        scale = (cut[bright] @ still[bright]) / (still[bright] @ still[bright]) if bright.any() else 1.0
        left = np.clip(cut - scale * still, -5 * sigma, 5 * sigma) * ~hidden
        rows, columns = np.mgrid[: cut.shape[0], : cut.shape[1]].astype(float)
        where = [rows + speed[1] * hour, columns + speed[0] * hour]
        w = max(scale, 0) / sigma**2
        total += w * map_coordinates(gaussian_filter(left, blur), where, order=1)
        weight += w * max(scale, 0) * map_coordinates(gaussian_filter((~hidden).astype(float), blur), where, order=1)
    result = np.where(weight > 0.4 * weight.max(), total / np.sqrt(np.maximum(weight, 1e-12)), 0)
    return result / (1.4826 * np.median(np.abs(result[result != 0])))
