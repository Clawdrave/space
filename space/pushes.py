"""Is something pushing an asteroid sideways? Fits an orbit with NASA's Horizons as the only source of motion.

Forces follow the usual comet convention, at 1 au and falling with the square of the distance from the Sun:
A1 points away from the Sun, A2 along the orbit, and A3 out of the plane of the orbit. The unit is au per day squared.
"""

import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

import numpy as np
import requests

HORIZONS = "https://ssd.jpl.nasa.gov/api/horizons.api"
ELEMENTS = {  # our name: Horizons' name, and a small step for slopes
    "eccentricity": ("EC", 1e-7),
    "perihelion_au": ("QR", 1e-7),
    "perihelion_jd": ("TP", 1e-4),
    "node_deg": ("OM", 1e-5),
    "peri_deg": ("W", 1e-5),
    "inclination_deg": ("IN", 1e-5),
}
PUSHES = {"A1": 1e-11, "A2": 1e-14, "A3": 1e-12}
NAMES = [*ELEMENTS, *PUSHES]
GRAVITY = [0, 1, 2, 3, 4, 5]
DRIFT = [*GRAVITY, 7]  # gravity and heat drift along the orbit: what an ordinary asteroid does
SUN_AND_DRIFT = [*GRAVITY, 6, 7]
SIDEWAYS = [*GRAVITY, 7, 8]  # the same, plus a push out of the plane
EVERYTHING = list(range(9))


def ask(orbit, epoch, observatory, times, tries=5):
    """RA and Dec in degrees that Horizons gives for an orbit with pushes, seen from one observatory (500 is Earth's centre)."""
    query = {
        "format": "text",
        "COMMAND": "';'",
        "OBJECT": "'test'",
        "ECLIP": "'J2000'",
        "CENTER": f"'{observatory}@399'",
        "MAKE_EPHEM": "'YES'",
        "OBJ_DATA": "'NO'",
        "EPHEM_TYPE": "'OBSERVER'",
        "TLIST": " ".join(f"'{t:.7f}'" for t in times),
        "QUANTITIES": "'1'",
        "ANG_FORMAT": "'DEG'",
        "EXTRA_PREC": "'YES'",
        "CSV_FORMAT": "'YES'",
        "TIME_TYPE": "'UT'",
        "EPOCH": f"'{epoch:.6f}'",
    }
    query |= {key: f"'{value:.15g}'" for (key, _), value in zip(ELEMENTS.values(), orbit)}
    query |= {name: f"'{value:.10g}'" for name, value in zip(PUSHES, orbit[6:])}
    query |= {"R0": "'1.'", "ALN": "'1.'", "NM": "'2.'", "NN": "'5.093'", "NK": "'0.'"}  # 1 / distance squared
    for attempt in range(tries):
        try:
            text = requests.get(HORIZONS, params=query, timeout=40).text
            if "$$SOE" in text:
                lines = text.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
                return np.array([[float(x) for x in line.split(",")[3:5]] for line in lines])
        except requests.RequestException:
            pass
        time.sleep(1.5 * (attempt + 1))
    raise RuntimeError("Horizons did not answer. Try again in a few minutes.")


def positions(orbit, epoch, times, observatories):
    """The same for many sightings at once, in groups of up to 40."""
    groups = [
        where[k : k + 40]
        for code in np.unique(observatories)
        for where in [np.flatnonzero(observatories == code)]
        for k in range(0, len(where), 40)
    ]
    sky = np.empty((len(times), 2))
    with ThreadPoolExecutor(4) as pool:
        answers = pool.map(lambda g: ask(orbit, epoch, observatories[g[0]], times[g]), groups)
        for group, answer in zip(groups, answers):
            sky[group] = answer
    return sky


def gap(a, b):
    """East and north from b to a, in arcseconds."""
    east = ((a[:, 0] - b[:, 0] + 180) % 360 - 180) * np.cos(np.radians(b[:, 1]))
    return np.concatenate([east, a[:, 1] - b[:, 1]]) * 3600


@dataclass
class Table:
    """Everything a fit needs: how far each sighting is from an orbit, and how that changes with each number."""

    orbit: np.ndarray  # six elements and three pushes
    misses: np.ndarray  # east then north, arcsec
    slopes: np.ndarray  # the change in those for a step in each number
    speed: np.ndarray  # arcsec per second, east then north
    error: np.ndarray  # usual error of each sighting, arcsec
    night: np.ndarray  # a number for each observatory and night
    code: np.ndarray
    day: np.ndarray
    used: np.ndarray
    scatter: float  # multiplies the usual errors
    offset: float  # error shared by one observatory's night, arcsec
    clock: float  # clock error shared by one observatory's night, seconds


def prepare(sightings, orbit, rounds=2, say=lambda text: None):
    """Compare sightings with an orbit in Horizons, improve the orbit, and compare again.

    clock_error_s is how far ahead of the true time each observatory's clock runs, where that has been measured.
    It makes the asteroid look as if it lags behind, so each miss is moved forward by its speed times that error.
    """
    times, codes = sightings.jd_utc.to_numpy(), sightings.observatory.to_numpy(str)
    seen = sightings[["ra_deg", "dec_deg"]].to_numpy()
    numbers = np.array([orbit[name] for name in NAMES], float)
    centre = np.full(len(times), "500")
    steps = np.array([step for _, step in ELEMENTS.values()] + list(PUSHES.values()))
    columns = []
    for j, step in enumerate(steps):
        up, down = numbers.copy(), numbers.copy()
        up[j] += step
        down[j] -= step
        sky = [positions(n, orbit.epoch, times, centre) for n in (up, down)]
        columns.append(gap(*sky) / (2 * step))
        say(f"  how {NAMES[j]} moves it: done")
    half_minute = 30 / 86400
    later, now = (positions(numbers, orbit.epoch, times + dt, centre) for dt in (half_minute, -half_minute))
    night = np.unique([f"{c} {t:.0f}" for c, t in zip(codes, np.floor(times))], return_inverse=True)[1]
    table = Table(
        numbers, None, np.column_stack(columns), gap(later, now) / 60, sightings.error_arcsec.to_numpy(), night, codes,
        np.floor(times).astype(int), sightings.used.to_numpy(bool), orbit.scatter, orbit.offset_arcsec, orbit.clock_s,
    )  # fmt: skip
    lag = np.tile(sightings.clock_error_s.fillna(0), 2) * table.speed
    for turn in range(rounds + 1):
        table.misses = gap(seen, positions(table.orbit, orbit.epoch, times, codes)) + lag
        say(
            f"  round {turn}: typical miss {np.sqrt(np.mean(table.misses[np.tile(table.used, 2)] ** 2) * 2):.3f} arcsec"
        )
        if turn < rounds:
            change = solve(table, SIDEWAYS).change
            table.orbit = table.orbit + change
    return table


@dataclass
class Fit:
    change: np.ndarray  # to add to the table's orbit
    value: dict  # pushes that were free
    sigma: dict
    misfit: float
    numbers: list
    covariance: np.ndarray

    def strength(self, push="A3"):
        return self.value[push] / self.sigma[push]


def _blocks(table, keep):
    """Errors for each observatory and night, undone: its sightings share an offset and a clock error."""
    n = len(table.error)
    for i in np.unique(table.night[keep]):
        one = np.flatnonzero((table.night == i) & keep)
        both, k = np.r_[one, one + n], len(one)
        errors = np.diag(np.tile((table.scatter * table.error[one]) ** 2, 2))
        errors[:k, :k] += table.offset**2
        errors[k:, k:] += table.offset**2
        errors += table.clock**2 * np.outer(table.speed[both], table.speed[both])
        yield both, np.linalg.inv(np.linalg.cholesky(errors))


def _without(table, numbers):
    """The misses if the pushes that are not being fitted were zero."""
    misses = table.misses.copy()
    for j in (6, 7, 8):
        if j not in numbers:
            misses += table.slopes[:, j] * table.orbit[j]
    return misses


def solve(table, numbers, keep=None):
    """Best values for the chosen numbers, with every other push set to zero."""
    keep = table.used if keep is None else keep
    misses, blocks = _without(table, numbers), list(_blocks(table, keep))
    a = np.vstack([undo @ table.slopes[rows][:, numbers] for rows, undo in blocks])
    b = np.concatenate([undo @ misses[rows] for rows, undo in blocks])
    size = np.sqrt((a**2).sum(0))
    inverse = np.linalg.pinv(a / size, rcond=1e-13)
    best, spread = inverse @ b / size, (inverse @ inverse.T) / np.outer(size, size)
    change = np.zeros(9)
    change[numbers] = best
    free = [j for j in numbers if j > 5]
    return Fit(
        change,
        {NAMES[j]: table.orbit[j] + change[j] for j in free},
        {NAMES[j]: np.sqrt(spread[numbers.index(j), numbers.index(j)]) for j in free},
        float(((b - a @ best) ** 2).sum()),
        numbers,
        spread,
    )


def leave_out(table, labels):
    """Strength of the sideways push without each night, or without each observatory, weakest first."""
    sign = np.sign(solve(table, SIDEWAYS).strength())
    return sorted(
        (float(sign * solve(table, SIDEWAYS, table.used & (labels != one)).strength()), str(one))
        for one in np.unique(labels[table.used])
    )


def predict(table, numbers, hidden, extra=0.1):
    """Fit without some sightings, then see how far off they are: arcsec, and how surprising that is in sigma."""
    from scipy.stats import chi2, norm

    fit = solve(table, numbers, table.used & ~hidden)
    rows = np.flatnonzero(hidden)
    both = np.r_[rows, rows + len(table.error)]
    off = _without(table, numbers)[both] - table.slopes[both] @ fit.change
    slopes = table.slopes[both][:, numbers]
    errors = slopes @ fit.covariance @ slopes.T + np.diag(np.tile(table.error[rows] ** 2 + extra**2, 2))
    total = float(off @ np.linalg.solve(errors, off))
    miss = np.hypot(off[: len(rows)], off[len(rows) :])
    return miss, float(norm.isf(max(chi2.sf(total, len(both)), 1e-300) / 2))


def save(table, path):
    np.savez_compressed(path, **{k: np.asarray(v) for k, v in vars(table).items()})


def load(path):
    with np.load(path) as held:
        return Table(**{k: held[k].item() if held[k].ndim == 0 else held[k] for k in held.files})
