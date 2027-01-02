"""Offline tests for worlds beyond Neptune."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from space import distant

DATA = Path(__file__).resolve().parents[1] / "data/distant"
TABLE = pd.read_csv(DATA / "hogmanay.csv")


def fit(table):
    return distant.fit(table.mjd_utc, table.ra_deg, table.dec_deg, (table.ra_error_arcsec + table.dec_error_arcsec) / 2)


@pytest.fixture(scope="module")
def orbit():
    return fit(TABLE)


def test_one_orbit_fits_all_four_nights(orbit):
    size, shape, tilt = orbit.elements()
    assert size == pytest.approx(43.68, abs=0.05)
    assert shape == pytest.approx(0.143, abs=0.001)
    assert tilt == pytest.approx(4.66, abs=0.01)
    assert np.abs(orbit.residuals).max() < 0.15


def test_the_2022_night_is_where_the_other_nights_say():
    early = fit(TABLE[TABLE.mjd_utc < 59500])
    row = TABLE.iloc[12]
    (across, along), (narrow, long) = distant.miss(early, row.mjd_utc, row.ra_deg, row.dec_deg)
    assert abs(across) < 3 * np.hypot(narrow, 0.06)
    assert abs(along) < 2 * long


def test_a_made_up_orbit_is_recovered(orbit):
    times = np.array([58727.1, 58727.3, 59100.2, 59467.1, 59819.2, 60200.1])
    truth = [orbit.predict(t) for t in times]
    again = distant.fit(times, [p[0] for p in truth], [p[1] for p in truth], np.full(6, 0.05))
    assert again.elements() == pytest.approx(orbit.elements(), abs=1e-3)


def test_every_picture_behind_the_positions_is_listed():
    pictures = pd.read_csv(DATA / "hogmanay_pictures.csv")
    assert pictures.groupby("position").size().tolist() == TABLE.pictures.tolist()
    assert pictures.noirlab_md5.is_unique


def test_stacking_finds_a_faint_mover_and_ignores_a_star():
    random = np.random.default_rng(4)
    rows, columns = np.mgrid[:121, :121]
    hours, speed = np.linspace(-1.5, 1.5, 40), (6.0, -9.0)
    dot = lambda x, y, peak: peak * np.exp(-((columns - x) ** 2 + (rows - y) ** 2) / 2 / 1.8**2)
    cuts = [
        random.normal(0, 10, rows.shape) + dot(95, 90, 3000) + dot(60 + speed[0] * h, 60 + speed[1] * h, 8)
        for h in hours
    ]
    forwards, backwards = (distant.stack(cuts, hours, way * np.array(speed)) for way in (1, -1))
    y, x = np.unravel_index(forwards.argmax(), forwards.shape)
    assert np.hypot(x - 60, y - 60) < 2
    assert forwards.max() > 8
    assert backwards[50:71, 50:71].max() < 5


WORLDS = pd.concat([pd.read_csv(DATA / "five_worlds.csv"), pd.read_csv(DATA / "four_worlds.csv")])


@pytest.mark.parametrize(
    "world, size, shape, tilt, nights, hidden_year",
    [
        (2, 43.61, 0.049, 7.455, 4, "2022"),
        (3, 43.91, 0.051, 1.711, 4, "2022"),
        (4, 42.99, 0.075, 3.652, 4, "2022"),
        (5, 43.73, 0.066, 4.380, 4, "2022"),
        (6, 43.55, 0.150, 3.359, 4, "2022"),
        (7, 42.62, 0.064, 2.538, 4, "2022"),
        (8, 44.42, 0.061, 1.187, 7, "2019"),
        (9, 45.18, 0.051, 3.051, 6, "2019"),
        (10, 43.80, 0.036, 3.380, 6, "2019"),
    ],
)
def test_each_world_follows_one_orbit_that_predicts_a_hidden_year(world, size, shape, tilt, nights, hidden_year):
    table = WORLDS[WORLDS.world == world]
    assert table.mjd_utc.astype(int).nunique() == nights
    orbit = distant.fit(table.mjd_utc, table.ra_deg, table.dec_deg, table.error_arcsec)
    assert orbit.elements() == pytest.approx([size, shape, tilt], abs=0.02)
    assert orbit.chi2 < 1.5 * (2 * len(table) - 6)
    hide = table.time_utc.str.startswith(hidden_year)
    known, hidden = table[~hide], table[hide]
    rest = distant.fit(known.mjd_utc, known.ra_deg, known.dec_deg, known.error_arcsec)
    gaps = [distant.miss(rest, r.mjd_utc, r.ra_deg, r.dec_deg) for r in hidden.itertuples()]
    (across, along), (narrow, long) = np.mean([gap for gap, _ in gaps], axis=0), gaps[0][1]
    assert abs(across) < 2 * np.hypot(narrow, 0.06)
    assert abs(along) < 2 * long


def test_every_night_used_for_the_last_four_has_its_pictures_listed():
    four = WORLDS[WORLDS.world > 6]
    pictures = pd.read_csv(DATA / "four_worlds_pictures.csv")
    assert set(four.time_utc.str[:10]) <= set(pictures.night)
    assert pictures.noirlab_md5.is_unique


def test_early_sightings_come_before_the_official_discoveries():
    table = pd.read_csv(DATA / "earlier_sightings.csv")
    assert table.name.nunique() == 5
    assert (table.date_utc < "2025").all()
    assert (table.times_noise > 30).all()
