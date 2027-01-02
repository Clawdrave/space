"""Offline tests for asteroids that are pushed sideways."""

from pathlib import Path

import numpy as np
import pytest

from space import pushes

DATA = Path(__file__).resolve().parents[1] / "data/sideways"
EXPECTED = {"2021_ER": (-90e-12, 14), "2007_EG": (-6.4e-12, 10), "2019_XN3": (-20e-12, 8), "2003_BM4": (-2.9e-12, 4.5)}


@pytest.fixture(scope="module")
def tables():
    return {name: pushes.load(DATA / f"{name}.npz") for name in EXPECTED}


@pytest.mark.parametrize("name", EXPECTED)
def test_each_push_is_there(tables, name):
    size, strength = EXPECTED[name]
    fit = pushes.solve(tables[name], pushes.SIDEWAYS)
    assert fit.value["A3"] == pytest.approx(size, rel=0.05)
    assert abs(fit.strength()) > strength
    assert fit.misfit < pushes.solve(tables[name], pushes.DRIFT).misfit - 20


@pytest.mark.parametrize("name, least", [("2007_EG", 8), ("2019_XN3", 6)])
def test_no_single_night_or_observatory_makes_it(tables, name, least):
    table = tables[name]
    assert pushes.leave_out(table, table.day)[0][0] > least
    assert pushes.leave_out(table, table.code)[0][0] > least


def test_2021_er_is_where_the_push_says(tables):
    table = tables["2021_ER"]
    new = np.isin(table.code, ["J04", "V37"]) & table.used
    miss, surprise = pushes.predict(table, pushes.SIDEWAYS, new)
    assert miss.max() < 1 and surprise < 3
    miss, surprise = pushes.predict(table, pushes.DRIFT, new)
    assert miss.min() > 3 and surprise > 8


def test_a_made_up_asteroid_without_a_push_shows_none(tables):
    """Errors like the real ones, but no push: the answer should scatter around zero by about one sigma."""
    table, rng = tables["2019_XN3"], np.random.default_rng(1)
    n, found = len(table.error), []
    real = table.misses, table.orbit
    table.orbit = np.r_[table.orbit[:6], 0, 0, 0]
    for _ in range(40):
        each = rng.normal(0, table.scatter * np.tile(table.error, 2))
        nights = table.night.max() + 1
        east, north, clock = rng.normal(0, 1, (3, nights)) * np.array([[table.offset], [table.offset], [table.clock]])
        shared = np.r_[east[table.night], north[table.night]] + np.tile(clock[table.night], 2) * table.speed
        table.misses = each + shared
        found.append(pushes.solve(table, pushes.SIDEWAYS).strength())
    table.misses, table.orbit = real
    assert len(each) == 2 * n
    assert 0.7 < np.std(found) < 1.4
    assert np.abs(found).max() < 4
