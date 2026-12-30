"""Offline tests for spacecraft visibility."""

from datetime import datetime, timedelta
from pathlib import Path

import pandas as pd
import pytest

from space import passes

DATA = Path(__file__).resolve().parents[1] / "data/coldwar"
TABLE = pd.read_csv(DATA / "tests.csv", parse_dates=["time_utc"]).merge(pd.read_csv(DATA / "orbits.csv"))
LAUNCH = datetime(1966, 7, 18, 22, 20, 26)


def test_sun_is_overhead_at_equinox_noon_and_below_at_midnight():
    assert passes.sun_elevation(datetime(1966, 3, 21, 12, 7), 0, 0) == pytest.approx(90, abs=1)
    assert passes.sun_elevation(datetime(1966, 3, 21, 0, 7), 0, 0) == pytest.approx(-90, abs=1)


def test_elevation_is_vertical_directly_below_the_spacecraft():
    row = TABLE.iloc[0]
    sat = passes.load_orbit(row.line1, row.line2)
    under = passes.look(sat, row.time_utc.to_pydatetime(), 0, 0)
    assert passes.look(sat, row.time_utc.to_pydatetime(), under["lat"], under["lon"])["elevation"] > 88


def test_every_blast_was_hidden_even_if_its_time_is_two_minutes_off():
    assert len(TABLE) == 11
    for row in TABLE.itertuples():
        sat = passes.load_orbit(row.line1, row.line2)
        for minutes in (-2, 0, 2):
            when = row.time_utc.to_pydatetime() + timedelta(minutes=minutes)
            assert passes.look(sat, when, row.lat, row.lon)["elevation"] < -15, row.test


def test_look_away_order_matches_the_gemini_10_pass():
    row = TABLE[TABLE.test == "Tamouré"].iloc[0]
    sat = passes.load_orbit(row.line1, row.line2)
    begin, end = LAUNCH + timedelta(hours=17, minutes=45), LAUNCH + timedelta(hours=17, minutes=55)
    (found,) = passes.passes(sat, begin - timedelta(minutes=10), end + timedelta(minutes=20), row.lat, row.lon)
    assert begin < found["rise"] < end < found["best"] < found["set"]
