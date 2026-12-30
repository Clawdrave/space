"""Offline tests for spacecraft visibility."""

import sys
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


def test_skylab_photo_fits_2_september_1973():
    sys.path.insert(0, str(DATA.parents[1] / "scripts"))
    from date_photo import rank_passes

    # Two passes fit closely. The islands alone barely separate them.
    ranked = rank_passes()
    best, second, third = ranked[:3]
    assert abs(best[1] - datetime(1973, 9, 2, 22, 27, 30)) < timedelta(seconds=15)
    assert second[1].date() == datetime(1973, 8, 20).date()
    assert best[0] < second[0] < 2.5 < third[0]

    # After the 28 August earthquake seen earlier on the roll, only one is left.
    later = [p for p in ranked if p[1] > datetime(1973, 8, 28, 9, 50)]
    assert later[0] == best and later[1][0] > 10


def test_package_reports_its_version():
    import space

    assert space.__version__
