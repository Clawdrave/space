from datetime import date

import numpy as np
import pytest

from space import moon

DAYS = [date(y, 1, 1) for y in range(2010, 2020)]


def test_switch_finds_the_year_a_mark_appears():
    s = moon.switch(DAYS, [0.01, -0.01, 0.0, 0.02, 0.0, -0.4, -0.35, -0.38, -0.36, -0.41])
    assert (s["before"], s["after"]) == (date(2014, 1, 1), date(2015, 1, 1))
    assert s["size"] == pytest.approx(-0.38, abs=0.02)
    assert s["gap"] > 0.3


def test_switch_does_not_like_a_mark_that_comes_and_goes():
    assert moon.switch(DAYS, [0, -0.4] * 5)["gap"] < 0


def test_switch_needs_photos_on_both_sides():
    assert moon.switch(DAYS[:3], [0, 0, -1]) is None


def test_darkness_sees_a_dark_spot():
    pytest.importorskip("cv2")
    y, x = np.mgrid[-40:41, -40:41] * moon.STEP
    ground = np.full((81, 81), 100, np.uint8)
    ground[np.hypot(x, y) < 6] = 70
    assert moon.darkness(ground) == pytest.approx(np.log(0.7), abs=0.03)
    assert moon.darkness(ground, dx=30) == pytest.approx(0, abs=0.01)
