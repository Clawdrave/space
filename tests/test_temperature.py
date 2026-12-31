import numpy as np

from space.temperature import surface


def test_noon_and_midnight_on_the_equator():
    assert 375 < surface(0, 0, np.zeros(2))[0] < 400
    assert 90 < surface(0, np.pi, np.zeros(2))[0] < 110


def test_an_eclipse_cools_the_ground_and_it_recovers():
    hidden = np.interp(np.arange(600) / 60, [2, 3, 5, 6], [0, 1, 1, 0])
    warm = surface(26, 0, hidden)
    assert warm[300] < 190
    assert abs(warm[-1] - warm[0]) < 5
