import numpy as np
import pytest
from astropy import units as u
from astropy.time import Time

from space import moonquakes as mq


def test_overlap_of_two_discs():
    assert mq.overlap(3, 1, 1) == 0
    assert mq.overlap(0.1, 4, 1) == 1
    assert mq.overlap(1, 1, 1) == pytest.approx(0.391, abs=0.001)


def test_known_eclipses():
    around = np.arange(-3, 3, 0.1) * u.hour
    assert mq.sun_hidden(16, Time("1975-05-25T05:48") + around).max() == 1  # total
    assert 0.85 < mq.sun_hidden(17, Time("1977-04-04T04:18") + around).max() < 0.97  # partial
    assert mq.sun_hidden(15, Time("1975-06-23T16:54") + around).max() == 0  # an ordinary full moon


def test_full_moon():
    assert abs((mq.full_moon("1975-05-25") - Time("1975-05-25T05:51")).to_value("min")) < 15


def test_shaking_in_shadow_is_found_and_gaps_are_ignored():
    rate, rng = 53.0, np.random.default_rng(1)
    time = np.arange(int(12 * 3600 * rate)) / rate
    hidden = np.interp((np.arange(720) + 0.5) / 60, [4, 5, 7, 8], [0, 1, 1, 0])
    strength = np.where((time > 4.2 * 3600) & (time < 5 * 3600), 6.0, 2.0)
    signal = 500 + strength * rng.normal(size=len(time))
    signal[int(3600 * rate) : int(4000 * rate)] = -1
    shaking = mq.vibration(signal, rate)[:, 2]
    assert np.isnan(shaking[61:65]).all()
    arriving, dark, returning = mq.bursts(shaking, hidden)
    assert arriving == pytest.approx(3, abs=0.3)
    assert dark == pytest.approx(1, abs=0.1)
    assert returning == pytest.approx(1, abs=0.1)
    assert np.isnan(mq.ratio(shaking, np.zeros(720)))


def test_crossing_finds_the_delay():
    rate, rng = 100.0, np.random.default_rng(2)
    wave = rng.normal(size=60_000)
    late = np.roll(wave, 140) + rng.normal(size=60_000)
    delay, match = mq.crossing([late, wave], rate)
    assert delay[np.abs(match).argmax()] == pytest.approx(1.4, abs=0.02)


def test_repeats_finds_the_same_quake_and_marks_upside_down_ones():
    rng = np.random.default_rng(3)
    quake, signal = rng.normal(size=530), 0.2 * rng.normal(size=200_000)
    for at, sign in ((20_000, 1), (90_000, 3), (150_000, -1)):
        signal[at : at + 530] += sign * quake
    found = mq.repeats(signal, [rng.normal(size=530), quake])
    assert [at for at, _ in found] == [20_000, 90_000, 150_000]
    assert [match > 0 for _, match in found] == [True, True, False]
    assert mq.repeats(rng.normal(size=100_000), [quake]) == []


def test_delay_separates_ground_waves_from_a_creak():
    rng, seconds = np.random.default_rng(4), np.arange(50 * mq.RATE) / mq.RATE - 25

    def quake(step):
        signal = 0.02 * rng.normal(size=len(seconds))
        for row, (low, high) in enumerate(mq.PITCHES):
            late = seconds - step * row
            tone = rng.normal(size=(6, 2)) @ np.ones(2)
            for hertz, size in zip(np.linspace(low + 0.4, high - 0.4, 6), tone):
                signal += np.where(late > 0, size * np.exp(-np.maximum(late, 0) / 5), 0) * np.sin(6.283 * hertz * late)
        return mq.loudness(signal)

    crossed, creaked = (np.median([mq.delay(mq.starts(quake(s), seconds, 0.25)) for _ in range(9)]) for s in (0.4, 0))
    assert crossed == pytest.approx(0.4, abs=0.12)
    assert creaked == pytest.approx(0, abs=0.12)
    assert np.isnan(mq.delay(np.array([0, np.nan, np.nan, 1])))
