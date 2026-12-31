"""Offline tests on synthetic light curves with known answers."""

import io

import numpy as np
import pytest
import requests
from astropy.io import fits

from space import archive, asteroids, catalogs, search
from space import lightcurve as lc

PERIOD, EPOCH, DEPTH = 3.217, 1.1, 4000e-6


def star(seed=0, depth=DEPTH, wave=0.004, days=26.0):
    rng = np.random.default_rng(seed)
    time = np.arange(0, days, 10 / 1440)
    time = time[(time < 12.5) | (time > 14.0)]
    flux = 1 + wave * np.sin(2 * np.pi * time / 6.0) + rng.normal(0, 6e-4, len(time))
    return time, flux * np.where(np.abs(lc.hours_from_dip(time, PERIOD, EPOCH)) < 1.2, 1 - depth, 1)


def test_blind_search_recovers_injected_period():
    found = search.analyse(*star())
    assert found["period"] == pytest.approx(PERIOD, rel=0.003)
    assert search.is_repeating(found)


def test_quiet_star_gives_no_candidate():
    assert not any(search.is_repeating(search.analyse(*star(seed, depth=0))) for seed in range(5))


def test_depth_is_unbiased_when_dips_are_masked():
    time, flux = star()
    mask = np.abs(lc.hours_from_dip(time, PERIOD, EPOCH)) < 1.5
    flat = lc.flatten(time, flux, mask=mask)
    depth, sigma, events = lc.box_depth(time, flat, np.full(len(time), lc.noise(flat)), PERIOD, EPOCH, 1.0)
    assert depth == pytest.approx(DEPTH * 1e6, abs=5 * sigma)
    assert events == 8


def test_wrong_period_shows_no_dip():
    time, flux = star()
    flat = lc.flatten(time, flux)
    depth, _, _ = lc.box_depth(time, flat, np.full(len(time), lc.noise(flat)), 4.461, 2.9, 1.0)
    assert abs(depth) < 0.25 * DEPTH * 1e6


def test_single_dip_is_found_once():
    time, flux = star(depth=0, wave=0)
    flux = flux * np.where(np.abs(time - 7) < 0.1, 1 - 0.01, 1)
    found = search.single_dip(time, lc.flatten(time, flux, 1.5))
    assert found["dip_count"] == 1
    assert found["dip_time"] == pytest.approx(7, abs=0.05)


def test_pulsation_frequency():
    time, _ = star()
    found = search.pulsation(time, 1 + 0.003 * np.sin(2 * np.pi * 17.3 * time))
    assert found["cycles_per_day"] == pytest.approx(17.3, abs=0.03)


def test_binning_keeps_the_mean():
    time = np.arange(0, 2, 2 / 1440)
    binned_time, binned = lc.bin_time(time, np.full(len(time), 1.5))
    assert np.allclose(binned, 1.5)
    assert np.median(np.diff(binned_time)) == pytest.approx(10 / 1440, rel=0.01)


@pytest.mark.parametrize(
    "value, text", [(5.6623493, "05-39-44.5"), (-0.51, "M00-30-36.0"), (59.99999 / 60, "01-00-00.0")]
)
def test_sexagesimal(value, text):
    assert asteroids._sexagesimal(value) == text


def test_fetch_retries_a_broken_transfer(monkeypatch):
    calls = []

    class Reply:
        content = b"ok"

        def raise_for_status(self):
            pass

    def flaky(url, timeout):
        calls.append(url)
        if len(calls) < 3:
            raise requests.ConnectionError("cut off")
        return Reply()

    monkeypatch.setattr(archive._session, "get", flaky)
    monkeypatch.setattr(archive, "sleep", lambda seconds: None)
    assert archive.fetch("key") == b"ok"
    assert len(calls) == 3


@pytest.mark.parametrize("level, points", [(100.0, 499), (-5.0, 0)])
def test_parse_cleans_and_rejects_negative_stars(level, points):
    n = 500
    quality = np.zeros(n, int)
    quality[3] = 128
    columns = [
        fits.Column("TIME", "D", array=np.arange(n) / 720),
        fits.Column("PDCSAP_FLUX", "E", array=np.full(n, level)),
        fits.Column("QUALITY", "J", array=quality),
    ]
    buffer = io.BytesIO()
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns(columns)]).writeto(buffer)
    curve = archive.parse(buffer.getvalue())
    assert len(curve.time) == points
    assert np.allclose(curve.flux, 1)


@pytest.mark.parametrize(
    "page, answer",
    [
        ("<p>TIC 1 is not in the catalog.</p>", "no"),
        ("<th>Changes made to this signal</th><td>1</td><td>False</td>", "no"),
        ("<th>Changes made to this signal</th><td>1</td><td>True</td><td>1604.25</td>", "yes"),
        ("<b>staged for inclusion</b>", "staged"),
    ],
)
def test_a_catalogue_page_is_not_a_catalogue_entry(monkeypatch, page, answer):
    reply = type("Reply", (), {"text": page})
    monkeypatch.setattr(catalogs.requests, "get", lambda *a, **k: reply)
    assert catalogs.eclipsing_binary(1) == answer
