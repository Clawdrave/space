"""Search one light curve for repeating dips, single dips and pulsation."""

from __future__ import annotations

import numpy as np
from astropy.timeseries import BoxLeastSquares, LombScargle

from .lightcurve import flatten, noise, segments

SECTOR_DAYS = 27.0


def period_grid(shortest: float = 0.45, longest: float = 13.0, oversample: float = 22.0) -> np.ndarray:
    return 1 / np.arange(1 / longest, 1 / shortest, 1 / (SECTOR_DAYS * oversample))


def repeating_dips(time, flat, periods=None, durations=(0.08, 0.16, 0.3)) -> dict:
    """Box least-squares search. Upward outliers (flares) are clipped, dips are not."""
    keep = flat < 1 + 4 * noise(flat)
    time, flat = time[keep], flat[keep]
    if np.median(np.diff(time)) < 0.01:  # 10-minute bins -> 30-minute bins for speed
        n = len(time) // 3 * 3
        time, flat = time[:n].reshape(-1, 3).mean(1), flat[:n].reshape(-1, 3).mean(1)
    sigma = noise(flat)
    result = BoxLeastSquares(time, flat, dy=sigma).power(
        period_grid() if periods is None else periods, list(durations), oversample=3
    )
    snr = result.depth_snr
    best = int(np.argmax(snr))
    period, epoch, duration = float(result.period[best]), float(result.transit_time[best]), float(result.duration[best])
    inside = np.abs((time - epoch + period / 2) % period - period / 2) < duration / 2
    cycle = np.round((time - epoch) / period)[inside].astype(int)
    each = np.array(
        [(1 - flat[inside][cycle == c].mean()) / (sigma / np.sqrt((cycle == c).sum())) for c in np.unique(cycle)]
    )
    return {
        "period": period,
        "epoch": epoch,
        "duration": duration,
        "depth_ppm": float(result.depth[best] * 1e6),
        "snr": float(snr[best]),
        "sde": float((snr[best] - np.median(snr)) / noise(snr)),
        "n_dips": len(each),
        "n_clear": int((each > 2.5).sum()),
        "largest_share": float(each.max() / each.sum()) if each.sum() > 0 else 9.0,
    }


def is_repeating(row) -> bool:
    """Cut used for the catalogue: strong, repeated, and not carried by one event."""
    return bool(
        row["snr"] > 10
        and row["sde"] > 9
        and row["n_dips"] >= 3
        and row["largest_share"] < 0.6
        and row["n_clear"] >= 0.7 * row["n_dips"]
    )


def single_dip(time, flat) -> dict:
    """Strongest isolated dip: at least an hour long and four sigma deep throughout."""
    empty = {"dip_snr": 0.0, "dip_time": 0.0, "dip_ppm": 0.0, "dip_count": 0}
    low = np.where(flat < 1 - 4 * noise(flat))[0]
    if len(low) == 0:
        return empty
    runs = np.split(low, np.where(np.diff(low) > 2)[0] + 1)
    runs = [r for r in runs if len(r) >= 6 and time[r[-1]] - time[r[0]] < 1.2]
    if not runs:
        return empty
    snr, when, depth = max(
        ((1 - flat[r]).mean() / noise(flat) * np.sqrt(len(r)), time[r].mean(), (1 - flat[r]).mean() * 1e6) for r in runs
    )
    return {"dip_snr": float(snr), "dip_time": float(when), "dip_ppm": float(depth), "dip_count": len(runs)}


def pulsation(time, flux, fastest: float = 60.0) -> dict:
    """Strongest rhythm faster than five cycles per day."""
    frequency = np.arange(5.0, fastest, 0.012)
    keep = np.abs(flux - 1) < 8 * noise(flux) + 1e-9
    power = LombScargle(time[keep], flux[keep]).power(frequency, method="fast")
    best = int(np.argmax(power))
    return {
        "cycles_per_day": float(frequency[best]),
        "pulse_power": float(power[best]),
        "pulse_snr": float(power[best] / np.median(power)),
    }


def trim_edges(time, flux, start: float = 0.25, end: float = 0.1):
    """Drop the start and end of each stretch, where scattered light is worst."""
    keep = np.ones(len(time), bool)
    for seg in segments(time):
        t = time[seg]
        keep[seg] = (t >= t[0] + start) & (t <= t[-1] - end)
    return time[keep], flux[keep]


def analyse(time, flux) -> dict | None:
    """Run every search on one 10-minute-binned light curve."""
    if len(time) < 1200:
        return None
    time, flux = trim_edges(time, flux)
    flat = flatten(time, flux, window_days=1.5)
    return {
        "noise_ppm": noise(flat) * 1e6,
        **repeating_dips(time, flat),
        **single_dip(time, flat),
        **pulsation(time, flux),
    }
