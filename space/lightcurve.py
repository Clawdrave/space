"""Small, tested building blocks for cleaning and folding light curves."""

from __future__ import annotations

import numpy as np
from scipy.ndimage import median_filter

GAP_DAYS = 0.3


def noise(values: np.ndarray) -> float:
    """Robust scatter (1.4826 x median absolute deviation)."""
    return float(1.4826 * np.nanmedian(np.abs(values - np.nanmedian(values))))


def hours_from_dip(time: np.ndarray, period: float, epoch: float) -> np.ndarray:
    """Signed hours to the nearest predicted dip."""
    return ((time - epoch + period / 2) % period - period / 2) * 24


def bin_time(time: np.ndarray, flux: np.ndarray, minutes: float = 10.0) -> tuple[np.ndarray, np.ndarray]:
    """Average into fixed bins. Data already coarser than the bin is returned as is."""
    width = max(minutes / 1440, float(np.median(np.diff(time))))
    index = ((time - time[0]) / width).astype(int)
    count = np.bincount(index)
    full = count > 0
    return np.bincount(index, time)[full] / count[full], np.bincount(index, flux)[full] / count[full]


def segments(time: np.ndarray) -> list[np.ndarray]:
    """Index arrays of the stretches between data gaps."""
    return np.split(np.arange(len(time)), np.where(np.diff(time) > GAP_DAYS)[0] + 1)


def flatten(time: np.ndarray, flux: np.ndarray, window_days: float = 1.0, mask: np.ndarray | None = None) -> np.ndarray:
    """Divide out slow variation with a running median.

    `mask` marks points inside a known dip. They are left out of the trend, so
    the filter cannot eat into the signal being measured.
    """
    mask = np.zeros(len(time), bool) if mask is None else mask
    width = int(window_days / np.median(np.diff(time))) | 1
    flat = np.empty_like(flux)
    for seg in segments(time):
        keep = seg[~mask[seg]]
        keep = keep if len(keep) > 10 else seg
        trend = median_filter(flux[keep], min(width, len(keep) | 1), mode="nearest")
        flat[seg] = flux[seg] / np.interp(time[seg], time[keep], trend)
    return flat


def box_depth(time, flux, error, period, epoch, half_width_hours, exclude=None) -> tuple[float, float, int]:
    """Weighted mean depth in ppm, its error, and how many separate dips were covered."""
    inside = np.abs(hours_from_dip(time, period, epoch)) < half_width_hours
    if exclude is not None:
        inside &= ~exclude
    if inside.sum() < 2:
        return float("nan"), float("nan"), 0
    weight = 1 / error[inside] ** 2
    depth = ((1 - flux[inside]) * weight).sum() / weight.sum()
    events = len(np.unique(np.round((time[inside] - epoch) / period)))
    return float(depth * 1e6), float(1e6 / np.sqrt(weight.sum())), events


def stitch(curves, period=None, epoch=None, mask_hours=1.0, window_days=1.0, minutes=10.0):
    """Join several sectors into flat (time, flux, error) arrays."""
    times, fluxes, errors = [], [], []
    for curve in curves:
        if len(curve.time) < 200:
            continue
        time, flux = bin_time(curve.time, curve.flux, minutes)
        mask = None if period is None else np.abs(hours_from_dip(time, period, epoch)) < mask_hours
        flat = flatten(time, flux, window_days, mask)
        times.append(time)
        fluxes.append(flat)
        errors.append(np.full(len(time), max(noise(flat), 1e-7)))
    return np.concatenate(times), np.concatenate(fluxes), np.concatenate(errors)
