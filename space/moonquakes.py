"""Eclipses seen from the Apollo landing sites, and how hard the ground shook during them."""

from __future__ import annotations

import io
import time
import zipfile

import numpy as np
import requests
from astropy import units as u
from astropy.coordinates import get_body
from astropy.time import Time
from astropy.utils import iers
from scipy.fft import irfft, next_fast_len, rfft
from scipy.signal import butter, sosfiltfilt

iers.conf.auto_download = False

SITES = {14: (-3.65, -17.48), 15: (26.13, 3.63), 16: (-8.97, 15.50), 17: (20.19, 30.77)}  # north, east
BANDS = ((2, 5), (5, 10), (10, 20))  # Hz
MOON, EARTH, SUN = 1737.4, 6378.0, 696000.0  # radii in km
POLE = np.array([0, -0.39777, 0.91748])  # the Moon's axis, close to the pole of Earth's orbit
GEOPHONES = "https://data.caltech.edu/api/records/d7mk4-f8t44/files/LSPE_sac_hourly.zip/content"
HOURS = 12
PITCHES = ((3, 5.5), (5.5, 8), (8, 10.5), (10.5, 13))  # Hz, equally wide so filtering smears them equally
RATE = 53  # samples a second at Apollo 14, 15 and 16


def positions(times):
    """Moon and Sun from the centre of the Earth, in km."""
    return [get_body(name, times).cartesian.xyz.to_value(u.km).T for name in ("moon", "sun")]


def overlap(separation, front, back):
    """Fraction of a disc of angular radius `back` hidden by one of radius `front`."""
    if separation >= front + back:
        return 0.0
    if separation <= abs(front - back):
        return min(1.0, (front / back) ** 2)
    x = (separation**2 + back**2 - front**2) / (2 * separation * back)
    y = (separation**2 + front**2 - back**2) / (2 * separation * front)
    s = separation
    kite = (-s + back + front) * (s + back - front) * (s - back + front) * (s + back + front)
    return (back**2 * np.arccos(x) + front**2 * np.arccos(y) - 0.5 * np.sqrt(max(kite, 0))) / (np.pi * back**2)


def sun_hidden(station, times):
    """Fraction of the Sun hidden by the Earth, seen from an Apollo site."""
    moon, sun = positions(times)
    toward = -moon / np.linalg.norm(moon, axis=1)[:, None]
    north = POLE - (toward @ POLE)[:, None] * toward
    north /= np.linalg.norm(north, axis=1)[:, None]
    lat, lon = np.radians(SITES[station])
    up = np.cos(lat) * np.cos(lon) * toward + np.cos(lat) * np.sin(lon) * np.cross(north, toward) + np.sin(lat) * north
    site = moon + MOON * up
    earth, sun = -site, sun - site
    far_earth, far_sun = np.linalg.norm(earth, axis=1), np.linalg.norm(sun, axis=1)
    apart = np.arccos(np.clip((earth * sun).sum(1) / far_earth / far_sun, -1, 1))
    return np.array([overlap(*row) for row in zip(apart, np.arcsin(EARTH / far_earth), np.arcsin(SUN / far_sun))])


def full_moon(near):
    """Time of the full moon closest to a date, to about five minutes."""
    times = Time(near) + np.arange(-2, 2, 1 / 288) * u.day
    moon, sun = positions(times)
    cosine = (moon * sun).sum(1) / np.linalg.norm(moon, axis=1) / np.linalg.norm(sun, axis=1)
    return times[cosine.argmin()]


def minutes(start):
    """The middle of every minute in the 12 hours from `start`."""
    return start + (np.arange(HOURS * 60) + 0.5) * u.min


def vibration(signal, rate, offset=0.0, bands=BANDS):
    """Strength of the shaking in every minute, one column per band. Negative samples count as missing.

    `offset` is how many seconds into the window the signal starts.
    """
    signal, out = np.asarray(signal, float), np.full((HOURS * 60, len(bands)), np.nan)
    lost = ~np.isfinite(signal) | (signal < 0)
    if lost.mean() > 0.6 or len(signal) < 300 * rate:
        return out
    index = np.arange(len(signal))
    signal = np.interp(index, index[~lost], signal[~lost])
    second = np.ones(int(rate)) / int(rate)
    minute = ((offset + index / rate) // 60).astype(int)
    good = (np.convolve(lost, second, "same") <= 0.35) & (minute >= 0) & (minute < len(out))
    count = np.bincount(minute[good], minlength=len(out))
    enough = count > 30 * rate
    for column, band in enumerate(bands):
        wave = sosfiltfilt(butter(4, band, "band", fs=rate, output="sos"), signal - np.median(signal))
        power = np.bincount(minute[good], wave[good] ** 2, len(out)) / np.maximum(count, 1)
        out[enough, column] = np.sqrt(power[enough])
    return out


def fetch(station, start, hours):
    """Raw recordings from the archive in pieces of up to six hours: (seconds from start, samples, rate)."""
    from obspy import UTCDateTime
    from obspy.clients.fdsn import Client
    from obspy.clients.fdsn.header import FDSNException, FDSNNoDataException

    client, begin = Client("IRIS", timeout=90), UTCDateTime(start.isot)
    for hour in range(0, hours, 6):
        window = begin + 3600 * hour, begin + 3600 * min(hour + 6, hours)
        for attempt in range(4):
            try:
                traces = client.get_waveforms("XA", f"S{station}", "*", "SHZ", *window)
                break
            except FDSNNoDataException:
                traces = []
                break
            except FDSNException:  # the archive is sometimes busy
                if attempt == 3:
                    raise
                time.sleep(5 * (attempt + 1))
        for trace in traces:
            yield trace.stats.starttime - begin, trace.data, trace.stats.sampling_rate


def record(station, start):
    """Twelve hours of shaking at Apollo 14, 15 or 16, minute by minute."""
    out = np.full((HOURS * 60, len(BANDS)), np.nan)
    for offset, samples, rate in fetch(station, start, HOURS):
        part = vibration(samples, rate, offset)
        out = np.where(np.isfinite(part), part, out)
    return out


def waveform(station, start, hours, band=(3, 16)):
    """The recording itself, 53 samples a second, filtered to a band in Hz. None if too much is missing."""
    signal = np.full(hours * 3600 * RATE, np.nan)
    for offset, samples, _ in fetch(station, start, hours):
        place = round(offset * RATE) + np.arange(len(samples))
        good = (place >= 0) & (place < len(signal)) & (samples >= 0)
        signal[place[good]] = samples[good]
    lost, index = np.isnan(signal), np.arange(len(signal))
    if lost.mean() > 0.4:
        return None
    signal = np.interp(index, index[~lost], signal[~lost])
    return sosfiltfilt(butter(4, band, "band", fs=RATE, output="sos"), signal - np.median(signal))


def repeats(signal, fingerprints, least=0.8, gap=20):
    """Places where a signal matches any fingerprint: (sample, match). A negative match is upside down.

    Chance makes as many upside-down matches as right-way ones, so they measure the false alarms.
    """
    length = len(fingerprints[0])
    size = next_fast_len(len(signal) + length, real=True)
    energy = np.r_[0, np.cumsum(signal**2)]
    strength = np.sqrt(np.maximum(energy[length:] - energy[:-length], 0))
    strength = np.maximum(strength, 0.3 * np.median(strength))  # ignore matches in near-silence
    spectrum, best = rfft(signal, size), np.zeros(len(strength))
    for fingerprint in fingerprints:
        shape = fingerprint - fingerprint.mean()
        match = irfft(spectrum * np.conj(rfft(shape / np.linalg.norm(shape), size)), size)[: len(best)] / strength
        best = np.where(np.abs(match) > np.abs(best), match, best)
    found, left = [], np.where(np.abs(best) > least)[0]
    while len(left):
        top = left[np.abs(best[left]).argmax()]
        found.append((int(top), float(best[top])))
        left = left[np.abs(left - top) > gap * RATE]
    return sorted(found)


def ratio(shaking, hidden):
    """Typical shaking in shadow divided by typical shaking outside it."""
    dark, light = shaking[(hidden > 0.1) & np.isfinite(shaking)], shaking[(hidden <= 0) & np.isfinite(shaking)]
    return np.median(dark) / np.median(light) if len(dark) > 20 and len(light) > 60 else np.nan


def bursts(shaking, hidden):
    """Shaking as the shadow arrives, late in the dark, and as sunlight returns. Total eclipses only."""
    full = np.where(hidden >= 0.99)[0]
    if not len(full):
        return (np.nan,) * 3
    first, last, minute = full[0], full[-1], np.arange(len(hidden))
    parts = (first - 45, first + 15), (last - 40, last), (last + 15, last + 75)
    usual = np.nanmedian(shaking[hidden <= 0])
    return tuple(np.nanmedian(shaking[(minute >= a) & (minute < b)]) / usual for a, b in parts)


def loudness(signal):
    """How loud a signal is over time in each of the PITCHES, one row per pitch, smoothed over 0.3 seconds."""
    window = np.ones(int(0.3 * RATE)) / int(0.3 * RATE)
    waves = [sosfiltfilt(butter(3, band, "band", fs=RATE, output="sos"), signal) for band in PITCHES]
    return np.sqrt([np.convolve(wave**2, window, "same") for wave in waves])


def starts(loud, seconds, level):
    """When each pitch first rises above `level` times its peak, or four times the noise. NaN if too faint."""
    before, near = (seconds > -20) & (seconds < -3), np.where((seconds > -2.5) & (seconds < 8))[0]
    noise, peak = loud[:, before].mean(1), loud[:, near].max(1)
    out = np.full(len(loud), np.nan)
    for row in range(len(loud)):
        above = loud[row, near] > max(4 * noise[row], level * peak[row])
        if peak[row] > 7 * noise[row] and not above[0]:
            out[row] = seconds[near[above.argmax()]]
    return out


def delay(times):
    """Seconds later per step up in pitch. NaN with fewer than three pitches."""
    good = np.isfinite(times)
    return np.polyfit(np.where(good)[0], times[good], 1)[0] if good.sum() > 2 else np.nan


def creak(loud, seconds, rng):
    """A made-up creak as loud as a real quake at every pitch, fading as fast, but starting everywhere at once."""
    signal, after = np.zeros(len(seconds)), (seconds > 0) & (seconds < 8)
    fading, before = (seconds > 3) & (seconds < 18), (seconds > -20) & (seconds < -3)
    frequency = np.fft.rfftfreq(len(seconds), 1 / RATE)
    for band, row in zip(PITCHES, loud):
        fade = -1 / min(np.polyfit(seconds[fading], np.log(row[fading]), 1)[0], -0.025)
        burst = np.where(seconds > 0, np.exp(-np.maximum(seconds, 0) / fade), 0) * rng.normal(size=len(seconds))
        shape = np.exp(-0.5 * ((frequency - np.mean(band)) / 1.1) ** 2)
        burst = np.where(seconds > 0, np.fft.irfft(np.fft.rfft(burst) * shape, len(seconds)), 0)
        sos = butter(3, band, "band", fs=RATE, output="sos")
        signal += burst * row[after].mean() / np.sqrt((sosfiltfilt(sos, burst)[after] ** 2).mean())
        hum = sosfiltfilt(sos, rng.normal(size=len(seconds)))
        signal += hum * row[before].mean() / hum.std()
    return signal


class RemoteFile(io.RawIOBase):
    """Reads parts of a large file on the web without downloading all of it."""

    def __init__(self, url):
        self.session, self.place = requests.Session(), 0
        reply = self.session.get(url, headers={"Range": "bytes=0-0"}, timeout=60)
        reply.raise_for_status()
        self.url, self.size = reply.url, int(reply.headers["Content-Range"].split("/")[1])

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.place

    def seek(self, offset, whence=0):
        self.place = (0, self.place, self.size)[whence] + offset
        return self.place

    def readinto(self, buffer):
        end = min(self.place + len(buffer), self.size)
        if end <= self.place:
            return 0
        reply = self.session.get(self.url, headers={"Range": f"bytes={self.place}-{end - 1}"}, timeout=90)
        if reply.status_code != 206:
            raise OSError(f"the archive answered {reply.status_code}")
        buffer[: len(reply.content)] = reply.content
        self.place += len(reply.content)
        return len(reply.content)


def geophone_archive():
    """The Apollo 17 recordings: a 16 GB zip file, opened over the web."""
    return zipfile.ZipFile(io.BufferedReader(RemoteFile(GEOPHONES), 1 << 20))


def geophone_hour(archive, number, day, hour):
    """One hour from one Apollo 17 geophone: samples and samples per second. `day` looks like 19770404."""
    from obspy import read

    name = f"LSPE_sac_hourly_metacorr/{day}/{day}_17Geo{number}_{hour:02d}_ID"
    stream = read(io.BytesIO(archive.read(name)))
    stream.merge(fill_value=0)
    return stream[0].data.astype(float), stream[0].stats.sampling_rate


def crossing(signals, rate, longest=4.0, window=20):
    """Average match between two geophones at every delay in seconds. A positive delay means the first hears it later."""
    size, reach = int(window * rate), int(longest * rate)
    length = min(map(len, signals))
    filt = butter(4, (3, 15), "band", fs=rate, output="sos")
    first, second = (np.sign(sosfiltfilt(filt, s[:length] - np.median(s[:length]))) for s in signals)
    total, count = np.zeros(2 * reach + 1), 0
    for start in range(0, length - size, size):
        a, b = (np.fft.rfft(s[start : start + size], 2 * size) for s in (first, second))
        match = np.fft.irfft(a * np.conj(b), 2 * size) / size
        total += np.r_[match[-reach:], match[: reach + 1]]
        count += 1
    return np.arange(-reach, reach + 1) / rate, total / max(count, 1)
