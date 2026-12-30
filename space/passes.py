"""Where was a spacecraft, and could it see a spot on the ground? Good to about 0.1 degrees."""

from datetime import datetime, timedelta

import numpy as np
from sgp4.api import WGS72, Satrec, jday

EARTH_KM = 6378.137


def epoch(line1):
    return datetime(1900 + int(line1[18:20]), 1, 1) + timedelta(days=float(line1[20:32]) - 1)


def load_orbit(line1, line2):
    """Read historical elements, which often lack the drag terms and checksums strict parsers expect."""
    angle = {
        k: np.radians(float(line2[a:b])) for k, a, b in (("i", 8, 16), ("o", 17, 25), ("w", 34, 42), ("m", 43, 51))
    }
    sat = Satrec()
    sat.sgp4init(
        WGS72, "i", 1, (epoch(line1) - datetime(1949, 12, 31)).total_seconds() / 86400, 0.0, 0.0, 0.0,
        float("0." + line2[26:33].strip()), angle["w"], angle["i"], angle["m"],
        float(line2[52:63]) * 2 * np.pi / 1440, angle["o"],
    )  # fmt: skip
    return sat


def _days(when):
    return (when - datetime(2000, 1, 1, 12)).total_seconds() / 86400


def _to_ground_frame(vector, when):
    spin = np.radians((280.46061837 + 360.98564736629 * _days(when)) % 360)
    c, s = np.cos(spin), np.sin(spin)
    return np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]]) @ np.asarray(vector)


def site(lat, lon):
    lat, lon, e2 = np.radians(lat), np.radians(lon), 0.00669438
    up = np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
    return EARTH_KM / np.sqrt(1 - e2 * np.sin(lat) ** 2) * up * [1, 1, 1 - e2], up


def position(sat, when):
    """Kilometres from the Earth's centre, in a frame that turns with the ground."""
    error, place, _ = sat.sgp4(*jday(when.year, when.month, when.day, when.hour, when.minute, when.second))
    if error:
        raise ValueError(f"orbit model failed with code {error}")
    return _to_ground_frame(place, when)


def look(sat, when, lat, lon):
    """Elevation of the spacecraft seen from the site (degrees; below 0 is hidden), and its position."""
    craft, (place, up) = position(sat, when), site(lat, lon)
    line = craft - place
    distance, radius = np.linalg.norm(line), np.linalg.norm(craft)
    return {
        "elevation": np.degrees(np.arcsin(line @ up / distance)),
        "distance_km": distance,
        "altitude_km": radius - EARTH_KM,
        "lat": np.degrees(np.arcsin(craft[2] / radius)),
        "lon": np.degrees(np.arctan2(craft[1], craft[0])),
    }


def sun_elevation(when, lat, lon):
    n = _days(when)
    g, tilt = np.radians(357.528 + 0.9856003 * n), np.radians(23.439)
    ecl = np.radians(280.46 + 0.9856474 * n + 1.915 * np.sin(g) + 0.02 * np.sin(2 * g))
    sun = _to_ground_frame([np.cos(ecl), np.cos(tilt) * np.sin(ecl), np.sin(tilt) * np.sin(ecl)], when)
    return np.degrees(np.arcsin(sun @ site(lat, lon)[1]))


def passes(sat, start, end, lat, lon, step=5):
    """Every stretch when the spacecraft was above the site's horizon."""
    found, current, when = [], None, start
    while when <= end:
        view = look(sat, when, lat, lon)
        if view["elevation"] > 0:
            if current is None:
                current = {"rise": when, "best": when, "elevation": -1.0}
            if view["elevation"] > current["elevation"]:
                current.update(best=when, elevation=view["elevation"], distance_km=view["distance_km"])
            current["set"] = when
        elif current:
            found.append(current)
            current = None
        when += timedelta(seconds=step)
    return found + ([current] if current else [])
