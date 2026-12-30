"""Which asteroid was in front of the camera? Uses JPL's public services."""

from __future__ import annotations

import re
from datetime import datetime, timedelta

import numpy as np
import requests

SB_IDENT = "https://ssd-api.jpl.nasa.gov/sb_ident.api"
HORIZONS = "https://ssd.jpl.nasa.gov/api/horizons.api"
TESS_SPACECRAFT = "500@-95"


def _sexagesimal(value: float) -> str:
    seconds = round(abs(value) * 36000)
    return f"{'M' if value < 0 else ''}{seconds // 36000:02d}-{seconds // 600 % 60:02d}-{seconds % 600 / 10:04.1f}"


def near_position(
    ra: float, dec: float, when: datetime, half_width_deg: float = 0.4, faintest: float = 18
) -> list[str]:
    """Known asteroids near a position as seen from Earth's centre."""
    params = {
        "mpc-code": "500",
        "obs-time": when.strftime("%Y-%m-%d_%H:%M:%S"),
        "fov-ra-center": _sexagesimal(ra / 15),
        "fov-dec-center": _sexagesimal(dec),
        "fov-ra-hwidth": half_width_deg,
        "fov-dec-hwidth": half_width_deg,
        "two-pass": "true",
        "suppress-first-pass": "true",
        "req-elem": "false",
        "vmag-lim": faintest,
    }
    reply = requests.get(SB_IDENT, params=params, timeout=90)
    reply.raise_for_status()
    return [row[0].strip() for row in reply.json().get("data_second_pass") or []]


def closest_approach(name: str, ra: float, dec: float, when: datetime, hours: float = 6) -> dict:
    """Closest approach on the sky as seen from the TESS spacecraft itself."""
    number = re.match(r"(\d+)\s", name + " ")
    target = f"{number.group(1)};" if number else f"DES={re.sub(r'[()]', '', name).strip()};"
    params = {
        "format": "text",
        "COMMAND": f"'{target}'",
        "EPHEM_TYPE": "OBSERVER",
        "CENTER": f"'{TESS_SPACECRAFT}'",
        "START_TIME": f"'{when - timedelta(hours=hours):%Y-%m-%d %H:%M}'",
        "STOP_TIME": f"'{when + timedelta(hours=hours):%Y-%m-%d %H:%M}'",
        "STEP_SIZE": "'10m'",
        "QUANTITIES": "'1,9'",
        "ANG_FORMAT": "DEG",
        "CSV_FORMAT": "YES",
    }
    text = requests.get(HORIZONS, params=params, timeout=60).text
    if "$$SOE" not in text:
        raise RuntimeError(f"Horizons gave no ephemeris for {name}: {text[-200:]}")
    rows = [line.split(",") for line in text.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()]
    gaps = [np.hypot((float(r[3]) - ra) * np.cos(np.radians(dec)), float(r[4]) - dec) * 3600 for r in rows]
    best = int(np.argmin(gaps))
    return {"name": name, "arcsec": float(gaps[best]), "time_ut": rows[best][0].strip(), "v_mag": float(rows[best][5])}
