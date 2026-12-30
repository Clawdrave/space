"""Read TESS light curves straight from the public MAST bucket on AWS.

No account or key is needed. Every function takes plain TIC numbers.
"""

from __future__ import annotations

import io
import re
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from time import sleep

import numpy as np
import requests
from astropy.io import fits

BUCKET = "https://stpubdata.s3.us-east-1.amazonaws.com/"

# Quality flags that mark unusable cadences (the usual "default" TESS mask).
BAD_QUALITY = 1 | 2 | 4 | 8 | 16 | 32 | 128 | 512 | 1024 | 4096 | 16384

_session = requests.Session()
_session.mount("https://", requests.adapters.HTTPAdapter(pool_maxsize=32, max_retries=4))


@dataclass
class LightCurve:
    """One star in one sector. Times are BTJD (BJD - 2457000)."""

    tic: int
    sector: int
    source: str
    time: np.ndarray
    flux: np.ndarray
    header: dict


def _tic_path(tic: int) -> str:
    digits = f"{tic:016d}"
    return "/".join(digits[i : i + 4] for i in (0, 4, 8, 12))


def list_keys(prefix: str) -> list[str]:
    """List every object under a prefix, following pagination."""
    keys, token = [], None
    while True:
        params = {"list-type": "2", "prefix": prefix}
        if token:
            params["continuation-token"] = token
        reply = _session.get(BUCKET, params=params, timeout=30)
        reply.raise_for_status()
        keys += re.findall(r"<Key>([^<]*)</Key>", reply.text)
        more = re.search(r"<NextContinuationToken>([^<]*)<", reply.text)
        if not more:
            return keys
        token = more.group(1)


def list_sector(sector: int, workers: int = 32) -> list[str]:
    """Keys of every 2-minute light curve in a sector."""
    prefixes = [f"tess/public/tid/s{sector:04d}/0000/00{n:02d}/{d}" for n in range(100) for d in range(10)]
    with ThreadPoolExecutor(workers) as pool:
        found = pool.map(list_keys, prefixes)
    return sorted(key for keys in found for key in keys if key.endswith("s_lc.fits"))


def fetch(key: str, attempts: int = 4) -> bytes:
    """Download one file, retrying transfers that break part-way."""
    for attempt in range(attempts):
        try:
            reply = _session.get(BUCKET + key, timeout=60)
            reply.raise_for_status()
            return reply.content
        except (requests.ConnectionError, requests.Timeout, requests.exceptions.ChunkedEncodingError):
            if attempt == attempts - 1:
                raise
            sleep(2**attempt)
    raise ValueError("attempts must be at least 1")


def find_target(tic: int, sectors: range, source: str = "auto") -> dict[int, tuple[str, str]]:
    """Map sector -> (source, key). "auto" prefers 2-minute data over full-frame data."""
    path = _tic_path(tic)
    prefixes = {
        "2min": "tess/public/tid/s{:04d}/" + path + "/",
        "ffi": "mast/hlsp/tess-spoc/s{:04d}/target/" + path + "/",
        "qlp": "mast/hlsp/qlp/s{:04d}/" + path + "/",
    }
    order = ("2min", "ffi") if source == "auto" else (source,)

    def look(job):
        sector, kind = job
        keys = [k for k in list_keys(prefixes[kind].format(sector)) if k.endswith("lc.fits") and "fast" not in k]
        return sector, kind, keys

    found: dict[int, tuple[str, str]] = {}
    with ThreadPoolExecutor(24) as pool:
        for sector, kind, keys in pool.map(look, [(s, k) for k in order for s in sectors]):
            if keys and sector not in found:
                found[sector] = (kind, keys[0])
    return dict(sorted(found.items()))


def parse(content: bytes, tic: int = 0, sector: int = 0, source: str = "", column: str | None = None) -> LightCurve:
    """Turn FITS bytes into a cleaned, median-normalised light curve (empty if unusable)."""
    with fits.open(io.BytesIO(content), memmap=False) as hdus:
        table, header = hdus[1].data, dict(hdus[0].header)
        # QLP has no PDCSAP column: use its raw aperture flux.
        column = column or ("PDCSAP_FLUX" if "PDCSAP_FLUX" in table.names else "SAP_FLUX")
        time = np.asarray(table["TIME"], float)
        flux = np.asarray(table[column], float)
        good = np.isfinite(time * flux) & ((table["QUALITY"] & BAD_QUALITY) == 0)
        if source == "qlp":
            good &= table["QUALITY"] == 0
    time, flux = time[good], flux[good]
    level = np.median(flux) if len(flux) else 0.0
    if not level > 0:  # background-subtracted light at or below zero cannot be normalised
        return LightCurve(tic, sector, source, time[:0], flux[:0], header)
    return LightCurve(tic, sector, source, time, flux / level, header)


def load_target(tic: int, sectors: range, source: str = "auto") -> list[LightCurve]:
    """Download every available light curve of one star."""
    found = find_target(tic, sectors, source)
    with ThreadPoolExecutor(8) as pool:
        contents = list(pool.map(lambda item: fetch(item[1]), found.values()))
    curves = [parse(c, tic, s, kind) for (s, (kind, _)), c in zip(found.items(), contents)]
    return [curve for curve in curves if len(curve.time)]
