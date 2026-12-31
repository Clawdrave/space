"""Ask public catalogues whether an object is already known."""

from __future__ import annotations

import csv
import io
import re

import numpy as np
import requests

VSX = "https://vsx.aavso.org/index.php"
SIMBAD = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
EXOFOP = "https://exofop.ipac.caltech.edu/tess/target.php"
TESS_EB = "http://tessebs.villanova.edu/{:010d}"


def variable_stars(ra: float, dec: float, radius_arcsec: float = 126) -> list[dict]:
    """Known variables near a position, nearest first (AAVSO VSX)."""
    params = {
        "view": "api.list",
        "ra": round(ra, 5),
        "dec": round(dec, 5),
        "radius": radius_arcsec / 3600,
        "format": "json",
    }
    reply = requests.get(VSX, params=params, timeout=30)
    reply.raise_for_status()
    objects = reply.json().get("VSXObjects") or {}
    found = objects.get("VSXObject", []) if isinstance(objects, dict) else []
    found = [found] if isinstance(found, dict) else found
    for item in found:
        dx = (float(item["RA2000"]) - ra) * np.cos(np.radians(dec))
        item["arcsec"] = float(np.hypot(dx, float(item["Declination2000"]) - dec) * 3600)
    return sorted(found, key=lambda item: item["arcsec"])


def simbad(ra: float, dec: float, radius_arcsec: float = 15) -> list[dict]:
    """SIMBAD objects near a position, nearest first."""
    query = (
        "select b.main_id, b.otype, b.sp_type, b.nbref, "
        f"distance(point('ICRS',b.ra,b.dec),point('ICRS',{ra},{dec}))*3600 as arcsec from basic as b "
        f"where contains(point('ICRS',b.ra,b.dec),circle('ICRS',{ra},{dec},{radius_arcsec / 3600}))=1"
    )
    params = {"request": "doQuery", "lang": "adql", "format": "csv", "query": query}
    reply = requests.get(SIMBAD, params=params, timeout=30)
    reply.raise_for_status()
    if reply.text.lstrip().startswith("<"):  # SIMBAD reports query errors as XML with status 200
        raise RuntimeError("SIMBAD rejected the query")
    rows = [row for row in csv.DictReader(io.StringIO(reply.text)) if row.get("otype")]
    return sorted(rows, key=lambda row: float(row["arcsec"]))


def exofop(tic: int) -> dict:
    """Planet-candidate records for one star (official TOIs and community CTOIs)."""
    reply = requests.get(EXOFOP, params={"id": tic, "json": ""}, timeout=30)
    reply.raise_for_status()
    record = reply.json()
    return {"tois": record.get("tois", []), "ctois": record.get("ctois", [])}


def eclipsing_binary(tic: int) -> str:
    """'yes', 'no' or 'staged' (accepted for a coming release of the TESS EB catalogue).

    Stars that were looked at and turned down have a page too, marked "False".
    """
    text = re.sub(r"<[^>]+>|\s+", " ", requests.get(TESS_EB.format(tic), timeout=30).text)
    if "not in the catalog" in text or re.search(r"Changes made to this signal\s+\d+\s+False\b", text):
        return "no"
    return "staged" if "staged for inclusion" in text else "yes"
