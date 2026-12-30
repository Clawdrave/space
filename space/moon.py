"""Follow one spot on the Moon through every close-up photo NASA's LRO has taken of it."""

from __future__ import annotations

import io
import re
from datetime import date

import numpy as np
import requests

METRES_PER_DEGREE = 1_737_400 * np.pi / 180
SEARCH = "https://oderest.rsl.wustl.edu/live2/"
STEP = 1.25  # metres per pixel of the aligned tiles
TILE = 560  # pixels across an aligned tile


def photos(lat, lon, max_sun=46.0, max_scale=1.35):
    """LROC narrow-angle photos that cover a point, oldest first. `max_sun` limits the Sun's angle from overhead."""
    near = {
        "minlat": lat - 0.002,
        "maxlat": lat + 0.002,
        "westernlon": lon - 0.002,
        "easternlon": lon + 0.002,
        "loc": "f",
    }
    query = {
        "query": "product",
        "target": "moon",
        "results": "mp",
        "output": "JSON",
        "ihid": "LRO",
        "iid": "LROC",
        "pt": "CDRNAC4",
    }
    reply = requests.get(SEARCH, params=query | near | {"limit": 100}, timeout=90)
    reply.raise_for_status()
    found = reply.json()["ODEResults"].get("Products")
    found = found["Product"] if isinstance(found, dict) else []
    out = {}
    for p in found if isinstance(found, list) else [found]:
        if float(p["Incidence_angle"]) > max_sun or float(p["Map_resolution"]) > max_scale:
            continue
        ring = re.findall(r"\(\((.*?)\)\)", p["Footprint_geometry"])[0].split(",")[:4]
        name = p["pdsid"].split(".")[-1].upper()
        out[name] = {
            "name": name,
            "date": date.fromisoformat((p.get("UTC_start_time") or p["Observation_time"])[:10]),
            "sun": float(p["Incidence_angle"]),
            "corners": [tuple(map(float, c.split())) for c in ring],  # upper right, lower right, lower left, upper left
            "url": _browse(p["LabelURL"]),
        }
    return sorted(out.values(), key=lambda p: p["date"])


def _browse(url):
    """Address of the full-resolution JPEG copy, about 40 MB instead of 500 MB."""
    parts = url.replace("/DATA/", "/EXTRAS/BROWSE/").split("/")
    i = parts.index("BROWSE")
    return "/".join([*parts[: i + 1], parts[i + 2], parts[-1].split(".")[0] + "_pyr.tif"])


def read(photo):
    import tifffile

    reply = requests.get(photo["url"], timeout=120)
    reply.raise_for_status()
    return tifffile.imread(io.BytesIO(reply.content), key=0)


def _tile(image, photo, lat, lon, size, step, shift=None):
    """North-up square centred on a point. `shift` is a 2x3 pixel correction applied first."""
    import cv2

    h, w = image.shape
    k = np.cos(np.radians(lat))
    half = size * step / 2
    ground = [
        ((x - lon) * METRES_PER_DEGREE * k + half, half - (y - lat) * METRES_PER_DEGREE) for x, y in photo["corners"]
    ]
    to_photo = cv2.getPerspectiveTransform(np.float32(ground), np.float32([(w, 0), (w, h), (0, h), (0, 0)]))
    m = to_photo @ np.diag([step, step, 1.0])
    if shift is not None:
        m = m @ np.vstack([shift, [0, 0, 1]])
    box = cv2.perspectiveTransform(np.float32([[[0, 0], [size, 0], [size, size], [0, size]]]), m)[0]
    lo = np.maximum(np.floor(box.min(0)).astype(int) - 3, 0)
    hi = np.minimum(np.ceil(box.max(0)).astype(int) + 3, [w, h])
    if (hi - lo).min() < 40:
        return np.zeros((size, size), np.uint8)
    move = np.array([[1, 0, -lo[0]], [0, 1, -lo[1]], [0, 0, 1.0]])
    part = image[lo[1] : hi[1], lo[0] : hi[0]]
    return cv2.warpPerspective(part, move @ m, (size, size), flags=cv2.INTER_LINEAR | cv2.WARP_INVERSE_MAP)


def _flatten(a, scale):
    import cv2

    a = a.astype(np.float32)
    d = a - cv2.GaussianBlur(a, (0, 0), scale)
    return d / np.sqrt(cv2.GaussianBlur(d * d, (0, 0), scale) + 4)


def _match(ref, new, reach):
    """Affine map from `ref` pixels to `new` pixels, found from craters both contain, and how many agree."""
    import cv2

    sift = cv2.SIFT_create(4000, contrastThreshold=0.015)

    def craters(a, sign):
        grey = np.clip(_flatten(a, 12) * 40 * sign + 128, 0, 255).astype(np.uint8)
        return sift.detectAndCompute(grey, cv2.erode((a > 0).astype(np.uint8) * 255, np.ones((15, 15))))

    ka, da = craters(ref, 1)
    best = (None, 0)
    for sign in (1, -1):  # morning and evening light swap the bright and dark sides
        kb, db = craters(new, sign)
        if da is None or db is None or len(kb) < 2:
            continue
        pairs = [m for m in cv2.BFMatcher().knnMatch(da, db, k=2) if len(m) == 2]
        pairs = [x for x, y in pairs if x.distance < 0.88 * y.distance]
        if len(pairs) < 8:
            continue
        p = np.float32([ka[x.queryIdx].pt for x in pairs])
        q = np.float32([kb[x.trainIdx].pt for x in pairs])
        close = np.hypot(*(p - q).T) < reach
        p, q = p[close], q[close]
        if len(p) < 8:
            continue
        t, used = cv2.estimateAffinePartial2D(p, q, ransacReprojThreshold=5, maxIters=30000, confidence=0.9999)
        if t is None or abs(t[0, 0] - 1) > 0.06 or abs(t[0, 1]) > 0.06 or used.sum() <= best[1]:
            continue
        used = used.ravel() > 0
        finer = cv2.estimateAffine2D(p[used], q[used])[0] if used.sum() > 14 else t
        best = (t if finer is None else finer, int(used.sum()))
    return best


def _settle(ref, new):
    """Remove the last pixel or two of offset at the centre, left over from slopes."""
    import cv2

    flow = cv2.DISOpticalFlow_create(cv2.DISOPTICAL_FLOW_PRESET_MEDIUM)
    flow.setFinestScale(1)
    a, b = (np.clip(_flatten(z, 10) * 35 + 128, 0, 255).astype(np.uint8) for z in (ref, new))
    f = flow.calc(a, b, None)
    c = len(ref) // 2
    dx, dy = (cv2.GaussianBlur(cv2.medianBlur(f[..., i], 5), (0, 0), 10)[c, c] for i in (0, 1))
    return cv2.warpAffine(
        new, np.float32([[1, 0, dx], [0, 1, dy]]), new.shape, flags=cv2.INTER_LINEAR | cv2.WARP_INVERSE_MAP
    )


def darkness(patch, dx=0.0, dy=0.0, step=STEP):
    """Log brightness of a 4 m spot compared with the ground 10 to 22 m away. Negative is darker."""
    import cv2

    n = len(patch) // 2
    y, x = np.mgrid[-n : n + 1, -n : n + 1] * step
    r = np.hypot(x - dx, y - dy)
    v = np.log(np.maximum(cv2.GaussianBlur(patch.astype(np.float32), (0, 0), 0.8), 1))
    return float(v[r < 4].mean() - np.median(v[(r > 10) & (r < 22)]))


def follow(lat, lon, reference=None, max_sun=46.0):
    """Yield (photo, darkness, 100 m patch) for every photo of a point that can be lined up.

    LRO's own positions are off by up to a few hundred metres, so a coordinate only means something
    relative to one photo. `reference` names it; the default is the oldest.
    """
    shots = photos(lat, lon, max_sun)
    if not shots:
        return
    first = next((s for s in shots if s["name"] == reference), shots[0])
    image = read(first)
    wide = _tile(image, first, lat, lon, 1400, 5.0)
    ref = _tile(image, first, lat, lon, TILE, STEP)
    c = TILE // 2
    for shot in shots:
        if shot is first:
            tile = ref
        else:
            image = read(shot)
            coarse, n = _match(wide, _tile(image, shot, lat, lon, 1400, 5.0), 250)
            if n < 12:
                continue
            offset = (coarse[:, :2] @ [700, 700] + coarse[:, 2] - 700) * 5.0 / STEP
            start = np.array([[1, 0, offset[0]], [0, 1, offset[1]]])
            fine, n = _match(ref, _tile(image, shot, lat, lon, TILE, STEP, start), 60)
            if n < 14:
                continue
            both = (np.vstack([start, [0, 0, 1]]) @ np.vstack([fine, [0, 0, 1]]))[:2]
            tile = _settle(ref, _tile(image, shot, lat, lon, TILE, STEP, both))
        patch = tile[c - 40 : c + 41, c - 40 : c + 41]
        if (patch == 0).mean() < 0.02:
            yield shot, darkness(patch), patch


def switch(dates, values, each_side=2):
    """Best single change in a series: size, gap, last date before and first date after.

    A positive gap means every value after the change lies beyond every value before it.
    """
    v = np.asarray(values, float)
    best = None
    for s in range(1, len(v)):
        if dates[s] == dates[s - 1] or min(len(set(dates[:s])), len(set(dates[s:]))) < each_side:
            continue
        a, b = v[:s], v[s:]
        cost = np.abs(a - np.median(a)).sum() + np.abs(b - np.median(b)).sum()
        if best is None or cost < best[0]:
            best = (cost, s)
    if best is None:
        return None
    s = best[1]
    a, b = v[:s], v[s:]
    size = float(np.median(b) - np.median(a))
    gap = float(a.min() - b.max() if size < 0 else b.min() - a.max())
    return {"size": size, "gap": gap, "before": dates[s - 1], "after": dates[s]}
