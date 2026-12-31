"""Look for two sets of lines in public 2017 Keck/NIRSPEC spectra of HD 31412 B.

Every star is compared with other red dwarfs seen the same night with the same setup, so no wavelength
solution is needed. Shifts are in pixels; one pixel is about 4.33 km/s.
"""

import argparse
import csv
import io
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d, median_filter
from scipy.signal import find_peaks

ARCHIVE = "https://koa.ipac.caltech.edu"
KM_S = 4.33  # from the known speeds of tet Per B and HD 263175 B
TARGET = "04555445+044016"
SPINNER = "03331403+461519"  # HD 21845 B, a wide-lined star used as a control
TEMPLATES = {"tet Per B": "02441025+491354", "HD 233153": "05413073+532923", "HD 18143 C": "02553573+265220"}
STANDARD = "HD 29526"  # hot star, used to remove the lines of Earth's air
PIXELS = np.arange(1024.0)
FINE = np.arange(0, 1023, 0.2)
USE = slice(70, -80)
SHIFTS = np.arange(-32, 32.01, 0.5)


def frames(folder):
    """Download the frames needed and return {target or "flat"/"dark": [images]}."""
    query = "SELECT koaid,targname,itime,slitname,koaimtyp,filehand FROM koa_nirspec WHERE koaid LIKE 'NS.20170203.%'"
    form = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query}
    night = list(csv.DictReader(io.StringIO(requests.post(f"{ARCHIVE}/TAP/sync", data=form, timeout=60).text)))
    wide = [row for row in night if row["slitname"] == "0.432x12"]
    wanted = {"flat": [r for r in wide if r["koaimtyp"] == "flatlamp"][:3]}
    wanted["dark"] = [r for r in wide if r["koaimtyp"] == "flatlampoff"][:3]
    for name in (TARGET, SPINNER, *TEMPLATES.values()):
        wanted[name] = [r for r in wide if r["targname"] == name]
    wanted[STANDARD] = [r for r in wide if r["targname"] == STANDARD and r["itime"] == "5000"]

    def load(row):
        path = folder / row["koaid"]
        if not path.exists():
            url = f"{ARCHIVE}/cgi-bin/getKOA/nph-getKOA"
            content = requests.get(url, params={"filehand": row["filehand"]}, timeout=90).content
            if not content.startswith(b"SIMPLE"):
                raise OSError(f"{row['koaid']}: the archive did not return an image")
            path.write_bytes(content)
        return fits.getdata(path).astype(float)

    with ThreadPoolExecutor(5) as pool:
        return {name: list(pool.map(load, rows)) for name, rows in wanted.items()}


def extract(images, response):
    """Subtract the two positions on the slit and add up the light of each order: {(position, row): spectrum}."""
    first, middle = images[0] - images[1], np.mean(images, axis=0)
    sign = np.array([np.sum((image - middle) * first) for image in images])
    pair = [np.mean([i for i, s in zip(images, sign) if s * side > 0], axis=0) for side in (1, -1)]
    out = {}
    for name, picture in (("A", (pair[0] - pair[1]) / response), ("B", (pair[1] - pair[0]) / response)):
        profile = np.median(picture[:, 480:544], axis=1)
        for peak in find_peaks(profile, height=max(20, np.percentile(profile, 97) * 0.12), distance=35)[0]:
            points = []
            for columns in (range(512, 1000, 16), range(496, 20, -16)):
                row = float(peak)
                for column in columns:
                    low = max(0, int(row) - 6)
                    light = np.clip(np.median(picture[low : int(row) + 7, column - 8 : column + 8], axis=1), 0, None)
                    if len(light) < 13 or light.sum() == 0:
                        continue
                    centre = low + (light**2 * np.arange(len(light))).sum() / (light**2).sum()
                    if abs(centre - row) < 3:
                        row = centre
                        points.append((column, row))
            if len(points) < 45:
                continue
            start = np.round(np.polyval(np.polyfit(*zip(*points), 3), PIXELS)).astype(int) - 5
            if start.min() >= 0 and start.max() + 11 <= 1024:
                rows = start + np.arange(11)[:, None]
                out[name, int(peak)] = picture[rows, np.arange(1024)].sum(axis=0)
    return out


def level(spectrum):
    """Remove bad pixels and divide by the smooth shape."""
    smooth = median_filter(spectrum, 5)
    spectrum = np.where(abs(spectrum - smooth) > 0.12 * abs(smooth) + 1, smooth, spectrum)
    top = median_filter(spectrum, 121)
    for _ in range(3):
        top = gaussian_filter1d(np.maximum(spectrum, top), 30)
    return spectrum / np.maximum(top, 1)


def nearest(orders, key):
    close = [k for k in orders if k[0] == key[0] and abs(k[1] - key[1]) < 25]
    return orders[min(close, key=lambda k: abs(k[1] - key[1]))] if close else None


def lines(orders, standard, keys):
    """Star lines only: Earth's air divided out, average zero."""
    out = {}
    for key in keys:
        star, air = nearest(orders, key), nearest(standard, key)
        if star is None or air is None:
            continue
        star, air = level(star), np.clip(level(air), 0.4, 1.1)
        tries = [star / np.interp(PIXELS + d, PIXELS, air) for d in np.arange(-2, 2.01, 0.25)]
        flat = min(tries, key=lambda t: np.std(np.diff(t[60:-60]))) - 1
        flat -= gaussian_filter1d(flat, 30)
        flat[:40] = flat[-50:] = 0
        out[key] = np.clip(flat, -0.3, 0.1)
    return out


def spun(spectrum, width):
    """The same star spinning, with v sin i given in pixels. Input is on the fine grid."""
    grid = np.arange(-int(width * 5) - 5, int(width * 5) + 6) / 5
    inside = np.clip(1 - (grid / width) ** 2, 0, None)
    kernel = 0.8 * np.sqrt(inside) + 0.3 * np.pi * inside
    return np.convolve(spectrum, kernel / kernel.sum(), "same")


def fit(star, template):
    """Unexplained share of the lines for one still star, one spinning star and two stars."""
    keys = [k for k in star if k in template]
    data, model = [star[k][USE] for k in keys], [np.interp(FINE, PIXELS, template[k]) for k in keys]
    total = sum(d @ d for d in data)

    def shifted(spectra):
        return [np.array([np.interp(PIXELS[USE] - s, FINE, f) for s in SHIFTS]) for f in spectra]

    def match(library):
        return sum(m @ d for m, d in zip(library, data)), sum((m * m).sum(axis=1) for m in library)

    library = shifted(model)
    top, size = match(library)
    single = 1 - np.max(top**2 / size) / total
    spin = (np.inf, 0)
    for width in np.arange(0.5, 9.1, 0.5):
        t, s = match(shifted([spun(f, width) for f in model]))
        spin = min(spin, (1 - np.max(t**2 / s) / total, width))
    cross, double = sum(m @ m.T for m in library), (np.inf,)
    for i in range(len(SHIFTS)):
        for j in range(i + 2, min(len(SHIFTS), i + 40)):
            det = size[i] * size[j] - cross[i, j] ** 2
            a, b = (top[i] * size[j] - top[j] * cross[i, j]) / det, (top[j] * size[i] - top[i] * cross[i, j]) / det
            if min(a, b) >= 0.12 * max(a, b):
                left = 1 - (a * top[i] + b * top[j]) / total
                double = min(double, (left, SHIFTS[j] - SHIFTS[i], (SHIFTS[i] + SHIFTS[j]) / 2, b / a))
    return {"single": single, "spin": spin, "double": double}


def match_curve(star, template):
    """Average match with the template at each shift, centred on its middle: [(km/s, match)]."""
    shifts, total = np.arange(-60, 60.01, 0.25), 0
    keys = [k for k in star if k in template]
    for k in keys:
        moved = np.array([np.interp(PIXELS[USE] - s, PIXELS, template[k]) for s in shifts])
        total = total + moved @ star[k][USE] / np.sqrt((moved**2).sum(axis=1) * (star[k][USE] @ star[k][USE]))
    curve = total / len(keys)
    curve = (curve - np.median(curve)) / (curve.max() - np.median(curve))
    top = shifts[curve > 0.5]
    centre = (top[abs(top - shifts[curve.argmax()]) < 12].min() + top[abs(top - shifts[curve.argmax()]) < 12].max()) / 2
    return [((s - centre) * KM_S, v) for s, v in zip(shifts, curve) if abs(s - centre) * KM_S <= 80]


def fake(source, kind, noise, seed):
    """Build a star of known type from a real one, with extra unmatched structure added."""
    rng = np.random.default_rng(seed)
    out = {}
    for key, spectrum in source.items():
        f = np.interp(FINE, PIXELS, spectrum)
        moved = [np.interp(PIXELS - s, FINE, f) for s in (-2.5, 2.5)]
        made = sum(moved) / 2 if kind == "two" else np.interp(PIXELS, FINE, spun(f, 6.0))
        bumps = gaussian_filter1d(rng.normal(size=1024), 1.5)
        made = made + bumps / bumps.std() * noise * made[USE].std()
        made[:40] = made[-50:] = 0
        out[key] = made
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=Path("keck_frames"), help="where to keep about 220 MB of frames")
    parser.add_argument("--save", type=Path, help="write the results to this CSV")
    args = parser.parse_args()
    args.folder.mkdir(exist_ok=True)

    images = frames(args.folder)
    flat = np.mean(images.pop("flat"), axis=0) - np.mean(images.pop("dark"), axis=0)
    response = flat / np.maximum(gaussian_filter1d(gaussian_filter1d(flat, 25, axis=1), 4, axis=0), 50)
    response[(flat < 300) | (response < 0.5) | (response > 1.5)] = 1
    raw = {name: extract(pictures, response) for name, pictures in images.items()}
    keys = [k for k in sorted(raw[TARGET]) if 280 < k[1] < 840]
    clean = {name: lines(orders, raw[STANDARD], keys) for name, orders in raw.items() if name != STANDARD}
    print(f"{len(keys)} orders used")

    names = {TARGET: "HD 31412 B", SPINNER: "HD 21845 B", **{v: k for k, v in TEMPLATES.items()}}
    jobs = [(names[s], names[t], clean[s], clean[t]) for s in clean for t in TEMPLATES.values() if s != t]
    for drop in keys:  # leave one order out at a time, to get an uncertainty
        part = {k: v for k, v in clean[TARGET].items() if k != drop}
        jobs.append(("jackknife", "tet Per B", part, clean[TEMPLATES["tet Per B"]]))
    source, template = clean[TEMPLATES["HD 233153"]], clean[TEMPLATES["tet Per B"]]
    for kind in ("two", "spin"):
        for seed in range(12):
            jobs.append((f"fake {kind}", "tet Per B", fake(source, kind, 0.35, seed), template))
    with ProcessPoolExecutor(6) as pool:
        results = list(pool.map(fit, [j[2] for j in jobs], [j[3] for j in jobs]))

    rows = []
    for (star, against, *_), r in zip(jobs, results):
        rows.append((star, against, r["single"], r["spin"][0], r["double"][0], r["spin"][1], *r["double"][1:]))
        if star not in ("jackknife", "fake two", "fake spin"):
            text = f"{star:11s} against {against:10s} unexplained: still {r['single']:.3f}, spinning {r['spin'][0]:.3f}"
            print(f"{text}, two stars {r['double'][0]:.3f} ({r['double'][1] * KM_S:.0f} km/s apart)")
    apart = np.array([r[6] for r in rows if r[0] == "jackknife"]) * KM_S
    error = np.sqrt((len(apart) - 1) / len(apart) * ((apart - apart.mean()) ** 2).sum())
    error = max(error, 0.5 * KM_S)  # the search moves in half-pixel steps
    print(f"separation {apart.mean():.0f} +/- {error:.0f} km/s leaving out one order at a time")
    for kind in ("jackknife", "fake two", "fake spin"):
        gain = np.array([r[3] - r[4] for r in rows if r[0] == kind])
        print(f"{kind:9s} two stars beat spinning by {gain.mean():+.3f} (range {gain.min():+.3f} to {gain.max():+.3f})")
    if args.save:
        with args.save.open("w", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            head = "star,template,unexplained_still,unexplained_spinning,unexplained_two,spin_pixels"
            writer.writerow(f"{head},separation_pixels,mean_shift_pixels,brightness_ratio".split(","))
            for row in rows:
                if row[0] in names.values():
                    writer.writerow([*row[:2], *(f"{v:.3f}" for v in row[2:])])
        with args.save.with_name(args.save.stem + "_curves.csv").open("w", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(["star", "km_s", "match"])
            for name in (TARGET, TEMPLATES["HD 233153"]):
                for speed, match in match_curve(clean[name], clean[TEMPLATES["tet Per B"]]):
                    writer.writerow([names[name], f"{speed:.1f}", f"{match:.4f}"])


if __name__ == "__main__":
    main()
