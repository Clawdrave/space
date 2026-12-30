"""Print how dark one spot on the Moon looks in every close-up photo of it, and say when it changed.

python scripts/moon_spot.py 19.2329 297.7258 --reference M107285914RC --save spot.png
"""

import argparse

import numpy as np

from space import moon


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("lat", type=float)
    p.add_argument("lon", type=float, help="degrees east, 0 to 360")
    p.add_argument("--reference", help="photo the coordinate was measured in (default: the oldest)")
    p.add_argument("--save", help="write the patches, oldest first, to this image file")
    a = p.parse_args()

    rows = []
    for shot, dark, patch in moon.follow(a.lat, a.lon, a.reference):
        print(f"{shot['date']}  {shot['name']:<14} {100 * (np.exp(dark) - 1):+6.1f}%", flush=True)
        rows.append((shot["date"], dark, patch))
    s = moon.switch([r[0] for r in rows], [r[1] for r in rows])
    if s and abs(s["size"]) > 0.1 and s["gap"] > 0:
        print(f"Changed by {100 * (np.exp(s['size']) - 1):+.0f}% between {s['before']} and {s['after']}.")
    else:
        print("No clean change.")
    if a.save and rows:
        import cv2

        cv2.imwrite(a.save, np.hstack([np.clip(r[2] / np.median(r[2]) * 110.0, 0, 255).astype(np.uint8) for r in rows]))


if __name__ == "__main__":
    main()
