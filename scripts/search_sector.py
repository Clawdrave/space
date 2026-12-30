#!/usr/bin/env python3
"""Search every 2-minute light curve in one TESS sector.

python scripts/search_sector.py --sector 110 --limit 200     # quick look
python scripts/search_sector.py --sector 110                 # the full run (about 21 GB streamed, not stored)
"""

import argparse
import csv
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from multiprocessing import get_context
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from secondlight import archive, lightcurve, search

FIELDS = {"tic": "TICID", "ra": "RA_OBJ", "dec": "DEC_OBJ", "tmag": "TESSMAG", "teff": "TEFF", "radius": "RADIUS"}


def work(keys: list[str]) -> list[dict]:
    rows = []
    with ThreadPoolExecutor(8) as pool:
        for content in pool.map(archive.fetch, keys):
            curve = archive.parse(content)
            if not len(curve.time):
                continue
            time, flux = lightcurve.bin_time(curve.time, curve.flux)
            found = search.analyse(time, flux)
            if found:
                rows.append({name: curve.header.get(card) for name, card in FIELDS.items()} | found)
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sector", type=int, required=True)
    parser.add_argument("--limit", type=int, help="only the first N stars")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()

    keys = archive.list_sector(args.sector)[: args.limit]
    print(f"sector {args.sector}: {len(keys)} light curves")
    batches = [keys[i : i + 32] for i in range(0, len(keys), 32)]
    # Spawn, not fork: a forked worker would share the parent's open network connections.
    with ProcessPoolExecutor(args.workers, mp_context=get_context("spawn")) as pool:
        rows = [row for batch in pool.map(work, batches) for row in batch]
    if not rows:
        sys.exit("nothing to search")

    out = args.out or Path(f"results/sector_{args.sector}.csv")
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print(f"searched {len(rows)} stars, {sum(map(search.is_repeating, rows))} with repeating dips -> {out}")


if __name__ == "__main__":
    main()
