"""The galaxy spin study: its data must give the published numbers, and its tools must treat mirror images alike."""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1] / "galaxy-spin"


def tool(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / f"tools/{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_counts_match_the_paper():
    table = pd.read_csv(ROOT / "data/jwst_spirals.csv")
    south = table[table.field == "GOODS-S"]
    assert len(table) == 3917 and (table.spin == 1).sum() == 1994
    assert (south.spin == 1).sum() == 156 and (south.spin == -1).sum() == 168


def test_published_directions_agree():
    table = pd.read_csv(ROOT / "data/published_list_check.csv")
    clear = table[table.counted_in_paper & table.clear_to_network]
    assert len(clear) == 190 and (clear.network_spin == clear.published_spin).all()


def test_nearby_spirals_are_even():
    spin = pd.read_csv(ROOT / "data/nearby_spirals.csv.gz").spin
    assert len(spin) == 164375 and abs((spin == 1).mean() - 0.5) < 3 * 0.5 / np.sqrt(len(spin))


def test_saved_results_are_complete():
    saved = json.loads((ROOT / "numbers.json").read_text(encoding="utf-8"))
    assert {"claim", "jwst", "nearby", "public code"} <= set(saved)


def test_fixed_formula_flips_with_the_mirror():
    plain = tool("plain_direction")
    image = plain.draw(noise=0.02)
    assert plain.score(image) > 0.5
    assert np.isclose(plain.score(image), -plain.score(image[:, ::-1]), atol=0.02)


def test_one_line_removes_the_bias():
    out = tool("gap_marker").trial(60)
    assert out[False][0] != out[False][1] and out[True] == [0, 0]
