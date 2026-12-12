from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

from gwas2atlas import run


def window(name, middle, pos, pip, cs):
    d = pd.DataFrame({"chrom": "1", "pos": pos, "ref": "A", "alt": "G", "z": 5.0, "pip": pip, "cs": cs, "locus_id": name})
    return d.assign(from_centre=(d.pos - middle).abs())


def test_a_credible_set_that_spans_two_windows_is_reported_once_and_whole():
    pos = [100, 200, 300, 400]
    left = window("left", 150, pos, [0.4, 0.3, 0.2, 0.1], 1.0)
    right = window("right", 350, pos, [0.35, 0.3, 0.2, 0.15], 1.0)
    out = run.merge_windows([left, right])
    assert list(out.pos) == pos and list(out.locus_id) == ["left"] * 4
    assert list(out.pip) == [0.4, 0.3, 0.2, 0.1] and list(out.cs) == [1.0] * 4


def test_a_set_is_dropped_when_the_window_its_strongest_variant_is_central_to_found_none():
    edge = window("edge", 1000, [100, 200], [0.6, 0.4], 1.0)
    home = window("home", 150, [100, 200], [0.3, 0.2], np.nan)
    out = run.merge_windows([edge, home])
    assert list(out.locus_id) == ["home"] * 2 and list(out.pip) == [0.3, 0.2] and out.cs.isna().all()


def test_of_two_sets_that_share_a_variant_the_one_with_the_more_central_strongest_variant_stays():
    left = window("left", 190, [100, 200, 300], [0.1, 0.6, 0.3], [np.nan, 1.0, 1.0])
    right = window("right", 400, [200, 300, 500], [0.3, 0.5, 0.2], [1.0, 1.0, 1.0])
    out = run.merge_windows([left, right]).sort_values("pos")
    assert list(out.pos) == [100, 200, 300, 500]
    assert list(out.locus_id) == ["left", "left", "left", "right"]
    assert list(out.pip) == [0.1, 0.6, 0.3, 0.2]
    assert list(out.cs.fillna(0)) == [0, 1.0, 1.0, 0]


def test_windows_that_do_not_overlap_come_through_unchanged():
    a = window("a", 150, [100, 200], [0.7, 0.3], 1.0)
    b = window("b", 950, [900, 1000], [0.5, 0.05], [1.0, np.nan])
    out = run.merge_windows([a, b])
    assert list(out.locus_id) == ["a", "a", "b", "b"] and list(out.cs.fillna(0)) == [1.0, 1.0, 1.0, 0]


def test_a_locus_emptied_by_the_dropped_regions_says_so(capsys):
    cfg = {"finemap": {"method": "susie", "ld": "ukb"}}
    none = pd.DataFrame({"chrom": [], "pos": []})
    mhc = SimpleNamespace(locus_id="35", chrom="6", start=25_846_381, end=29_607_101)
    assert run.finemap_locus(cfg, Path("unused"), mhc, none) == (None, None)
    assert "fewer than two variants outside the regions left out for long-range LD" in capsys.readouterr().out
    elsewhere = SimpleNamespace(locus_id="9", chrom="1", start=1, end=1_000)
    assert run.finemap_locus(cfg, Path("unused"), elsewhere, none) == (None, None)
    assert "fewer than two variants in the summary statistics" in capsys.readouterr().out
