import gzip

import numpy as np
import pandas as pd
import pytest

from gwas2atlas import sumstats


def frame(**over):
    base = dict(chrom=["1", "1", "X", "2", "2"], pos=[10, 20, 30, 40, 50],
                ref=["A", "AT", "C", "G", "T"], alt=["G", "A", "T", "G", "C"],
                beta=[0.1, 0.2, 0.3, 0.4, -0.5], se=[0.05, 0.1, 0.1, 0.1, 0.25])
    base.update(over)
    return pd.DataFrame(base)


def test_clean_keeps_autosomal_snvs_and_indels():
    out = sumstats.clean(frame())
    assert list(out.pos) == [10, 20, 50]
    assert np.allclose(out.z, [2.0, 2.0, -2.0])
    assert list(sumstats.snvs(out).pos) == [10, 50]


def test_orient_swaps_and_resigns_when_effect_allele_is_reference():
    df = sumstats.snvs(sumstats.clean(frame()))
    out = sumstats.orient(df, np.array(["G", "T"]))
    first = out[out.pos == 10].iloc[0]
    assert (first.ref, first.alt, first.z) == ("G", "A", -2.0)
    assert (out.attrs["n_swapped"], out.attrs["n_dropped"]) == (1, 0)


def test_orient_drops_variants_matching_neither_allele():
    df = sumstats.snvs(sumstats.clean(frame()))
    out = sumstats.orient(df, np.array(["C", "T"]))
    assert list(out.pos) == [50]
    assert out.attrs["n_dropped"] == 1


def test_load_reports_a_missing_column(tmp_path):
    path = tmp_path / "s.tsv"
    frame().to_csv(path, sep="\t", index=False)
    cols = dict(chrom="chrom", pos="pos", ref="ref", alt="alt", beta="beta", se="SE")
    with pytest.raises(ValueError, match="no column"):
        sumstats.load_sumstats(path, cols, n=1000)


def test_orient_works_without_a_beta_column():
    df = sumstats.snvs(sumstats.clean(frame())).drop(columns=["beta", "se"])
    out = sumstats.orient(df, np.array(["G", "T"]))
    assert out[out.pos == 10].z.iloc[0] == -2.0


def test_quality_filter_uses_whichever_frequency_column_is_mapped():
    df = frame().assign(eaf=[0.5, 0.5, 0.5, 0.5, 0.9995], info=[0.9, 0.9, 0.9, 0.9, 0.9])
    assert list(sumstats.filter_quality(df, min_maf=0.001, min_info=0.6).pos) == [10, 20, 30, 40]
    assert len(sumstats.filter_quality(frame(), min_maf=0.001, min_info=0.6)) == 5


def test_liftover_moves_positions_and_drops_the_unmapped(tmp_path):
    pytest.importorskip("pyliftover")
    chain = tmp_path / "toy.chain"
    chain.write_text("chain 1000 chr1 1000 + 0 500 chr1 1100 + 100 600 1\n500\n\n")
    df = pd.DataFrame({"chrom": ["1", "1", "2"], "pos": [10, 900, 10], "ref": "A", "alt": "G", "z": 1.0})
    out = sumstats.liftover(df, str(chain))
    assert list(out.pos) == [110]
    assert out.attrs["n_unlifted"] == 2


def test_load_takes_z_scores_and_skips_a_pgc_header(tmp_path):
    path = tmp_path / "s.tsv.gz"
    body = frame().assign(z=[2.0, 2.0, 1.0, 1.0, -2.0]).drop(columns=["beta", "se"])
    with gzip.open(path, "wt") as fh:
        fh.write("##fileFormat=PGCsumstatsVCFv1.0\n##nCase=1\n")
        body.rename(columns={"chrom": "#CHROM"}).to_csv(fh, sep="\t", index=False)
    cols = {"chrom": "#CHROM", "pos": "pos", "ref": "ref", "alt": "alt", "z": "z"}
    out = sumstats.load_sumstats(path, cols, n=1000)
    assert list(out.pos) == [10, 20, 50]
    assert list(out.z) == [2.0, 2.0, -2.0]


def test_load_asks_for_an_effect_when_none_is_mapped(tmp_path):
    cols = dict(chrom="chrom", pos="pos", ref="ref", alt="alt", beta="beta")
    with pytest.raises(ValueError, match="beta and se, or z"):
        sumstats.load_sumstats(tmp_path / "s.tsv", cols, n=1000)


def test_chromosome_labels_are_read_whatever_their_form():
    labels = pd.Series(["01", "Chr1", "CHR2", "chr22", "1.0", "X", "10"])
    assert list(sumstats.chrom_label(labels)) == ["1", "1", "2", "22", "1", "X", "10"]


def test_a_row_written_twice_is_kept_once_and_a_variant_written_both_ways_is_dropped():
    df = pd.DataFrame({"chrom": "1", "pos": [10, 10, 20, 20, 30, 40], "ref": ["A", "A", "C", "G", "T", "T"],
                       "alt": ["G", "G", "G", "C", "C", "C"], "z": [2.0, 2.0, 3.0, -3.0, float("inf"), 1.0]})
    out = sumstats.clean(df)
    assert list(out.pos) == [10, 40]
    assert (out.attrs["n_repeated"], out.attrs["n_invalid"]) == (2, 1)


def test_a_missing_standard_error_drops_the_row_even_when_z_is_given():
    out = sumstats.clean(frame(se=[0.05, None, 0.1, 0.1, 0.25]).assign(z=1.0))
    assert list(out.pos) == [10, 50]


def test_liftover_keeps_a_variant_listed_twice_and_drops_two_positions_that_land_on_one(tmp_path):
    pytest.importorskip("pyliftover")
    chain = tmp_path / "toy.chain"
    chain.write_text("chain 1000 1 1000 + 0 500 1 1100 + 100 600 1\n500\n\n"
                     "chain 1000 1 1000 + 600 700 1 1100 + 100 200 2\n100\n\n")
    df = pd.DataFrame({"chrom": "1", "pos": [10, 10, 20, 610], "ref": "A", "alt": "G", "z": 1.0})
    assert list(sumstats.liftover(df[:3], str(chain)).pos) == [110, 110, 120]
    out = sumstats.liftover(df, str(chain))
    assert list(out.pos) == [120] and out.attrs == {"n_unlifted": 0, "n_clashing": 3}


def test_a_raw_column_named_like_one_of_ours_does_not_get_in_the_way(tmp_path):
    path = tmp_path / "s.tsv"
    frame().assign(hm_beta=lambda d: d.beta, beta=99.0).to_csv(path, sep="\t", index=False)
    cols = dict(chrom="chrom", pos="pos", ref="ref", alt="alt", beta="hm_beta", se="se")
    assert list(sumstats.load_sumstats(path, cols, n=1000).z) == [2.0, 2.0, -2.0]
