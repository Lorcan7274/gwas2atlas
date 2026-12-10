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
    assert out.attrs == {"n_swapped": 1, "n_dropped": 0}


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
