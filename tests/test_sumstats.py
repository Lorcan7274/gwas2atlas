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


def test_clean_keeps_autosomal_biallelic_snvs():
    out = sumstats.clean(frame())
    assert list(out.pos) == [10, 50]
    assert np.allclose(out.z, [2.0, -2.0])


def test_orient_swaps_and_resigns_when_effect_allele_is_reference():
    df = sumstats.clean(frame())
    out = sumstats.orient(df, np.array(["G", "T"]))
    first = out[out.pos == 10].iloc[0]
    assert (first.ref, first.alt, first.z) == ("G", "A", -2.0)
    assert out.attrs == {"n_swapped": 1, "n_dropped": 0}


def test_orient_drops_variants_matching_neither_allele():
    df = sumstats.clean(frame())
    out = sumstats.orient(df, np.array(["C", "T"]))
    assert list(out.pos) == [50]
    assert out.attrs["n_dropped"] == 1


def test_load_reports_a_missing_column(tmp_path):
    path = tmp_path / "s.tsv"
    frame().to_csv(path, sep="\t", index=False)
    cols = dict(chrom="chrom", pos="pos", ref="ref", alt="alt", beta="beta", se="SE")
    with pytest.raises(ValueError, match="no column"):
        sumstats.load_sumstats(path, cols, n=1000)
