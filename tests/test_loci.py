import pandas as pd

from gwas2atlas import loci


def test_two_signals_give_two_padded_loci(toy_sumstats):
    table = loci.define_loci(toy_sumstats, gap=250_000, pad=100_000)
    assert list(table.chrom) == ["1", "2"]
    in_loci = loci.assign_loci(toy_sumstats, table)
    assert set(in_loci.chrom) == {"1", "2"}
    assert in_loci.groupby("locus_id").z.apply(lambda z: z.abs().max()).min() > 5.45
    for locus in table.itertuples():
        assert locus.start < locus.end and locus.n_significant >= 1


def test_distant_hits_on_one_chromosome_are_split(toy_sumstats):
    far = toy_sumstats[toy_sumstats.chrom == "1"].assign(pos=lambda d: d.pos + 50_000_000)
    both = pd.concat([toy_sumstats, far], ignore_index=True)
    table = loci.define_loci(both)
    assert (table.chrom == "1").sum() == 2
