from types import SimpleNamespace

import pandas as pd
import pytest

from gwas2atlas import loci


def test_two_signals_give_two_padded_loci(toy_sumstats):
    table = loci.define_loci(toy_sumstats, gap=250_000, pad=100_000)
    assert list(table.chrom) == ["1", "2"]
    for locus in table.itertuples():
        inside = loci.in_locus(toy_sumstats, locus)
        assert set(inside.chrom) == {locus.chrom} and inside.z.abs().max() > 5.45
        assert locus.start < locus.end and locus.n_significant >= 1


def test_distant_hits_on_one_chromosome_are_split(toy_sumstats):
    far = toy_sumstats[toy_sumstats.chrom == "1"].assign(pos=lambda d: d.pos + 50_000_000)
    both = pd.concat([toy_sumstats, far], ignore_index=True)
    table = loci.define_loci(both)
    assert (table.chrom == "1").sum() == 2


def test_windows_are_the_tiled_ones_that_hold_a_hit():
    df = pd.DataFrame({"chrom": ["22", "22", "22"], "pos": [43_389_990, 43_400_000, 10_000_000],
                       "z": [-11.2, 9.0, 1.0]})
    table = loci.define_windows(df)
    assert list(table.locus_id) == ["chr22_41000001_44000001", "chr22_42000001_45000001", "chr22_43000001_46000001"]
    assert (table.n_significant == 2).all()
    assert (table.end - table.start == 3_000_000).all()


def test_a_hit_near_the_chromosome_start_gets_no_negative_window():
    table = loci.define_windows(pd.DataFrame({"chrom": ["1"], "pos": [500_000], "z": [8.0]}))
    assert list(table.start) == [1]


def test_drop_regions_removes_the_mhc():
    df = pd.DataFrame({"chrom": ["6", "6", "8"], "pos": [30_000_000, 40_000_000, 30_000_000], "z": 1.0})
    out = loci.drop_regions(df, loci.LONG_RANGE_LD_HG19)
    assert list(zip(out.chrom, out.pos)) == [("6", 40_000_000), ("8", 30_000_000)]


def test_a_locus_in_the_mhc_overlaps_the_dropped_regions():
    mhc = SimpleNamespace(chrom="6", start=25_846_381, end=29_607_101)
    elsewhere = SimpleNamespace(chrom="6", start=40_000_000, end=40_100_000)
    assert loci.overlaps(mhc, loci.LONG_RANGE_LD_HG19)
    assert not loci.overlaps(elsewhere, loci.LONG_RANGE_LD_HG19)
    assert loci.overlaps(mhc, [[6, 29_000_000, 30_000_000]])


def test_listed_loci_are_read_with_or_without_names(tmp_path):
    path = tmp_path / "loci.tsv"
    path.write_text("locus_id\tchrom\tstart\tend\n21\tchr4\t25342606\t25408838\n")
    assert loci.read_loci(path).iloc[0].to_dict() == {
        "locus_id": "21", "chrom": "4", "start": 25342606, "end": 25408838}
    path.write_text("chrom\tstart\tend\n4\t25342606\t25408838\n")
    assert list(loci.read_loci(path).locus_id) == ["chr4_25342606_25408838"]


def test_clusters_whose_padded_regions_would_overlap_become_one_locus():
    df = pd.DataFrame({"chrom": "1", "pos": [1_000_000, 1_300_000, 2_000_000], "z": 10.0})
    table = loci.define_loci(df, gap=250_000, pad=250_000)
    assert list(zip(table.start, table.end)) == [(750_000, 1_550_000), (1_750_000, 2_250_000)]


def test_a_loci_file_with_a_repeated_id_is_refused(tmp_path):
    path = tmp_path / "loci.tsv"
    path.write_text("locus_id\tchrom\tstart\tend\nA\tchr01\t1\t100\nA\t2\t1\t100\n")
    with pytest.raises(ValueError, match="A"):
        loci.read_loci(path)
    path.write_text("locus_id\tchrom\tstart\tend\nA\tchr01\t1\t100\n")
    assert list(loci.read_loci(path).chrom) == ["1"]


def test_blank_locus_ids_are_named_after_their_region(tmp_path):
    path = tmp_path / "loci.tsv"
    path.write_text("locus_id\tchrom\tstart\tend\n\t1\t100\t200000\n\t1\t300000\t500000\nB\t2\t100\t9000\n")
    assert list(loci.read_loci(path).locus_id) == ["chr1_100_200000", "chr1_300000_500000", "B"]
