from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from gwas2atlas import ld


def test_align_flips_z_and_subsets_the_matrix():
    locus = pd.DataFrame({"chrom": "1", "pos": [100, 200, 300, 400],
                          "ref": ["A", "C", "G", "T"], "alt": ["G", "T", "A", "C"],
                          "z": [1.0, 2.0, 3.0, 4.0]})
    bim = pd.DataFrame({"chrom": "1", "snp": list("abcd"), "cm": 0,
                        "pos": [100, 200, 250, 400],
                        "a1": ["G", "C", "A", "A"], "a2": ["A", "T", "C", "C"]})
    matrix = np.arange(16.0).reshape(4, 4)
    out, sub = ld.align_to_panel(locus, bim, matrix)
    assert list(out.pos) == [100, 200]
    assert list(out.z_panel) == [1.0, -2.0]
    assert sub.tolist() == [[0.0, 1.0], [4.0, 5.0]]


def test_plink_command_names_the_region():
    locus = pd.Series({"chrom": "7", "start": 10, "end": 99})
    cmd = ld.plink_command("panel", locus, "out/locus_1")
    assert cmd[cmd.index("--chr") + 1] == "7"
    assert cmd[cmd.index("--to-bp") + 1] == "99"


def test_ukb_window_is_read_symmetrised_and_flipped(tmp_path):
    from scipy import sparse

    full = np.array([[1.0, 0.5, 0.2], [0.5, 1.0, -0.3], [0.2, -0.3, 1.0]], dtype=np.float32)
    upper = np.triu(full)
    np.fill_diagonal(upper, 0.5)
    prefix = str(tmp_path / "chr1_1_3000001")
    sparse.save_npz(prefix + ".npz", sparse.coo_matrix(upper))
    pd.DataFrame({"rsid": list("abc"), "chromosome": 1, "position": [100, 200, 300],
                  "allele1": ["A", "C", "G"], "allele2": ["G", "T", "A"]}).to_csv(
        prefix + ".gz", sep=" ", index=False)
    locus = pd.DataFrame({"chrom": "1", "pos": [100, 300, 999], "ref": ["G", "G", "A"],
                          "alt": ["A", "A", "C"], "z": [2.0, 3.0, 4.0]})
    out, r = ld.align_to_ukb(locus, *ld.read_ukb_window(prefix))
    assert list(out.pos) == [100, 300]
    assert list(out.z_panel) == [2.0, -3.0]
    assert np.allclose(r, [[1.0, 0.2], [0.2, 1.0]])


def test_a_cached_ukb_window_is_not_downloaded_again(tmp_path):
    locus = pd.Series({"chrom": "1", "start": 1, "end": 3_000_001})
    for ext in (".gz", ".npz"):
        (tmp_path / f"chr1_1_3000001{ext}").write_bytes(b"")
    assert ld.fetch_ukb_window(tmp_path, locus, url="http://unreachable.invalid") == str(tmp_path / "chr1_1_3000001")


def test_a_region_gets_the_ukb_window_it_sits_nearest_the_middle_of():
    assert ld.ukb_window(25_342_606, 25_408_838) == (24_000_001, 27_000_001)
    assert ld.ukb_window(1_000_001, 4_000_001) == (1_000_001, 4_000_001)
    assert ld.ukb_window(100_000, 200_000) == (1, 3_000_001)
    assert ld.ukb_window(1_500_000, 5_500_000) is None


def test_a_position_the_panel_lists_in_both_allele_orders_is_left_out():
    panel = pd.DataFrame({"chrom": "1", "pos": [100, 100, 200], "a1": ["TAGA", "T", "G"], "a2": ["T", "TAGA", "A"]})
    locus = pd.DataFrame({"chrom": "1", "pos": [100, 200], "ref": ["T", "A"], "alt": ["TAGA", "G"], "z": [5.0, 1.0]})
    out, idx = ld.match_panel(locus, panel)
    assert list(out.pos) == [200] and list(idx) == [2]


def test_two_variants_that_match_one_panel_row_are_both_left_out():
    panel = pd.DataFrame({"chrom": "1", "pos": [100, 200], "a1": ["G", "C"], "a2": ["A", "T"]})
    locus = pd.DataFrame({"chrom": "1", "pos": [100, 100, 200], "ref": ["A", "G", "T"], "alt": ["G", "A", "C"],
                          "z": [5.0, -5.0, 1.0]})
    out, idx = ld.match_panel(locus, panel)
    assert list(out.pos) == [200] and list(idx) == [1]


def test_a_plink_pair_with_no_shared_samples_counts_as_uncorrelated():
    bim = pd.DataFrame({"chrom": "1", "snp": list("ab"), "cm": 0, "pos": [100, 200], "a1": "G", "a2": "A"})
    locus = pd.DataFrame({"chrom": "1", "pos": [100, 200], "ref": "A", "alt": "G", "z": [1.0, 2.0]})
    _, r = ld.align_to_panel(locus, bim, np.array([[1.0, np.nan], [np.nan, 1.0]]))
    assert r.tolist() == [[1.0, 0.0], [0.0, 1.0]]


def test_the_most_central_window_comes_first_and_the_others_follow():
    assert ld.ukb_windows(25_342_606, 25_408_838) == [(24_000_001, 27_000_001), (23_000_001, 26_000_001),
                                                      (25_000_001, 28_000_001)]
    assert ld.ukb_windows(1_500_000, 5_500_000) == []


def test_a_window_the_server_lacks_is_replaced_by_the_next_and_a_refusal_stops_the_run(tmp_path, monkeypatch):
    import urllib.error

    def fake(url, path):
        name = url.rsplit("/", 1)[1]
        if name.startswith("chr1_24000001"):
            raise urllib.error.HTTPError(url, 404, "missing", None, None)
        if name.startswith("chr2_"):
            raise urllib.error.HTTPError(url, 403, "forbidden", None, None)
        Path(path).write_bytes(b"x")

    monkeypatch.setattr(ld.urllib.request, "urlretrieve", fake)
    locus = pd.Series({"chrom": "1", "start": 25_342_606, "end": 25_408_838})
    assert ld.fetch_ukb_window(tmp_path, locus, url="http://ld") == str(tmp_path / "chr1_23000001_26000001")
    assert sorted(p.name for p in tmp_path.iterdir()) == ["chr1_23000001_26000001.gz", "chr1_23000001_26000001.npz"]
    with pytest.raises(urllib.error.HTTPError):
        ld.fetch_ukb_window(tmp_path, locus.replace("1", "2"), url="http://ld")


def test_a_download_is_readable_by_others_and_old_partial_files_are_cleared(tmp_path, monkeypatch):
    import os
    import time

    monkeypatch.setattr(ld.urllib.request, "urlretrieve", lambda url, path: Path(path).write_bytes(b"x"))
    stale, fresh = tmp_path / "w.npz.1.part", tmp_path / "w.npz.2.part"
    stale.touch()
    fresh.touch()
    os.utime(stale, (time.time() - 2 * 86_400,) * 2)
    old = os.umask(0o022)
    try:
        assert ld.download("http://ld/w.npz", tmp_path / "w.npz")
    finally:
        os.umask(old)
    assert (tmp_path / "w.npz").stat().st_mode & 0o777 == 0o644
    assert not stale.exists() and fresh.exists()


def test_a_listed_locus_starting_at_zero_gets_the_first_window():
    assert ld.ukb_windows(0, 200_000) == [(1, 3_000_001)]
