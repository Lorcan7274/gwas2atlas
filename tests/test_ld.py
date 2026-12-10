import numpy as np
import pandas as pd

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
