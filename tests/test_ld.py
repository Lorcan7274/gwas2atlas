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
