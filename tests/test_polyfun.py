import pandas as pd
import pytest
import yaml

from gwas2atlas import polyfun, run

HEADER = "CHR\tSNP\tBP\tA1\tA2\tSNPVAR\tMAF\tN\tZ\tP\tPIP\tBETA_MEAN\tBETA_SD\tCREDIBLE_SET\n"
ROWS = [
    "22\trs1\t100\tC\tA\t1e-8\t0.1\t1000\t6.0\t1e-9\t0.9\t0\t0\tchr22:1-3000001:1\n",
    "22\trs2\t200\tT\tC\t1e-8\t0.1\t1000\t5.0\t1e-7\t0.08\t0\t0\tchr22:1-3000001:1\n",
    "22\trs3\t300\tG\tA\t1e-8\t0.1\t1000\t0.5\t0.6\t0.0001\t0\t0\tchr22:1-3000001:0\n",
    "22\trs4\t400\tG\tA\t1e-8\t0.1\t1000\t-7.0\t1e-12\t0.99\t0\t0\tchr22:1000001-4000001:2\n",
    "22\trs5\t500\tGT\tG\t1e-8\t0.1\t1000\t-6.5\t1e-10\t0.01\t0\t0\tchr22:1000001-4000001:2\n",
]


def write_results(tmp_path):
    path = tmp_path / "trait.22.txt.gz"
    pd.read_csv(pd.io.common.StringIO(HEADER + "".join(ROWS)), sep="\t").to_csv(path, sep="\t", index=False)
    return path


def test_results_keep_credible_set_members_with_a1_as_the_effect_allele(tmp_path):
    out = polyfun.read_results([write_results(tmp_path)])
    out = out[out.cs.notna()].reset_index(drop=True)
    assert list(out.pos) == [100, 200, 400, 500]
    assert (out.alt[0], out.ref[0], out.z[0]) == ("C", "A", 6.0)
    assert list(out.locus_id) == ["chr22_1_3000001"] * 2 + ["chr22_1000001_4000001"] * 2
    assert list(out.cs) == [1, 1, 2, 2]


def test_single_locus_files_are_told_apart_by_file_name(tmp_path):
    paths = []
    for name in ("locusA.txt.gz", "locusB.txt.gz"):
        rows = "".join(r.rsplit("\t", 1)[0] + "\t1\n" for r in ROWS[:1])
        pd.read_csv(pd.io.common.StringIO(HEADER + rows), sep="\t").to_csv(tmp_path / name, sep="\t", index=False)
        paths.append(tmp_path / name)
    assert list(polyfun.read_results(paths).locus_id) == ["locusA", "locusB"]


def test_priors_are_matched_on_position_and_either_allele_order():
    g = pd.DataFrame({"chrom": "1", "pos": [10, 20, 30], "ref": ["A", "C", "G"], "alt": ["G", "T", "A"]})
    priors = pd.DataFrame({"chrom": "1", "pos": [10, 20, 30], "p1": ["A", "T", "C"], "p2": ["G", "C", "T"],
                           "prior": [1e-6, 2e-6, 3e-6]})
    out = polyfun.attach_priors(g, priors)
    assert list(out.pos) == [10, 20] and list(out.prior) == [1e-6, 2e-6]


def test_polyfun_results_become_atlas_tables_without_the_indel(tmp_path):
    cfg = {
        "study_id": "PF", "trait": "Trait", "out_dir": str(tmp_path / "out"),
        "allow_unverified_alleles": True,
        "finemap": {"method": "polyfun", "results": [str(write_results(tmp_path))], "ld_build": "hg38"},
    }
    (tmp_path / "cfg.yaml").write_text(yaml.safe_dump(cfg))
    run.main([str(tmp_path / "cfg.yaml")])
    a = pd.read_parquet(tmp_path / "out" / "PF_assignments.parquet")
    assert list(a.GenomicLocus) == ["chr22:100:A:C", "chr22:200:C:T", "chr22:400:A:G"]
    assert list(a.studyLocusId) == ["PF_chr22_1_3000001_1", "PF_chr22_1_3000001_1", "PF_chr22_1000001_4000001_2"]


def test_precomputed_priors_are_raised_to_a_hundredth_of_the_largest_in_any_file(tmp_path):
    paths = (str(tmp_path / "snpvar_meta.chr1_7.parquet"), str(tmp_path / "snpvar_meta.chr8_22.parquet"))
    pd.DataFrame({"CHR": 1, "BP": [10, 20, 30], "SNP": "rs", "A1": "A", "A2": "G",
                  "snpvar_bin": [2e-6, 0.0, 5e-9]}).to_parquet(paths[0])
    pd.DataFrame({"CHR": 8, "BP": [10], "SNP": "rs", "A1": "A", "A2": "G", "snpvar_bin": [1e-5]}).to_parquet(paths[1])
    out = polyfun.read_priors(paths, "1")
    assert list(out.pos) == [10, 20, 30] and list(out.prior) == pytest.approx([2e-6, 1e-7, 1e-7])


def test_an_indel_the_prior_files_list_in_both_allele_orders_gets_no_prior():
    g = pd.DataFrame({"chrom": "1", "pos": [10, 20], "ref": ["T", "A"], "alt": ["TAGA", "G"]})
    priors = pd.DataFrame({"chrom": "1", "pos": [10, 10, 20, 20], "p1": ["T", "TAGA", "G", "G"],
                           "p2": ["TAGA", "T", "A", "A"], "prior": [1e-6, 2e-6, 3e-6, 3e-6]})
    out = polyfun.attach_priors(g, priors)
    assert list(out.pos) == [20] and list(out.prior) == [3e-6]


def window_file(tmp_path, name, rows):
    path = tmp_path / name
    head = "CHR\tSNP\tBP\tA1\tA2\tSNPVAR\tZ\tPIP\tDISTANCE_FROM_CENTER\tCREDIBLE_SET\n"
    path.write_text(head + "".join("\t".join(map(str, r)) + "\n" for r in rows))
    return str(path)


def polyfun_config(tmp_path, paths):
    cfg = {"study_id": "PF", "trait": "Trait", "out_dir": str(tmp_path / "out"), "allow_unverified_alleles": True,
           "finemap": {"method": "polyfun", "results": paths, "ld_build": "hg38"}}
    (tmp_path / "cfg.yaml").write_text(yaml.safe_dump(cfg))
    run.main([str(tmp_path / "cfg.yaml")])
    return pd.read_parquet(tmp_path / "out" / "PF_assignments.parquet")


def test_overlapping_window_files_give_each_credible_set_once(tmp_path):
    left = window_file(tmp_path, "w.chr22.1_3000001.txt",
                       [(22, "rs1", 1_400_000, "C", "A", "", 6.0, 0.6, 100_000, 1),
                        (22, "rs2", 1_410_000, "C", "A", "", 5.5, 0.38, 90_000, 1)])
    right = window_file(tmp_path, "w.chr22.1000001_4000001.txt",
                        [(22, "rs1", 1_400_000, "C", "A", "", 6.0, 0.55, 1_100_000, 1),
                         (22, "rs2", 1_410_000, "C", "A", "", 5.5, 0.43, 1_090_000, 1)])
    a = polyfun_config(tmp_path, [left, right, left])
    assert len(a) == 2 and a.studyLocusId.nunique() == 1 and list(a.pip) == [0.6, 0.38]


def test_overlapping_files_without_window_distances_are_refused(tmp_path):
    rows = [(22, "rs1", 100, "C", "A", "", 6.0, 0.9, "", 1)]
    paths = [window_file(tmp_path, f"locus{i}.txt", rows) for i in (1, 2)]
    with pytest.raises(SystemExit, match="DISTANCE_FROM_CENTER"):
        polyfun_config(tmp_path, paths)


def test_finemap_results_without_z_are_refused(tmp_path):
    path = tmp_path / "finemap.txt"
    path.write_text("CHR\tSNP\tBP\tA1\tA2\tPIP\tBETA_MEAN\tBETA_SD\tCREDIBLE_SET\n22\trs1\t100\tC\tA\t0.9\t0.1\t0.01\t1\n")
    with pytest.raises(ValueError, match="no Z column"):
        polyfun.read_results([str(path)])


def test_files_with_one_name_in_two_folders_stay_apart(tmp_path):
    paths = []
    for folder in ("a", "b"):
        (tmp_path / folder).mkdir()
        paths.append(window_file(tmp_path / folder, "locus.txt", [(22, "rs1", 100, "C", "A", "", 6.0, 0.9, "", 1)]))
    assert polyfun.read_results(paths).locus_id.nunique() == 2


def test_results_separated_by_spaces_are_read(tmp_path):
    path = tmp_path / "spaces.txt"
    path.write_text((HEADER + ROWS[0]).replace("\t", " "))
    assert list(polyfun.read_results([str(path)]).pip) == [0.9]
