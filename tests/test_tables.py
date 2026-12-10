import pandas as pd
import yaml

from gwas2atlas import run, tables


def finemapped():
    return pd.DataFrame({
        "chrom": ["1", "1", "1", "2"], "pos": [100, 200, 900_000, 50],
        "ref": ["A", "C", "G", "T"], "alt": ["G", "T", "A", "C"],
        "z": [6.0, 5.5, 7.0, -8.0], "pip": [0.7, 0.0005, 0.9, 0.4],
        "cs": [1, 1, 1, None], "locus_id": [1, 1, 2, 3],
    })


def test_assignments_keep_credible_set_members_above_the_floor():
    _, a = tables.build_assignments(finemapped(), "S1", "Trait")
    assert list(a.columns) == tables.ASSIGNMENT_COLUMNS
    assert list(a.GenomicLocus) == ["chr1:100:A:G", "chr1:900000:G:A"]
    assert list(a.studyLocusId) == ["S1_1_1", "S1_2_1"]
    assert (a.study_n_sets == 2).all()


def test_variant_table_matches_the_layout_the_atlas_reads():
    kept, _ = tables.build_assignments(finemapped(), "S1", "Trait")
    v = tables.build_variants(kept)
    assert list(v.columns) == tables.VARIANT_COLUMNS
    assert list(v["credible set"]) == ["clump_1", "clump_2"]
    assert v.VAR_ID[0] == "1:100_A_G" and v.A1[0] == "G" and v.trait[0] == "ALL"


def test_unscored_lists_only_new_variants(tmp_path):
    kept, _ = tables.build_assignments(finemapped(), "S1", "Trait")
    v = tables.build_variants(kept)
    scored = tmp_path / "scored.txt"
    v.iloc[[0]].to_csv(scored, sep="\t", index=False)
    assert list(tables.unscored(v, scored).GenomicLocus) == ["chr1:900000:G:A"]


def test_the_command_runs_end_to_end_without_ld(tmp_path, toy_sumstats):
    src = tmp_path / "sumstats.tsv"
    toy_sumstats.drop(columns=["z", "n"]).to_csv(src, sep="\t", index=False)
    cfg = {
        "study_id": "TOY", "trait": "Toy trait", "out_dir": str(tmp_path / "out"),
        "allow_unverified_alleles": True, "finemap": {"method": "abf"},
        "sumstats": {"path": str(src), "n": 100_000,
                     "columns": {k: k for k in ["chrom", "pos", "ref", "alt", "beta", "se"]}},
    }
    path = tmp_path / "toy.yaml"
    path.write_text(yaml.safe_dump(cfg))
    run.main([str(path)])
    a = pd.read_parquet(tmp_path / "out" / "TOY_assignments.parquet")
    v = pd.read_csv(tmp_path / "out" / "TOY_variants_GR38.txt", sep="\t")
    assert a.studyLocusId.nunique() == 2
    assert set(a.GenomicLocus) == set(v.GenomicLocus)
    assert a.groupby("studyLocusId").pip.sum().between(0.9, 1.0 + 1e-9).all()


def test_after_commands_get_the_output_paths(tmp_path):
    from gwas2atlas import run

    cfg = {"study_id": "S", "after": ["echo {variants} {assignments} > " + str(tmp_path / "seen.txt")]}
    run.stage_after(cfg, tmp_path)
    seen = (tmp_path / "seen.txt").read_text().split()
    assert seen == [str(tmp_path / "S_variants_GR38.txt"), str(tmp_path / "S_assignments.parquet")]
