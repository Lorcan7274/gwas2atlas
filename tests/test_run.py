from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest
import yaml

from gwas2atlas import run, susie

COLUMNS = {"chrom": "chrom", "pos": "pos", "ref": "ref", "alt": "alt", "beta": "beta", "se": "se"}


def write(tmp_path, toy_sumstats, extra=""):
    toy_sumstats.to_csv(tmp_path / "gwas.tsv", sep="\t", index=False)
    cfg = {"study_id": "T", "trait": "toy", "out_dir": str(tmp_path / "out"), "allow_unverified_alleles": True,
           "sumstats": {"path": str(tmp_path / "gwas.tsv"), "n": 100_000, "columns": COLUMNS},
           "finemap": {"method": "abf"}}
    (tmp_path / "cfg.yaml").write_text(yaml.safe_dump(cfg) + extra)
    return str(tmp_path / "cfg.yaml")


def assignments(tmp_path):
    return pd.read_parquet(tmp_path / "out" / "T_assignments.parquet")


def edit(path, **finemap):
    cfg = yaml.safe_load(open(path))
    cfg["finemap"].update(finemap)
    open(path, "w").write(yaml.safe_dump(cfg))


def test_a_rerun_reuses_fits_only_while_settings_and_input_stay_the_same(tmp_path, toy_sumstats, capsys):
    cfg = write(tmp_path, toy_sumstats)
    run.main([cfg])
    first = assignments(tmp_path)
    run.main([cfg])
    assert "2 of them reused" in capsys.readouterr().out
    edit(cfg, coverage=0.99999)
    run.main([cfg])
    assert "0 of them reused" in capsys.readouterr().out
    assert len(assignments(tmp_path)) > len(first)
    toy_sumstats.assign(beta=lambda d: d.beta * 0.5).to_csv(tmp_path / "gwas.tsv", sep="\t", index=False)
    run.main([cfg])
    assert "rebuilding it" in capsys.readouterr().out


def test_settings_written_as_text_or_as_a_single_string_are_understood(tmp_path, toy_sumstats):
    cfg = write(tmp_path, toy_sumstats, "loci:\n  p_threshold: 5e-8\npip_min: null\nafter: touch {out_dir}/done\n")
    assert isinstance(yaml.safe_load(open(cfg))["loci"]["p_threshold"], str)
    edit(cfg, coverage=0.99999)
    run.main([cfg])
    assert (tmp_path / "out" / "done").exists()
    assert (assignments(tmp_path).pip < 0.001).any()


def test_abf_takes_its_regions_from_the_significant_clusters_even_with_ld_ukb(tmp_path, toy_sumstats):
    cfg = write(tmp_path, toy_sumstats)
    edit(cfg, ld="ukb", ld_dir=str(tmp_path / "ld"), ld_build="hg38")
    run.main([cfg])
    assert list(pd.read_csv(tmp_path / "out" / "loci.tsv", sep="\t").locus_id) == [1, 2]


def test_a_run_that_fine_maps_nothing_stops_with_a_message(tmp_path, toy_sumstats, capsys):
    (tmp_path / "loci.tsv").write_text("locus_id\tchrom\tstart\tend\nempty\t5\t1\t1000\n")
    cfg = write(tmp_path, toy_sumstats, f"loci:\n  file: {tmp_path / 'loci.tsv'}\n")
    with pytest.raises(SystemExit, match="no region could be fine-mapped"):
        run.main([cfg])
    assert "locus empty: no variants in the summary statistics, skipped" in capsys.readouterr().out


def test_a_missing_file_or_an_unfillable_after_command_stops_the_run_before_any_work(tmp_path, toy_sumstats):
    cfg = write(tmp_path, toy_sumstats, "output_chain: /no/such/chain.gz\n")
    edit(cfg, ld_build="hg19")
    with pytest.raises(SystemExit, match="/no/such/chain.gz"):
        run.main([cfg])
    cfg = write(tmp_path, toy_sumstats, "after: ['echo {done}']\n")
    with pytest.raises(SystemExit, match="cannot be filled in"):
        run.main([cfg])
    assert not (tmp_path / "out").exists()


def test_an_output_chain_with_abf_or_a_plink_panel_needs_the_build_spelled_out(tmp_path, toy_sumstats):
    chain = tmp_path / "c.gz"
    chain.touch()
    cfg = write(tmp_path, toy_sumstats, f"output_chain: {chain}\n")
    with pytest.raises(SystemExit, match="Set finemap.ld_build"):
        run.main([cfg])
    assert run.ld_build({"finemap": {"method": "abf"}, "output_chain": "c.gz"}) == "hg38"
    assert run.ld_build({"finemap": {"method": "susie", "ld": "ukb"}, "output_chain": "c.gz"}) == "hg19"


def test_after_commands_may_use_path_attributes(tmp_path, toy_sumstats):
    cfg = write(tmp_path, toy_sumstats, "after: ['touch {out_dir}/{variants.name}.seen']\n")
    run.main([cfg])
    assert (tmp_path / "out" / "T_variants_GR38.txt.seen").exists()


def test_priors_left_empty_mean_no_priors(tmp_path, toy_sumstats):
    cfg = write(tmp_path, toy_sumstats)
    edit(cfg, priors=None)
    run.main([cfg])
    assert len(assignments(tmp_path))


def test_a_locus_where_susie_stops_is_left_out_and_the_run_goes_on(tmp_path, monkeypatch, capsys):
    def fit(cfg, work, locus, g):
        if locus.locus_id == "bad":
            raise susie.FitError("Error in susie: residual variance is negative")
        return g.assign(pip=1.0, cs=1.0, ld_mismatch=0.01, converged=True)

    monkeypatch.setattr(run, "finemap_locus", fit)
    df = pd.DataFrame({"chrom": "1", "pos": [100, 5_000], "ref": "A", "alt": "G", "z": 6.0})
    table = pd.DataFrame({"locus_id": ["bad", "good"], "chrom": "1", "start": [1, 4_000], "end": [1_000, 6_000]})
    out = run.stage_finemap({"finemap": {}}, tmp_path, table, df, "key")
    assert list(out.pos) == [5_000]
    assert "locus bad left out: SuSiE stopped: Error in susie: residual variance is negative" in capsys.readouterr().out


def fake_fits(monkeypatch, **columns):
    def fit(cfg, work, locus, g):
        return g.assign(pip=1.0, cs=1.0, **columns[locus.locus_id])

    monkeypatch.setattr(run, "finemap_locus", fit)
    df = pd.DataFrame({"chrom": "1", "pos": [100, 5_000], "ref": "A", "alt": "G", "z": 6.0})
    table = pd.DataFrame({"locus_id": ["a", "b"], "chrom": "1", "start": [1, 4_000], "end": [1_000, 6_000]})
    return table, df


def test_a_rerun_counts_only_the_reused_loci_it_keeps_and_names_unconverged_ones_again(tmp_path, monkeypatch, capsys):
    table, df = fake_fits(monkeypatch, a={"ld_mismatch": 0.9, "converged": True},
                          b={"ld_mismatch": 0.01, "converged": False})
    for _ in range(2):
        run.stage_finemap({"finemap": {}}, tmp_path, table, df, "key")
    out = capsys.readouterr().out
    assert out.count("locus b: SuSiE did not converge") == 2
    assert "1 loci fine-mapped, 1 of them reused" in out and "2 of them reused" not in out


def test_a_fit_cut_off_before_its_key_is_written_is_never_reused(tmp_path, monkeypatch, capsys):
    table, df = fake_fits(monkeypatch, a={"ld_mismatch": 0.01, "converged": True},
                          b={"ld_mismatch": 0.01, "converged": True})
    run.stage_finemap({"finemap": {}}, tmp_path, table, df, "key")
    write_text = Path.write_text

    def cut_off(self, text):
        if self.suffix == ".key":
            raise KeyboardInterrupt
        return write_text(self, text)

    monkeypatch.setattr(Path, "write_text", cut_off)
    with pytest.raises(KeyboardInterrupt):
        run.stage_finemap({"finemap": {"coverage": 0.5}}, tmp_path, table, df, "key")
    monkeypatch.setattr(Path, "write_text", write_text)
    capsys.readouterr()
    run.stage_finemap({"finemap": {}}, tmp_path, table, df, "key")
    assert "1 of them reused" in capsys.readouterr().out


def test_the_log_says_which_region_is_running_and_how_long_is_left(tmp_path, toy_sumstats, capsys):
    run.main([write(tmp_path, toy_sumstats)])
    out = capsys.readouterr().out
    assert "region 1 of 2 (locus 1), 0 s elapsed" in out and "region 2 of 2 (locus 2)" in out and "left" in out
    assert [run.duration(x) for x in (42, 754, 3900)] == ["42 s", "13 min", "1 h 05 min"]


def susie_config(tmp_path, toy_sumstats, **finemap):
    cfg = write(tmp_path, toy_sumstats)
    # ld_url names a folder with no LD, so a run these tests fail to stop cannot download any
    edit(cfg, method="susie", ld="ukb", ld_dir=str(tmp_path / "ld"), ld_url=f"file://{tmp_path}/no_ld", ld_build="hg38",
         **finemap)
    return cfg


@pytest.mark.parametrize("finemap, named", [
    ({"engine": "rscript"}, "finemap.engine"),
    ({"engine": "torch", "rscript": "/usr/bin/Rscript"}, "finemap.rscript is set, but finemap.engine is torch"),
    ({"rscript": "/usr/bin/Rscript", "device": "cpu"}, "finemap.device only applies to susie-torch, but finemap.rscript"),
    ({"engine": "susier", "device": "cpu"}, "finemap.device only applies to susie-torch"),
    ({"engine": "susier", "device": "cpu", "dtype": "float32"}, "finemap.device and finemap.dtype only apply to"),
    ({"dtype": "float16"}, "finemap.dtype"),
    ({"max_causal": 0}, "finemap.max_causal"),
    ({"max_causal": 2.5}, "finemap.max_causal"),
    ({"coverage": 95}, "finemap.coverage"),
    ({"coverage": 0}, "finemap.coverage"),
    ({"estimate_residual_variance": "false"}, "finemap.estimate_residual_variance"),
])
def test_susie_settings_that_cannot_take_effect_stop_the_run_before_any_work(tmp_path, toy_sumstats, finemap, named):
    with pytest.raises(SystemExit, match=named):
        run.main([susie_config(tmp_path, toy_sumstats, **finemap)])
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("finemap, named", [
    ({"device": "warp9"}, "finemap.device 'warp9'"),
    ({"device": "mps"}, "finemap.device 'mps'"),
    ({"device": 0}, "finemap.device 0"),
    ({"engine": "susier", "rscript": "no-such-rscript"}, "no-such-rscript cannot be run"),
    ({"rscript": "no-such-rscript"}, "no-such-rscript cannot be run"),
])
def test_an_engine_that_cannot_fit_stops_the_run_before_the_summary_statistics_are_read(tmp_path, toy_sumstats, finemap,
                                                                                        named):
    with pytest.raises(SystemExit, match=named):
        run.main([susie_config(tmp_path, toy_sumstats, **finemap)])
    assert not (tmp_path / "out" / "sumstats.parquet").exists()


def test_the_engine_is_susie_torch_unless_the_config_asks_for_susier_or_names_an_rscript():
    asked = ({}, {"rscript": "Rscript"}, {"engine": "susier"}, {"engine": "torch", "rscript": "Rscript"})
    assert [run.engine({"finemap": f}) for f in asked] == ["torch", "susier", "susier", "torch"]


def test_a_fit_is_keyed_by_its_precision_and_the_tool_that_made_it_but_not_by_its_device():
    locus = SimpleNamespace(chrom="1", start=1, end=1000)

    def key(tool="susie-torch 0.1.0", **finemap):
        return run.locus_key({"finemap": finemap}, "data", locus, tool)

    assert key() == key(device="cuda") == key(engine="torch")
    assert len({key(), key(dtype="float32"), key("susie-torch 0.1.0 at b7d41605110e")}) == 3
