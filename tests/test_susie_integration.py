import json
import re
import shutil
import subprocess
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import yaml

from gwas2atlas import run, susie

PLINK = shutil.which("plink") or shutil.which("plink1.9")
HAS_SUSIE = bool(shutil.which("Rscript")) and subprocess.run(
    ["Rscript", "-e", "library(susieR)"], capture_output=True).returncode == 0

needs_susie = pytest.mark.skipif(not HAS_SUSIE, reason="needs R with susieR")
needs_plink = pytest.mark.skipif(not PLINK, reason="needs plink 1.9")


@pytest.fixture(params=["torch", pytest.param("susier", marks=needs_susie)])
def engine(request):
    return request.param


N_PANEL, N_SNPS, N_GWAS = 400, 120, 50_000
CAUSAL = [30, 90]
COLUMNS = {"chrom": "CHR", "pos": "BP", "ref": "REF", "alt": "ALT", "beta": "BETA", "se": "SE"}


def simulate(rng):
    latent = rng.normal(size=(2 * N_PANEL, N_SNPS))
    for j in range(1, N_SNPS):
        rho = 0.0 if j == 60 else 0.9
        latent[:, j] = rho * latent[:, j - 1] + np.sqrt(1 - rho ** 2) * latent[:, j]
    haps = (latent > 0).astype(int)
    r = np.corrcoef((haps[:N_PANEL] + haps[N_PANEL:]).T)
    effect = np.zeros(N_SNPS)
    effect[CAUSAL] = [0.05, -0.05]
    z = rng.multivariate_normal(np.sqrt(N_GWAS) * r @ effect, r + 1e-6 * np.eye(N_SNPS))
    return haps, r, z


def write_gwas(tmp_path, pos, z):
    se = np.full(N_SNPS, 1 / np.sqrt(N_GWAS))
    df = pd.DataFrame({"CHR": 1, "BP": pos, "REF": "A", "ALT": "C", "BETA": z * se, "SE": se})
    swap = np.arange(N_SNPS) % 3 == 0
    df.loc[swap, ["REF", "ALT"]] = ["C", "A"]
    df.loc[swap, "BETA"] *= -1
    df.to_csv(tmp_path / "gwas.tsv", sep="\t", index=False)
    return swap


def run_config(tmp_path, finemap, **extra):
    cfg = {
        "study_id": "SIM", "trait": "simulated", "out_dir": str(tmp_path / "out"),
        "allow_unverified_alleles": True,
        "sumstats": {"path": str(tmp_path / "gwas.tsv"), "n": N_GWAS, "columns": COLUMNS},
        "finemap": finemap, **extra,
    }
    (tmp_path / "cfg.yaml").write_text(yaml.safe_dump(cfg))
    run.main([str(tmp_path / "cfg.yaml")])
    return pd.read_parquet(tmp_path / "out" / "SIM_assignments.parquet")


def fit(engine, tmp_path, z, r, n, **settings):
    if engine == "susier":
        return susie.run_susie(z, r, n, str(tmp_path / "x"), **settings)
    return susie.fit_torch(z, r, n, **settings)


def causal_loci(pos, swap):
    return {f"chr1:{pos[j]}:{'C' if swap[j] else 'A'}:{'A' if swap[j] else 'C'}" for j in CAUSAL}


def write_panel(tmp_path, haps, pos):
    with open(tmp_path / "panel.ped", "w") as fh:
        for i in range(N_PANEL):
            alleles = " ".join("AC"[h1] + " " + "AC"[h2] for h1, h2 in zip(haps[i], haps[N_PANEL + i]))
            fh.write(f"s{i} s{i} 0 0 0 -9 {alleles}\n")
    ids = [f"v{j}" for j in range(N_SNPS)]
    pd.DataFrame({"c": 1, "id": ids, "cm": 0, "pos": pos}).to_csv(
        tmp_path / "panel.map", sep=" ", header=False, index=False)
    # --a1-allele pins C as the counted allele so the test knows the panel's orientation
    pd.DataFrame({"id": ids, "a": "C"}).to_csv(tmp_path / "a1.txt", sep=" ", header=False, index=False)
    subprocess.run([PLINK, "--file", str(tmp_path / "panel"), "--a1-allele", str(tmp_path / "a1.txt"),
                    "--make-bed", "--out", str(tmp_path / "panel")], check=True, capture_output=True)


@needs_plink
def test_susie_recovers_two_signals_through_swapped_alleles(tmp_path, engine):
    rng = np.random.default_rng(7)
    haps, _, z = simulate(rng)
    pos = 1_000_000 + 1_000 * np.arange(N_SNPS)
    write_panel(tmp_path, haps, pos)
    swap = write_gwas(tmp_path, pos, z)

    a = run_config(tmp_path, {"method": "susie", "engine": engine, "ld_bfile": str(tmp_path / "panel"), "plink": PLINK})
    assert a.studyLocusId.nunique() == 2
    assert causal_loci(pos, swap) <= set(a.GenomicLocus)
    assert (a.sort_values("pip").groupby("studyLocusId").tail(1).pip > 0.3).all()


@needs_plink
def test_a_locus_with_no_panel_variants_is_skipped(tmp_path):
    haps, _, _ = simulate(np.random.default_rng(7))
    write_panel(tmp_path, haps, 1_000_000 + 1_000 * np.arange(N_SNPS))
    empty = SimpleNamespace(locus_id=1, chrom="1", start=5_000_000, end=5_100_000)
    config = {"ld_bfile": str(tmp_path / "panel"), "plink": PLINK}
    assert run.load_ld(config, str(tmp_path / "empty"), empty, None) == (None, None)


def write_ukb_windows(tmp_path, pos, r):
    from scipy import sparse

    upper = np.triu(r).astype(np.float32)
    np.fill_diagonal(upper, 0.5)
    snps = pd.DataFrame({"rsid": [f"v{j}" for j in range(N_SNPS)], "chromosome": 1, "position": pos,
                         "allele1": "A", "allele2": "C"})
    for start in (1, 1_000_001, 2_000_001):
        prefix = str(tmp_path / f"chr1_{start}_{start + 3_000_000}")
        sparse.save_npz(prefix + ".npz", sparse.coo_matrix(upper))
        snps.to_csv(prefix + ".gz", sep=" ", index=False)


def test_ukb_windows_give_each_variant_its_most_central_window(tmp_path, engine):
    rng = np.random.default_rng(7)
    _, r, z = simulate(rng)
    # the two LD blocks sit either side of 2,000,001, halfway between the middles of the first two windows
    pos = 1_940_001 + 1_000 * np.arange(N_SNPS)
    write_ukb_windows(tmp_path, pos, r)
    swap = write_gwas(tmp_path, pos, z)

    a = run_config(tmp_path, {"method": "susie", "engine": engine, "ld": "ukb", "ld_dir": str(tmp_path),
                              "ld_build": "hg38"})
    assert not a.GenomicLocus.duplicated().any()
    assert causal_loci(pos, swap) <= set(a.GenomicLocus)
    window = a.studyLocusId.str.replace(r"_\d+$", "", regex=True)
    below = a.GenomicLocus.str.split(":").str[1].astype(int) < 2_000_001
    assert set(window[below]) == {"SIM_chr1_1_3000001"}
    assert set(window[~below]) == {"SIM_chr1_1000001_4000001"}


def test_prior_weights_reach_susie_and_unlisted_variants_are_left_out(tmp_path, engine):
    rng = np.random.default_rng(7)
    _, r, z = simulate(rng)
    pos = 1_000_000 + 1_000 * np.arange(N_SNPS)
    write_ukb_windows(tmp_path, pos, r)
    swap = write_gwas(tmp_path, pos, z)
    priors = pd.DataFrame({"CHR": 1, "BP": pos, "A1": "C", "A2": "A", "SNPVAR": 1e-7})
    priors.loc[CAUSAL, "SNPVAR"] = 1e-5
    priors.drop(index=5).to_csv(tmp_path / "priors.1.tsv", sep="\t", index=False)

    a = run_config(tmp_path, {"method": "susie", "engine": engine, "ld": "ukb", "ld_dir": str(tmp_path),
                              "ld_build": "hg38", "priors": [str(tmp_path / "priors.{chrom}.tsv")]})
    assert causal_loci(pos, swap) <= set(a.GenomicLocus)
    assert a[a.GenomicLocus.isin(causal_loci(pos, swap))].pip.min() > 0.5
    fm = pd.read_parquet(tmp_path / "out" / "finemap" / "locus_chr1_1_3000001.parquet")
    assert pos[5] not in set(fm.pos) and len(fm) == N_SNPS - 1


def test_a_listed_locus_is_fine_mapped_in_the_ukb_window_that_holds_it(tmp_path, engine):
    rng = np.random.default_rng(7)
    _, r, z = simulate(rng)
    pos = 1_000_000 + 1_000 * np.arange(N_SNPS)
    write_ukb_windows(tmp_path, pos, r)
    swap = write_gwas(tmp_path, pos, z)
    # the listed locus stops between the two LD blocks, so only the first signal is inside it
    (tmp_path / "loci.tsv").write_text("locus_id\tchrom\tstart\tend\nL7\t1\t1000000\t1059500\n")

    a = run_config(tmp_path, {"method": "susie", "engine": engine, "ld": "ukb", "ld_dir": str(tmp_path),
                              "ld_build": "hg38"}, loci={"file": str(tmp_path / "loci.tsv")})
    first, second = sorted(causal_loci(pos, swap), key=lambda g: int(g.split(":")[1]))
    assert first in set(a.GenomicLocus) and second not in set(a.GenomicLocus)
    assert set(a.studyLocusId.str.replace(r"_\d+$", "", regex=True)) == {"SIM_L7"}


@needs_susie
@pytest.mark.parametrize("estimate", [False, True])
def test_the_r_script_gives_what_susie_rss_gives(tmp_path, estimate):
    rng = np.random.default_rng(7)
    _, r, z = simulate(rng)
    r = r.astype(np.float32)
    weights = np.linspace(1, 3, N_SNPS)
    pip, cs, s, converged = susie.run_susie(z, r, N_GWAS, str(tmp_path / "x"), prior_weights=weights,
                                            estimate_residual_variance=estimate)
    np.savetxt(tmp_path / "r.txt", r, fmt="%.9g")
    np.savetxt(tmp_path / "w.txt", weights / weights.sum())
    code = f"""
        library(susieR); z <- scan("{tmp_path}/x.z.txt", quiet = TRUE)
        R <- as.matrix(read.table("{tmp_path}/r.txt")); dimnames(R) <- NULL
        f <- susie_rss(z, R, n = {N_GWAS}, L = 10, prior_weights = scan("{tmp_path}/w.txt", quiet = TRUE),
                       scaled_prior_variance = 1e-4, n_purity = length(z),
                       estimate_residual_variance = {str(estimate).upper()})
        cs <- rep(NA, length(z)); for (i in seq_along(f$sets$cs)) cs[f$sets$cs[[i]]] <- i
        write.table(data.frame(pip = f$pip, cs = cs), "{tmp_path}/ref.tsv", sep = "\\t", row.names = FALSE)
        cat(estimate_s_rss(z, R, n = {N_GWAS}), file = "{tmp_path}/ref_s.txt")
    """
    subprocess.run(["Rscript", "-e", code], check=True, capture_output=True)
    ref = pd.read_csv(tmp_path / "ref.tsv", sep="\t")
    assert converged and np.allclose(pip, ref.pip, atol=1e-10)
    assert np.array_equal(pd.Series(cs).fillna(0), ref.cs.fillna(0))
    assert np.isclose(s, float((tmp_path / "ref_s.txt").read_text()), atol=1e-6)


@needs_susie
@pytest.mark.parametrize("engine", ["susier", "torch"])
def test_a_variant_in_two_sets_keeps_the_first(tmp_path, engine):
    load = np.array([0.9, 0.88, 0.95, 0.85, 0.8, 0.7])
    r = np.outer(load, load)
    np.fill_diagonal(r, 1)
    z = np.sqrt(N_GWAS) * r @ np.array([0.03, 0.03, 0, 0, 0, 0])
    _, cs, _, _ = fit(engine, tmp_path, z, r, N_GWAS, max_causal=2, coverage=0.9993)
    np.savetxt(tmp_path / "z.txt", z)
    np.savetxt(tmp_path / "r.txt", r.astype(np.float32), fmt="%.9g")
    code = f"""
        library(susieR); z <- scan("{tmp_path}/z.txt", quiet = TRUE)
        R <- as.matrix(read.table("{tmp_path}/r.txt")); dimnames(R) <- NULL
        sets <- susie_rss(z, R, n = {N_GWAS}, L = 2, coverage = 0.9993, scaled_prior_variance = 1e-4)$sets$cs
        write.table(sapply(sets, function(s) seq_along(z) %in% s) + 0, "{tmp_path}/sets.txt",
                    row.names = FALSE, col.names = FALSE)
    """
    subprocess.run(["Rscript", "-e", code], check=True, capture_output=True)
    member = np.loadtxt(tmp_path / "sets.txt", ndmin=2)
    assert (member.sum(axis=1) > 1).any()
    first = np.where(member.any(axis=1), member.argmax(axis=1) + 1.0, np.nan)
    assert np.array_equal(cs, first, equal_nan=True)


def test_a_large_set_with_one_weakly_correlated_member_is_never_a_credible_set(tmp_path, engine):
    rng = np.random.default_rng(11)
    m = 600
    load = np.full(m, np.sqrt(0.98))
    r = np.outer(load, load)
    np.fill_diagonal(r, 1)
    z = rng.multivariate_normal(np.sqrt(0.98) * 6 * load, r + 1e-9 * np.eye(m))
    weak = int(np.argsort(-z)[19])
    load[weak] = 0.45 / np.sqrt(0.98)
    r = np.outer(load, load)
    np.fill_diagonal(r, 1)
    for _ in range(3):
        _, cs, _, _ = fit(engine, tmp_path, z, r, 100_000)
        assert np.isnan(cs).all()


@needs_susie
def test_a_fit_that_did_not_converge_says_so(tmp_path, monkeypatch):
    script = tmp_path / "fake.R"
    script.write_text('a <- commandArgs(trailingOnly = TRUE); writeLines("NA", paste0(a[6], ".susie.lambda.txt"))\n'
                      'write.table(data.frame(pip = c(0.5, 0.5), cs = NA, converged = FALSE), paste0(a[6], ".susie.tsv"), '
                      'sep = "\\t", quote = FALSE, row.names = FALSE)\n')
    monkeypatch.setattr(susie, "R_SCRIPT", script)
    *_, converged = susie.run_susie(np.ones(2), np.eye(2), 1000, str(tmp_path / "x"))
    assert converged is False
    script.write_text('stop("the estimated residual variance is negative")\n')
    with pytest.raises(susie.FitError, match="residual variance is negative"):
        susie.run_susie(np.ones(2), np.eye(2), 1000, str(tmp_path / "x"))


@needs_susie
def test_susie_errors_keep_their_reason_and_other_r_failures_stop_the_run(tmp_path, monkeypatch):
    with pytest.raises(susie.FitError, match="n must be greater than 1"):
        susie.run_susie(np.array([1.0, 2.0]), np.eye(2), 1, str(tmp_path / "real"))
    script = tmp_path / "fake.R"
    monkeypatch.setattr(susie, "R_SCRIPT", script)
    for body in ("quit(status = 3)", "tools::pskill(Sys.getpid(), 9)"):
        script.write_text(body + "\n")
        with pytest.raises(RuntimeError) as e:
            susie.run_susie(np.ones(2), np.eye(2), 1000, str(tmp_path / "x"))
        assert not isinstance(e.value, susie.FitError)
    # a kill reads as a kill: the status alone sends a reader looking for an R error that is not there
    script.write_text("tools::pskill(Sys.getpid(), 9)\n")
    with pytest.raises(RuntimeError, match="killed by SIGKILL") as e:
        susie.run_susie(np.ones(2), np.eye(2), 1000, str(tmp_path / "x"))
    assert "out of memory" in str(e.value) and "LD matrix" in str(e.value)
    script.write_text("invisible(0)\n")
    with pytest.raises(susie.FitError, match="without writing"):
        susie.run_susie(np.ones(2), np.eye(2), 1000, str(tmp_path / "x"))


@needs_susie
def test_the_susier_version_is_read():
    assert susie.version()[0].isdigit()


def test_an_rscript_that_cannot_be_run_is_named():
    with pytest.raises(RuntimeError, match="no-such-rscript cannot be run.*finemap.rscript"):
        susie.version("no-such-rscript")


def test_susie_torch_finds_both_signals_and_estimates_the_ld_mismatch():
    _, r, z = simulate(np.random.default_rng(7))
    pip, cs, s, converged = susie.fit_torch(z, r, N_GWAS)
    assert converged and 0 <= s < 0.1
    assert sorted(cs[CAUSAL]) == [1, 2] and (pip[CAUSAL] > 0.3).all()
    assert susie.fit_torch(z, r, N_GWAS, check_ld=False)[2] is None


# weak signals are where the starting prior variance decides the PIPs; the fraction is what a median sample size can have
CASES = {"defaults": (1, 2000.6, {}), "one effect": (1, 2000.6, {"max_causal": 1}),
         "coverage": (0.5, 2000.6, {"coverage": 0.99}), "priors": (1, 2000.6, {"prior_weights": np.linspace(1, 30, N_SNPS)}),
         "residual variance": (1, 2000.6, {"estimate_residual_variance": True}),
         "no LD check": (1, 2000.6, {"check_ld": False}), "weak signals": (0.3, N_GWAS, {})}


@needs_susie
@pytest.mark.parametrize("scale, n, settings", CASES.values(), ids=CASES.keys())
def test_susie_torch_gives_what_the_r_script_gives(tmp_path, scale, n, settings):
    _, r, z = simulate(np.random.default_rng(7))
    r_pip, r_cs, r_s, r_converged = susie.run_susie(z * scale, r, n, str(tmp_path / "x"), **settings)
    pip, cs, s, converged = susie.fit_torch(z * scale, r, n, **settings)
    assert np.abs(pip - r_pip).max() < 1e-6
    assert np.array_equal(pd.Series(cs).fillna(0), pd.Series(r_cs).fillna(0))
    assert converged == r_converged
    assert (s is None and r_s is None) if settings.get("check_ld") is False else abs(s - r_s) < 1e-6


def test_a_set_whose_weakest_pair_correlates_at_exactly_a_half_is_kept(tmp_path, engine):
    _, cs, _, _ = fit(engine, tmp_path, np.array([5.0, 5.0]), np.array([[1.0, 0.5], [0.5, 1.0]]), N_GWAS)
    assert list(cs) == [1, 1]


def test_two_indistinguishable_variants_are_weighed_by_their_priors(tmp_path, engine):
    r = np.array([[1.0, 1.0, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    pip, *_ = fit(engine, tmp_path, np.array([6.0, 6.0, 0.0]), r, 10_000, prior_weights=[1, 3, 1], max_causal=1)
    assert pip[1] / pip[0] == pytest.approx(3, rel=1e-9)


def test_susie_torch_fits_the_ld_as_the_r_script_reads_it():
    _, r, z = simulate(np.random.default_rng(7))
    assert (r != r.astype(np.float32)).any()
    assert np.array_equal(susie.fit_torch(z, r, N_GWAS)[0], susie.fit_torch(z, r.astype(np.float32), N_GWAS)[0])


def test_susie_torch_is_given_the_r_scripts_settings_and_the_ones_asked_for(monkeypatch):
    import susie_torch

    real, seen = susie_torch.fit, {}
    monkeypatch.setattr(susie_torch, "fit", lambda z, r, n, **kw: seen.update(kw, n=n) or real(z, r, n, **kw))
    _, r, z = simulate(np.random.default_rng(7))
    susie.fit_torch(z, r, 2000.6, max_causal=3, coverage=0.9, estimate_residual_variance=True, check_ld=False,
                    device="cpu", dtype="float32")
    assert seen == {"n": 2000, "L": 3, "scaled_prior_variance": 1e-4, "prior_weights": None, "coverage": 0.9,
                    "estimate_residual_variance": True, "check_ld": False, "xcorr": "unscaled", "device": "cpu",
                    "dtype": "float32"}
    assert type(seen["n"]) is int


def test_susie_torch_errors_are_fit_errors_that_leave_one_locus_out():
    with pytest.raises(susie.FitError, match="n must be greater than 1"):
        susie.fit_torch(np.array([1.0, 2.0]), np.eye(2), 1)


def test_a_susie_error_that_spans_lines_is_given_as_one(tmp_path, engine):
    r = np.array([[1, 0.99, 0.99], [0.99, 1, -0.99], [0.99, -0.99, 1]])
    with pytest.raises(susie.FitError, match="unreasonably large. This is usually caused by mismatch") as stopped:
        fit(engine, tmp_path, np.array([10.0, 10.0, -10.0]), r, 1000, check_ld=False)
    assert not re.search(r"[\n\t]", str(stopped.value))


def test_a_decomposition_that_fails_leaves_one_locus_out(monkeypatch):
    import susie_torch
    import torch

    def fit(*args, **kwargs):
        raise torch.linalg.LinAlgError("linalg.eigh: The algorithm failed to converge")

    monkeypatch.setattr(susie_torch, "fit", fit)
    with pytest.raises(susie.FitError, match="failed to converge"):
        susie.fit_torch(np.array([1.0, 2.0]), np.eye(2), N_GWAS)


def gpus(monkeypatch, count):
    import torch

    monkeypatch.setattr(torch.cuda, "is_available", lambda: count > 0)
    monkeypatch.setattr(torch.cuda, "device_count", lambda: count)


def a_gpu_where_fits_fail(monkeypatch, error=None):
    """One GPU on which susie-torch stops with the error given, or PyTorch's out-of-memory error; the devices it tried."""
    import susie_torch
    import torch

    real, tried = susie_torch.fit, []

    def fit(*args, device=None, **kwargs):
        tried.append(device)
        if device != "cpu":
            raise error or torch.cuda.OutOfMemoryError("CUDA out of memory. Tried to allocate 2.00 GiB")
        return real(*args, device=device, **kwargs)

    monkeypatch.setattr(susie_torch, "fit", fit)
    gpus(monkeypatch, 1)
    return tried


@pytest.mark.parametrize("error", [
    None, RuntimeError("CUDA error: out of memory"),
    RuntimeError("CUDA error: CUBLAS_STATUS_ALLOC_FAILED when calling `cublasCreate(handle)`"),
], ids=["PyTorch's error", "CUDA's error", "cuBLAS's error"])
def test_susie_torch_refits_on_the_cpu_when_the_gpu_runs_out_of_memory(monkeypatch, error):
    _, r, z = simulate(np.random.default_rng(7))
    expected, notes = susie.fit_torch(z, r, N_GWAS, device="cpu")[0], []
    tried = a_gpu_where_fits_fail(monkeypatch, error)
    pip, *_ = susie.fit_torch(z, r, N_GWAS, say=notes.append)
    assert tried == ["cuda", "cpu"] and np.array_equal(pip, expected)
    assert len(notes) == 1 and "GPU ran out of memory" in notes[0] and "CPU" in notes[0]


def test_a_gpu_failure_that_is_not_about_memory_stops_the_run(monkeypatch):
    tried = a_gpu_where_fits_fail(monkeypatch, RuntimeError("CUDA error: device-side assert triggered"))
    with pytest.raises(RuntimeError, match="device-side assert"):
        susie.fit_torch(np.array([1.0, 2.0]), np.eye(2), N_GWAS)
    assert tried == ["cuda"]


def test_a_cpu_that_runs_out_of_memory_is_not_tried_again(monkeypatch):
    import susie_torch

    tried = []

    def fit(*args, device=None, **kwargs):
        tried.append(device)
        raise RuntimeError("DefaultCPUAllocator: not enough memory: out of memory")

    monkeypatch.setattr(susie_torch, "fit", fit)
    with pytest.raises(RuntimeError, match="DefaultCPUAllocator"):
        susie.fit_torch(np.array([1.0, 2.0]), np.eye(2), N_GWAS, device="cpu")
    assert tried == ["cpu"]


def test_susie_torch_reports_a_fit_that_did_not_converge_without_a_warning(monkeypatch):
    import warnings

    import susie_torch

    real = susie_torch.fit
    monkeypatch.setattr(susie_torch, "fit", lambda *args, **kwargs: real(*args, max_iter=1, **kwargs))
    _, r, z = simulate(np.random.default_rng(7))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert susie.fit_torch(z, r, N_GWAS)[3] is False


def test_the_susie_torch_version_names_the_commit_pip_installed(monkeypatch):
    import susie_torch
    from importlib import metadata

    def installed(commit):
        url = {"url": "https://github.com/Lorcan7274/susie-torch", "vcs_info": {"vcs": "git", "commit_id": commit}}
        monkeypatch.setattr(metadata, "distribution", lambda name: SimpleNamespace(read_text=lambda _: json.dumps(url)))
        return susie.torch_version()

    assert installed("b7d41605110e630f9f7b78ae8564932ea01d3674") == f"susie-torch {susie_torch.__version__} at b7d41605110e"
    assert installed("0123456789abcdef0123456789abcdef01234567") != installed("b7d41605110e630f9f7b78ae8564932ea01d3674")
    monkeypatch.setattr(metadata, "distribution", lambda name: SimpleNamespace(read_text=lambda _: None))
    assert susie.torch_version() == f"susie-torch {susie_torch.__version__}"


def test_a_susie_torch_that_pip_did_not_install_still_has_a_version(monkeypatch):
    import susie_torch
    from importlib import metadata

    def distribution(name):
        raise metadata.PackageNotFoundError(name)

    monkeypatch.setattr(metadata, "distribution", distribution)
    assert susie.torch_version() == f"susie-torch {susie_torch.__version__}"


@pytest.mark.parametrize("device", ["warp9", "", "mps", "meta", "cuda:x", 0, 1, False])
def test_a_device_that_is_not_the_cpu_or_an_nvidia_gpu_is_refused_by_name(monkeypatch, device):
    gpus(monkeypatch, 2)
    with pytest.raises(RuntimeError, match=re.escape(f"finemap.device {device!r}")):
        susie.torch_device(device)


def test_the_device_is_the_one_named_or_a_gpu_when_pytorch_finds_one(monkeypatch):
    gpus(monkeypatch, 0)
    assert susie.torch_device() == susie.torch_device("cpu") == "cpu"
    with pytest.raises(RuntimeError, match="finemap.device is cuda, but PyTorch finds no NVIDIA GPU"):
        susie.torch_device("cuda")
    gpus(monkeypatch, 2)
    assert [susie.torch_device(x) for x in (None, "cpu", "cuda", "cuda:1")] == ["cuda", "cpu", "cuda", "cuda:1"]
    with pytest.raises(RuntimeError, match="finemap.device is cuda:2, but PyTorch finds 2 GPUs"):
        susie.torch_device("cuda:2")


def ukb_run(tmp_path, **finemap):
    _, r, z = simulate(np.random.default_rng(7))
    pos = 1_000_000 + 1_000 * np.arange(N_SNPS)
    write_ukb_windows(tmp_path, pos, r)
    write_gwas(tmp_path, pos, z)
    return run_config(tmp_path, {"method": "susie", "ld": "ukb", "ld_dir": str(tmp_path), "ld_build": "hg38", **finemap})


def test_the_default_engine_is_susie_torch_on_the_device_and_in_the_precision_asked_for(tmp_path, monkeypatch, capsys):
    real, seen = susie.fit_torch, []
    monkeypatch.setattr(susie, "fit_torch", lambda *a, **kw: seen.append((kw["device"], kw["dtype"])) or real(*a, **kw))
    monkeypatch.setattr(susie, "run_susie", lambda *a, **kw: pytest.fail("the R script ran"))
    ukb_run(tmp_path, device="cpu", dtype="float32")
    assert seen and set(seen) == {("cpu", "float32")}
    assert f"fitting with {susie.torch_version()} on cpu in float32" in capsys.readouterr().out


@needs_susie
def test_engine_susier_fits_with_the_rscript_named(tmp_path, monkeypatch, capsys):
    real, seen, rscript = susie.run_susie, [], shutil.which("Rscript")
    monkeypatch.setattr(susie, "run_susie", lambda *a, **kw: seen.append(kw["rscript"]) or real(*a, **kw))
    monkeypatch.setattr(susie, "fit_torch", lambda *a, **kw: pytest.fail("susie-torch ran"))
    ukb_run(tmp_path, engine="susier", rscript=rscript)
    assert seen and set(seen) == {rscript}
    assert f"fitting with susieR {susie.version()}" in capsys.readouterr().out


def test_naming_an_rscript_is_enough_to_fit_with_susier(tmp_path, monkeypatch, capsys):
    real, seen = susie.fit_torch, []
    monkeypatch.setattr(susie, "version", lambda rscript: "0.12.35")
    monkeypatch.setattr(susie, "run_susie", lambda z, r, n, prefix, rscript, **kw: seen.append(rscript) or real(z, r, n, **kw))
    monkeypatch.setattr(susie, "fit_torch", lambda *a, **kw: pytest.fail("susie-torch ran"))
    ukb_run(tmp_path, rscript="/opt/R/bin/Rscript")
    assert seen and set(seen) == {"/opt/R/bin/Rscript"}
    assert "fitting with susieR 0.12.35" in capsys.readouterr().out


def test_the_log_names_the_locus_refitted_on_the_cpu(tmp_path, monkeypatch, capsys):
    a_gpu_where_fits_fail(monkeypatch)
    a = ukb_run(tmp_path)
    assert a.studyLocusId.nunique() == 2
    out = capsys.readouterr().out
    assert "on cuda in float64" in out
    assert f"locus chr1_1_3000001: the GPU ran out of memory on {N_SNPS} variants" in out


def rerun(tmp_path, capsys, **finemap):
    """Run ukb_run's config again with these finemap settings changed (None removes one); the loci fitted and reused."""
    cfg = yaml.safe_load((tmp_path / "cfg.yaml").read_text())
    cfg["finemap"] = {k: v for k, v in {**cfg["finemap"], **finemap}.items() if v is not None}
    (tmp_path / "cfg.yaml").write_text(yaml.safe_dump(cfg))
    capsys.readouterr()
    run.main([str(tmp_path / "cfg.yaml")])
    return tuple(map(int, re.search(r"(\d+) loci fine-mapped, (\d+) of them reused", capsys.readouterr().out).groups()))


def test_a_fit_is_reused_until_susie_torch_the_engine_or_the_precision_changes(tmp_path, monkeypatch, capsys):
    ukb_run(tmp_path)
    reused, fitted_again = (2, 2), (2, 0)
    assert rerun(tmp_path, capsys, device="cpu") == reused
    monkeypatch.setattr(susie, "torch_version", lambda: "susie-torch 9.9.9")
    assert rerun(tmp_path, capsys) == fitted_again
    monkeypatch.setattr(susie, "version", lambda rscript: "0.12.35")
    monkeypatch.setattr(susie, "run_susie", lambda z, r, n, prefix, rscript, **kw: susie.fit_torch(z, r, n, **kw))
    assert rerun(tmp_path, capsys, engine="susier", device=None) == fitted_again
    assert rerun(tmp_path, capsys) == reused
    assert rerun(tmp_path, capsys, engine="torch") == fitted_again
    assert rerun(tmp_path, capsys, dtype="float32") == fitted_again
    assert rerun(tmp_path, capsys) == reused
