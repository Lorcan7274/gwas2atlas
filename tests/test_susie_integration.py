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


@needs_susie
@needs_plink
def test_susie_recovers_two_signals_through_swapped_alleles(tmp_path):
    rng = np.random.default_rng(7)
    haps, _, z = simulate(rng)
    pos = 1_000_000 + 1_000 * np.arange(N_SNPS)
    write_panel(tmp_path, haps, pos)
    swap = write_gwas(tmp_path, pos, z)

    a = run_config(tmp_path, {"method": "susie", "ld_bfile": str(tmp_path / "panel"), "plink": PLINK})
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


@needs_susie
def test_ukb_windows_give_each_variant_its_most_central_window(tmp_path):
    rng = np.random.default_rng(7)
    _, r, z = simulate(rng)
    # the two LD blocks sit either side of 2,000,001, halfway between the middles of the first two windows
    pos = 1_940_001 + 1_000 * np.arange(N_SNPS)
    write_ukb_windows(tmp_path, pos, r)
    swap = write_gwas(tmp_path, pos, z)

    a = run_config(tmp_path, {"method": "susie", "ld": "ukb", "ld_dir": str(tmp_path), "ld_build": "hg38"})
    assert not a.GenomicLocus.duplicated().any()
    assert causal_loci(pos, swap) <= set(a.GenomicLocus)
    window = a.studyLocusId.str.replace(r"_\d+$", "", regex=True)
    below = a.GenomicLocus.str.split(":").str[1].astype(int) < 2_000_001
    assert set(window[below]) == {"SIM_chr1_1_3000001"}
    assert set(window[~below]) == {"SIM_chr1_1000001_4000001"}


@needs_susie
def test_prior_weights_reach_susie_and_unlisted_variants_are_left_out(tmp_path):
    rng = np.random.default_rng(7)
    _, r, z = simulate(rng)
    pos = 1_000_000 + 1_000 * np.arange(N_SNPS)
    write_ukb_windows(tmp_path, pos, r)
    swap = write_gwas(tmp_path, pos, z)
    priors = pd.DataFrame({"CHR": 1, "BP": pos, "A1": "C", "A2": "A", "SNPVAR": 1e-7})
    priors.loc[CAUSAL, "SNPVAR"] = 1e-5
    priors.drop(index=5).to_csv(tmp_path / "priors.1.tsv", sep="\t", index=False)

    a = run_config(tmp_path, {"method": "susie", "ld": "ukb", "ld_dir": str(tmp_path), "ld_build": "hg38",
                              "priors": [str(tmp_path / "priors.{chrom}.tsv")]})
    assert causal_loci(pos, swap) <= set(a.GenomicLocus)
    assert a[a.GenomicLocus.isin(causal_loci(pos, swap))].pip.min() > 0.5
    fm = pd.read_parquet(tmp_path / "out" / "finemap" / "locus_chr1_1_3000001.parquet")
    assert pos[5] not in set(fm.pos) and len(fm) == N_SNPS - 1


@needs_susie
def test_a_listed_locus_is_fine_mapped_in_the_ukb_window_that_holds_it(tmp_path):
    rng = np.random.default_rng(7)
    _, r, z = simulate(rng)
    pos = 1_000_000 + 1_000 * np.arange(N_SNPS)
    write_ukb_windows(tmp_path, pos, r)
    swap = write_gwas(tmp_path, pos, z)
    # the listed locus stops between the two LD blocks, so only the first signal is inside it
    (tmp_path / "loci.tsv").write_text("locus_id\tchrom\tstart\tend\nL7\t1\t1000000\t1059500\n")

    a = run_config(tmp_path, {"method": "susie", "ld": "ukb", "ld_dir": str(tmp_path), "ld_build": "hg38"},
                   loci={"file": str(tmp_path / "loci.tsv")})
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
def test_a_variant_in_two_sets_keeps_the_first(tmp_path):
    load = np.array([0.9, 0.88, 0.95, 0.85, 0.8, 0.7])
    r = np.outer(load, load)
    np.fill_diagonal(r, 1)
    z = np.sqrt(N_GWAS) * r @ np.array([0.03, 0.03, 0, 0, 0, 0])
    _, cs, _, _ = susie.run_susie(z, r, N_GWAS, str(tmp_path / "x"), max_causal=2, coverage=0.9993)
    np.savetxt(tmp_path / "r.txt", r.astype(np.float32), fmt="%.9g")
    code = f"""
        library(susieR); z <- scan("{tmp_path}/x.z.txt", quiet = TRUE)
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


@needs_susie
def test_a_large_set_with_one_weakly_correlated_member_is_never_a_credible_set(tmp_path):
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
    for i in range(3):
        _, cs, _, _ = susie.run_susie(z, r, 100_000, str(tmp_path / f"x{i}"))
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
def test_the_susier_version_is_read_and_a_missing_r_stops_the_run():
    assert susie.version()[0].isdigit()
    with pytest.raises((RuntimeError, OSError)):
        susie.version("no-such-rscript")
