import shutil
import subprocess

import numpy as np
import pandas as pd
import pytest
import yaml

from gwas2atlas import run

PLINK = shutil.which("plink") or shutil.which("plink1.9")
HAS_SUSIE = bool(shutil.which("Rscript")) and subprocess.run(
    ["Rscript", "-e", "library(susieR)"], capture_output=True).returncode == 0

pytestmark = pytest.mark.skipif(not (PLINK and HAS_SUSIE), reason="needs plink 1.9 and R with susieR")

N_PANEL, N_SNPS, N_GWAS = 400, 120, 50_000
CAUSAL = [30, 90]


def simulate_panel(tmp_path, rng):
    latent = rng.normal(size=(2 * N_PANEL, N_SNPS))
    for j in range(1, N_SNPS):
        rho = 0.0 if j == 60 else 0.9
        latent[:, j] = rho * latent[:, j - 1] + np.sqrt(1 - rho ** 2) * latent[:, j]
    haps = (latent > 0).astype(int)
    geno = haps[:N_PANEL] + haps[N_PANEL:]
    pos = 1_000_000 + 1_000 * np.arange(N_SNPS)
    ped = tmp_path / "panel.ped"
    with open(ped, "w") as fh:
        for i in range(N_PANEL):
            alleles = " ".join("A C"[2 * (h1)] + " " + "A C"[2 * (h2)]
                               for h1, h2 in zip(haps[i], haps[N_PANEL + i]))
            fh.write(f"s{i} s{i} 0 0 0 -9 {alleles}\n")
    pd.DataFrame({"c": 1, "id": [f"v{j}" for j in range(N_SNPS)], "cm": 0, "pos": pos}).to_csv(
        tmp_path / "panel.map", sep=" ", header=False, index=False)
    # --a1-allele pins C as the counted allele so the test knows the panel's orientation
    pd.DataFrame({"id": [f"v{j}" for j in range(N_SNPS)], "a": "C"}).to_csv(
        tmp_path / "a1.txt", sep=" ", header=False, index=False)
    subprocess.run([PLINK, "--file", str(tmp_path / "panel"), "--a1-allele", str(tmp_path / "a1.txt"),
                    "--make-bed", "--out", str(tmp_path / "panel")], check=True, capture_output=True)
    return geno, pos


def test_susie_recovers_two_signals_through_swapped_alleles(tmp_path):
    rng = np.random.default_rng(7)
    geno, pos = simulate_panel(tmp_path, rng)
    r = np.corrcoef(geno.T)
    effect = np.zeros(N_SNPS)
    effect[CAUSAL] = [0.05, -0.05]
    z = rng.multivariate_normal(np.sqrt(N_GWAS) * r @ effect, r + 1e-6 * np.eye(N_SNPS))
    se = np.full(N_SNPS, 1 / np.sqrt(N_GWAS))
    df = pd.DataFrame({"CHR": 1, "BP": pos, "REF": "A", "ALT": "C", "BETA": z * se, "SE": se})
    swap = np.arange(N_SNPS) % 3 == 0
    df.loc[swap, ["REF", "ALT"]] = ["C", "A"]
    df.loc[swap, "BETA"] *= -1
    df.to_csv(tmp_path / "gwas.tsv", sep="\t", index=False)

    cfg = {
        "study_id": "SIM", "trait": "simulated", "out_dir": str(tmp_path / "out"),
        "allow_unverified_alleles": True,
        "sumstats": {"path": str(tmp_path / "gwas.tsv"), "n": N_GWAS,
                     "columns": {"chrom": "CHR", "pos": "BP", "ref": "REF", "alt": "ALT",
                                 "beta": "BETA", "se": "SE"}},
        "finemap": {"method": "susie", "ld_bfile": str(tmp_path / "panel"), "plink": PLINK},
    }
    (tmp_path / "cfg.yaml").write_text(yaml.safe_dump(cfg))
    run.main([str(tmp_path / "cfg.yaml")])

    a = pd.read_parquet(tmp_path / "out" / "SIM_assignments.parquet")
    assert a.studyLocusId.nunique() == 2
    for j in CAUSAL:
        ref, alt = ("C", "A") if swap[j] else ("A", "C")
        assert f"chr1:{pos[j]}:{ref}:{alt}" in set(a.GenomicLocus)
    top = a.sort_values("pip").groupby("studyLocusId").tail(1)
    assert (top.pip > 0.3).all()
