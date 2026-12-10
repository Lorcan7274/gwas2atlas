import shutil
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

BIM_COLUMNS = ["chrom", "snp", "cm", "pos", "a1", "a2"]
UKB_LD_URL = "https://broad-alkesgroup-ukbb-ld.s3.amazonaws.com/UKBB_LD"


def plink_command(bfile, locus, out_prefix, plink="plink"):
    return [
        plink, "--bfile", bfile,
        "--chr", str(locus.chrom), "--from-bp", str(locus.start), "--to-bp", str(locus.end),
        "--keep-allele-order", "--r", "square", "gz", "--make-just-bim",
        "--out", out_prefix,
    ]


def find_plink(name=None):
    for candidate in [name] if name else ["plink", "plink1.9"]:
        if shutil.which(candidate):
            return candidate
    raise FileNotFoundError("plink 1.9 was not found on PATH; set finemap.plink in the config")


def read_bim(path):
    bim = pd.read_csv(path, sep=r"\s+", header=None, names=BIM_COLUMNS, dtype={"chrom": str})
    bim["chrom"] = bim.chrom.str.replace("^chr", "", regex=True)
    return bim


def read_square(path):
    return np.atleast_2d(pd.read_csv(path, sep="\t", header=None, dtype=float).to_numpy())


def fetch_ukb_window(ld_dir, locus, url=UKB_LD_URL):
    """Path prefix of one UK Biobank LD window, downloading its two files if absent; None if it does not exist."""
    prefix = Path(ld_dir) / f"chr{locus.chrom}_{locus.start}_{locus.end}"
    for ext in (".gz", ".npz"):
        target = Path(f"{prefix}{ext}")
        if target.exists():
            continue
        part = Path(f"{target}.part")
        try:
            urllib.request.urlretrieve(f"{url}/{target.name}", part)
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):
                return None
            raise
        part.rename(target)
    return str(prefix)


def read_ukb_window(prefix):
    from scipy import sparse

    snps = pd.read_csv(prefix + ".gz", sep=r"\s+", dtype={"chromosome": str})
    panel = pd.DataFrame({
        "chrom": snps.chromosome.str.lstrip("0"), "pos": snps.position,
        "a1": snps.allele1, "a2": snps.allele2,
    })
    return panel, sparse.load_npz(prefix + ".npz").tocsr()


def match_panel(locus_df, panel):
    """Variants present in both, in panel order, with z re-signed to the allele the panel counts."""
    panel = panel.reset_index(drop=True).assign(panel_index=lambda b: b.index)
    m = panel.merge(locus_df, on=["chrom", "pos"], how="inner")
    same = (m.a1 == m.alt) & (m.a2 == m.ref)
    flipped = (m.a1 == m.ref) & (m.a2 == m.alt)
    # the UK Biobank files list a few indels twice, once per allele order
    m = m[same | flipped].sort_values("panel_index").drop_duplicates(["chrom", "pos", "ref", "alt"])
    out = m[list(locus_df.columns)].reset_index(drop=True)
    out["z_panel"] = out.z.to_numpy() * np.where(m.a1 == m.alt, 1.0, -1.0)
    return out, m.panel_index.to_numpy()


def align_to_panel(locus_df, bim, ld):
    out, idx = match_panel(locus_df, bim)
    r = ld[np.ix_(idx, idx)]
    # plink writes nan for a variant with no variation among the panel samples
    ok = ~np.isnan(np.diag(r))
    return out[ok].reset_index(drop=True), r[np.ix_(ok, ok)]


def align_to_ukb(locus_df, panel, upper):
    out, idx = match_panel(locus_df, panel)
    # the files hold the upper triangle with a halved diagonal
    r = upper[idx][:, idx].toarray()
    return out, r + r.T
