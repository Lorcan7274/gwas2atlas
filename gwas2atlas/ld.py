import shutil

import numpy as np
import pandas as pd

BIM_COLUMNS = ["chrom", "snp", "cm", "pos", "a1", "a2"]


def plink_command(bfile, locus, out_prefix, plink="plink"):
    return [
        plink, "--bfile", bfile,
        "--chr", str(locus.chrom), "--from-bp", str(locus.start), "--to-bp", str(locus.end),
        "--keep-allele-order", "--r", "square", "gz", "--make-just-bim",
        "--out", out_prefix,
    ]


def read_bim(path):
    bim = pd.read_csv(path, sep=r"\s+", header=None, names=BIM_COLUMNS, dtype={"chrom": str})
    bim["chrom"] = bim.chrom.str.replace("^chr", "", regex=True)
    return bim


def read_square(path):
    return np.atleast_2d(pd.read_csv(path, sep="\t", header=None, dtype=float).to_numpy())


def find_plink(name=None):
    for candidate in [name] if name else ["plink", "plink1.9"]:
        if shutil.which(candidate):
            return candidate
    raise FileNotFoundError("plink 1.9 was not found on PATH; set finemap.plink in the config")


def align_to_panel(locus_df, bim, ld):
    """Keep variants present in both, in panel order, flipping z where the panel's alleles are swapped."""
    bim = bim.reset_index(drop=True).assign(panel_index=lambda b: b.index)
    m = bim.merge(locus_df, on=["chrom", "pos"], how="inner")
    same = (m.a1 == m.alt) & (m.a2 == m.ref)
    flipped = (m.a1 == m.ref) & (m.a2 == m.alt)
    m = m[same | flipped].sort_values("panel_index")
    sign = np.where(m.a1 == m.alt, 1.0, -1.0)
    idx = m.panel_index.to_numpy()
    out = m[list(locus_df.columns)].reset_index(drop=True)
    out["z_panel"] = out.z.to_numpy() * sign
    r = ld[np.ix_(idx, idx)]
    # plink writes nan for a variant with no variation among the panel samples
    ok = ~np.isnan(np.diag(r))
    return out[ok].reset_index(drop=True), r[np.ix_(ok, ok)]
