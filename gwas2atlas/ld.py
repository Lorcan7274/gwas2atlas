import contextlib
import os
import shutil
import time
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


def ukb_window(start, end, size=3_000_000, stride=1_000_000):
    """The tiled window a region sits nearest the middle of, or None if no window holds all of it."""
    k = max(0, round(((start + end) / 2 - 1 - size / 2) / stride))
    low = 1 + k * stride
    return (low, low + size) if low <= start and end <= low + size else None


def ukb_windows(start, end, size=3_000_000, stride=1_000_000):
    """Every tiled window that holds a region, the one it sits nearest the middle of first."""
    start = max(start, 1)
    first = ukb_window(start, end, size, stride)
    if first is None:
        return []
    middle = (start + end) / 2
    ks = range(max(0, -(-(end - 1 - size) // stride)), (start - 1) // stride + 1)
    others = sorted(((1 + k * stride, 1 + k * stride + size) for k in ks), key=lambda w: abs((w[0] + w[1]) / 2 - middle))
    return [first] + [w for w in others if w != first]


def download(url, target):
    """Fetch url to target unless it is there already; False if the server has no such file."""
    if target.exists():
        return True
    for old in target.parent.glob(target.name + ".*.part"):
        with contextlib.suppress(OSError):
            if time.time() - old.stat().st_mtime > 86_400:
                old.unlink()
    part = target.with_name(f"{target.name}.{os.getpid()}.part")
    try:
        urllib.request.urlretrieve(url, part)
        os.replace(part, target)
    except urllib.error.HTTPError as e:
        if e.code != 404:
            raise
        return False
    finally:
        if os.path.exists(part):
            os.remove(part)
    return True


def fetch_ukb_window(ld_dir, locus, url=UKB_LD_URL):
    """Path prefix of the most central UK Biobank LD window that holds the region, downloading it if absent; None if the server has none."""
    Path(ld_dir).mkdir(parents=True, exist_ok=True)
    for low, high in ukb_windows(locus.start, locus.end):
        prefix = Path(ld_dir) / f"chr{locus.chrom}_{low}_{high}"
        if all(download(f"{url}/{prefix.name}{ext}", Path(f"{prefix}{ext}")) for ext in (".npz", ".gz")):
            return str(prefix)
    return None


def read_ukb_window(prefix):
    snps = pd.read_csv(prefix + ".gz", sep=r"\s+", dtype={"chromosome": str})
    panel = pd.DataFrame({
        "chrom": snps.chromosome.str.lstrip("0"), "pos": snps.position,
        "a1": snps.allele1, "a2": snps.allele2,
    })
    return panel, prefix + ".npz"


def match_panel(locus_df, panel):
    """Variants present in both, in panel order, with z re-signed to the allele the panel counts."""
    panel = panel.reset_index(drop=True).assign(panel_index=lambda b: b.index)
    m = panel.merge(locus_df, on=["chrom", "pos"], how="inner")
    same = (m.a1 == m.alt) & (m.a2 == m.ref)
    flipped = (m.a1 == m.ref) & (m.a2 == m.alt)
    m = m[same | flipped]
    # at a position the panel lists in both allele orders, two different indels, the match is ambiguous
    ambiguous = m.duplicated(["chrom", "pos", "ref", "alt"], keep=False) | m.duplicated("panel_index", keep=False)
    m = m[~ambiguous].sort_values("panel_index")
    out = m[list(locus_df.columns)].reset_index(drop=True)
    out["z_panel"] = out.z.to_numpy() * np.where(m.a1 == m.alt, 1.0, -1.0)
    return out, m.panel_index.to_numpy()


def align_to_panel(locus_df, bim, ld):
    out, idx = match_panel(locus_df, bim)
    r = ld[np.ix_(idx, idx)]
    # plink writes nan for a variant with no variation among the panel samples, and for a pair no sample has both of
    ok = ~np.isnan(np.diag(r))
    return out[ok].reset_index(drop=True), np.nan_to_num(r[np.ix_(ok, ok)], nan=0.0)


def align_to_ukb(locus_df, panel, npz_path):
    from scipy import sparse

    out, idx = match_panel(locus_df, panel)
    place = np.full(len(panel), -1, dtype=np.int32)
    place[idx] = np.arange(len(idx), dtype=np.int32)
    wanted = place >= 0
    # one array of the file is read at a time, because a dense window holds close to a billion entries
    with np.load(npz_path) as z:
        keep = wanted[z["row"]]
        keep &= wanted[z["col"]]
        rows, cols, data = (z[k][keep] for k in ("row", "col", "data"))
    # the files hold one triangle with a halved diagonal
    r = sparse.coo_matrix((data, (place[rows], place[cols])), shape=(len(idx), len(idx))).toarray()
    return out, r + r.T
