import gzip

import numpy as np
import pandas as pd

AUTOSOMES = [str(i) for i in range(1, 23)]
ALLELE = "[ACGT]+"
REQUIRED = ["chrom", "pos", "ref", "alt"]
KEY = ["chrom", "pos", "ref", "alt"]


def header_lines(path):
    """How many ## lines come before the column names, as in Psychiatric Genomics Consortium files."""
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt") as fh:
        return next((i for i, line in enumerate(fh) if not line.startswith("##")), 0)


def load_sumstats(path, columns, n=None, sep="\t", min_maf=None, min_info=None):
    missing = [k for k in REQUIRED if k not in columns]
    if missing:
        raise ValueError(f"config columns is missing: {', '.join(missing)}")
    if "z" not in columns and not {"beta", "se"} <= set(columns):
        raise ValueError("config columns needs an effect: beta and se, or z")
    raw = pd.read_csv(path, sep=sep, dtype={columns["chrom"]: str}, skiprows=header_lines(path))
    absent = [v for v in columns.values() if v not in raw.columns]
    if absent:
        raise ValueError(f"{path} has no column(s): {', '.join(absent)}")
    df = pd.DataFrame({k: raw[v] for k, v in columns.items()})
    if "n" not in df.columns:
        if n is None:
            raise ValueError("give a sample size: a column mapped to n, or n in the config")
        df["n"] = n
    return prepare(df, min_maf, min_info)


def prepare(df, min_maf=None, min_info=None):
    """Our columns, labels and filters applied to summary statistics already under our column names."""
    df = df.assign(chrom=chrom_label(df.chrom), ref=df.ref.str.upper(), alt=df.alt.str.upper())
    passed = filter_quality(df, min_maf, min_info)
    out = clean(passed)
    out.attrs.update(n_read=len(df), n_quality=len(df) - len(passed))
    return out


def chrom_label(chrom):
    """1 to 22 from labels such as chr1, Chr1, 01 or 1.0."""
    s = chrom.astype(str).str.strip().str.replace("^chr", "", case=False, regex=True)
    return s.str.replace(r"\.0$", "", regex=True).str.lstrip("0")


def filter_quality(df, min_maf=None, min_info=None):
    keep = pd.Series(True, index=df.index)
    if min_maf is not None:
        if "maf" in df.columns:
            keep &= df.maf >= min_maf
        elif "eaf" in df.columns:
            keep &= np.minimum(df.eaf, 1 - df.eaf) >= min_maf
    if min_info is not None and "info" in df.columns:
        keep &= df["info"] >= min_info
    return df[keep]


def clean(df):
    valid = (
        df.chrom.isin(AUTOSOMES)
        & df.pos.notna()
        & df.ref.str.fullmatch(ALLELE, na=False)
        & df.alt.str.fullmatch(ALLELE, na=False)
        & (df.ref != df.alt)
    )
    if "z" in df.columns:
        valid &= np.isfinite(df.z)
    if {"beta", "se"} <= set(df.columns):
        valid &= np.isfinite(df.beta) & np.isfinite(df.se) & (df.se > 0)
    df = df[valid].copy()
    df["pos"] = df.pos.astype(np.int64)
    if "z" not in df.columns:
        df["z"] = df.beta / df.se
    df = df.drop_duplicates()
    # the same variant written twice, in either allele order, with different statistics cannot be told apart
    pair = np.where(df.ref < df.alt, df.ref + ">" + df.alt, df.alt + ">" + df.ref)
    repeated = df.assign(_pair=pair).duplicated(["chrom", "pos", "_pair"], keep=False)
    df = df[~repeated]
    order = df.chrom.map({c: i for i, c in enumerate(AUTOSOMES)})
    out = df.assign(_o=order).sort_values(["_o", "pos"]).drop(columns="_o").reset_index(drop=True)
    out.attrs.update(n_invalid=int((~valid).sum()), n_repeated=int(repeated.sum()))
    return out


def snvs(df):
    return df[(df.ref.str.len() == 1) & (df.alt.str.len() == 1)]


def liftover(df, chain_path):
    """Move positions to the chain's target build, dropping variants that fail, switch chromosome or strand, or collide."""
    from pyliftover import LiftOver

    lo = LiftOver(chain_path)
    new_pos = np.full(len(df), -1, dtype=np.int64)
    for i, (c, p) in enumerate(zip(df.chrom, df.pos)):
        for name in ("chr" + c, c):
            hits = lo.convert_coordinate(name, p - 1)
            if hits:
                break
        if hits and len(hits) == 1 and hits[0][0] == name and hits[0][2] == "+":
            new_pos[i] = hits[0][1] + 1
    lifted = df.assign(_from=df.pos.to_numpy(), pos=new_pos)[new_pos > 0]
    clash = lifted.groupby(KEY)._from.transform("nunique") > 1
    out = lifted[~clash].drop(columns="_from").reset_index(drop=True)
    out.attrs.update(n_unlifted=int((new_pos <= 0).sum()), n_clashing=int(clash.sum()))
    return out


def orient_to_reference(df, fasta_path):
    import pysam

    fa = pysam.FastaFile(fasta_path)
    names = set(fa.references)
    base = [
        fa.fetch(c if c in names else "chr" + c, p - 1, p).upper()
        for c, p in zip(df.chrom, df.pos)
    ]
    return orient(df, np.array(base, dtype=object))


def orient(df, genome_base):
    df = df.copy()
    swapped = (df.alt.values == genome_base) & (df.ref.values != genome_base)
    matches = df.ref.values == genome_base
    df.loc[swapped, ["ref", "alt"]] = df.loc[swapped, ["alt", "ref"]].values
    signed = [c for c in ("beta", "z") if c in df.columns]
    df.loc[swapped, signed] *= -1
    kept = df[matches | swapped].reset_index(drop=True)
    kept.attrs["n_swapped"] = int(swapped.sum())
    kept.attrs["n_dropped"] = int(len(df) - len(kept))
    return kept
