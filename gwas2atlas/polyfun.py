import re
from functools import lru_cache
from pathlib import Path

import pandas as pd

RESULT_COLUMNS = ["CHR", "BP", "A1", "A2", "Z", "PIP", "CREDIBLE_SET"]


def read_table(path, columns=None, chrom=None, sep=r"\s+"):
    if str(path).endswith(".parquet"):
        filters = [("CHR", "==", int(chrom))] if chrom is not None else None
        return pd.read_parquet(path, columns=columns, filters=filters)
    df = pd.read_csv(path, sep=sep, usecols=columns)
    return df if chrom is None else df[df.CHR.astype(str) == str(chrom)]


def column_names(path, sep=r"\s+"):
    if str(path).endswith(".parquet"):
        import pyarrow.parquet as pq

        return pq.read_schema(path).names
    return list(pd.read_csv(path, sep=sep, nrows=0).columns)


def read_results(paths):
    """PolyFun fine-mapping output (per-window files or aggregated), every row, as the frame merge_windows takes. A1 is the effect allele."""
    stems = [re.sub(r"(\.txt|\.tsv|\.parquet)?(\.gz)?$", "", Path(p).name) for p in paths]
    parts = []
    for path, stem in zip(paths, stems):
        sep = "\t"
        names = column_names(path, sep)
        if len(names) == 1 and len(names[0].split()) > 1:
            sep = r"\s+"
            names = column_names(path, sep)
        if "Z" not in names:
            raise ValueError(f"{path} has no Z column; FINEMAP results from PolyFun lack it, so rerun PolyFun with --method susie")
        extra = ["DISTANCE_FROM_CENTER"] if "DISTANCE_FROM_CENTER" in names else []
        d = read_table(path, RESULT_COLUMNS + extra, sep=sep)
        label = d.CREDIBLE_SET.astype(str)
        cs = pd.to_numeric(label.str.rsplit(":", n=1).str[-1], errors="coerce").fillna(0).astype(int)
        # a file for one locus has bare set numbers, so its name, or its path when two files share a name, stands in for the window
        own = stem if stems.count(stem) == 1 else str(Path(path).with_name(stem))
        window = label.str.rsplit(":", n=1).str[0].where(label.str.contains(":"), own)
        parts.append(pd.DataFrame({
            "chrom": d.CHR.astype(str), "pos": d.BP, "ref": d.A2, "alt": d.A1, "z": d.Z, "pip": d.PIP,
            "cs": cs.where(cs > 0).astype(float), "locus_id": window.str.replace(r"\W", "_", regex=True).str.strip("_"),
            "from_centre": d.DISTANCE_FROM_CENTER if extra else float("nan"),
        }))
    return pd.concat(parts, ignore_index=True)


def prior_column(path):
    return "SNPVAR" if "SNPVAR" in column_names(path) else "snpvar_bin"


@lru_cache(maxsize=2)
def read_priors(paths, chrom):
    """Per-SNP prior causal weights for one chromosome: SNPVAR from a PolyFun run, or snpvar_bin from the snpvar_meta files PolyFun ships."""
    parts, largest = [], 0.0
    for path in paths:
        column = prior_column(path)
        parts.append(read_table(path, ["CHR", "BP", "A1", "A2", column], chrom).rename(columns={column: "SNPVAR"}))
        if column == "snpvar_bin":
            largest = max(largest, read_table(path, [column])[column].max())
    d = pd.concat(parts, ignore_index=True)
    # as PolyFun's extract_snpvar.py does, the shipped values are raised to a hundredth of the largest in the genome
    prior = d.SNPVAR.clip(lower=largest / 100)
    return pd.DataFrame({"chrom": d.CHR.astype(str), "pos": d.BP, "p1": d.A1, "p2": d.A2, "prior": prior})


def attach_priors(g, priors):
    m = g.merge(priors, on=["chrom", "pos"], how="inner")
    same = ((m.p1 == m.alt) & (m.p2 == m.ref)) | ((m.p1 == m.ref) & (m.p2 == m.alt))
    m = m[same & (m.prior > 0)].drop_duplicates()
    # an indel the prior files list in both allele orders is two variants, and which one is meant is unclear
    m = m[~m.duplicated(["chrom", "pos", "ref", "alt"], keep=False)]
    return m.drop(columns=["p1", "p2"]).reset_index(drop=True)
