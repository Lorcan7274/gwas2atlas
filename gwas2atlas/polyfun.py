import re
from functools import lru_cache
from pathlib import Path

import pandas as pd

RESULT_COLUMNS = ["CHR", "BP", "A1", "A2", "Z", "PIP", "CREDIBLE_SET"]


def read_table(path, columns=None, chrom=None):
    if str(path).endswith(".parquet"):
        filters = [("CHR", "==", int(chrom))] if chrom is not None else None
        return pd.read_parquet(path, columns=columns, filters=filters)
    df = pd.read_csv(path, sep=r"\s+", usecols=columns)
    return df if chrom is None else df[df.CHR.astype(str) == str(chrom)]


def read_results(paths, pip_min=0.0):
    """PolyFun fine-mapping output (one window or aggregated), as the frame the table stage takes. A1 is the effect allele."""
    parts = []
    for path in paths:
        d = read_table(path, RESULT_COLUMNS)
        label = d.CREDIBLE_SET.astype(str)
        cs = label.str.rsplit(":", n=1).str[-1].astype(int)
        # a file for one locus has bare set numbers, so the file name stands in for the window
        own = re.sub(r"(\.txt|\.tsv|\.parquet)?(\.gz)?$", "", Path(path).name)
        window = label.str.rsplit(":", n=1).str[0].where(label.str.contains(":"), own)
        d = pd.DataFrame({
            "chrom": d.CHR.astype(str), "pos": d.BP, "ref": d.A2, "alt": d.A1,
            "z": d.Z, "pip": d.PIP, "cs": cs, "locus_id": window.str.replace(r"\W", "_", regex=True),
        })
        parts.append(d[(d.cs > 0) & (d.pip >= pip_min)])
    return pd.concat(parts, ignore_index=True)


@lru_cache(maxsize=2)
def read_priors(paths, chrom):
    """Per-SNP prior causal weights from PolyFun (CHR BP A1 A2 SNPVAR) for one chromosome."""
    d = pd.concat([read_table(p, ["CHR", "BP", "A1", "A2", "SNPVAR"], chrom) for p in paths], ignore_index=True)
    return pd.DataFrame({"chrom": d.CHR.astype(str), "pos": d.BP, "p1": d.A1, "p2": d.A2, "prior": d.SNPVAR})


def attach_priors(g, priors):
    m = g.merge(priors, on=["chrom", "pos"], how="inner")
    same = ((m.p1 == m.alt) & (m.p2 == m.ref)) | ((m.p1 == m.ref) & (m.p2 == m.alt))
    return m[same & (m.prior > 0)].drop(columns=["p1", "p2"]).reset_index(drop=True)
