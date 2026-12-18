"""Turn PolyFun's example data into Sniff-shaped inputs: annotations cut to the plink panel's SNPs, and UKB-format LD windows.

Run with the python of PolyFun's environment: python polyfun_example.py EXAMPLE_DIR OUT_DIR
"""
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from pandas_plink import read_plink
from scipy import sparse

example, out = Path(sys.argv[1]), Path(sys.argv[2])
(out / "annotations").mkdir(parents=True, exist_ok=True)
(out / "ld").mkdir(exist_ok=True)
for c in range(1, 23):
    bim, _, bed = read_plink(str(example / f"reference.{c}"), verbose=False)
    keep = set(bim.snp)
    for kind in ("annot.parquet", "l2.ldscore.parquet"):
        d = pd.read_parquet(example / f"annotations.{c}.{kind}")
        d[d.SNP.isin(keep)].to_parquet(out / "annotations" / f"example.{c}.{kind}", index=False)
    shutil.copy(example / f"annotations.{c}.l2.M", out / "annotations" / f"example.{c}.l2.M")
    w = pd.read_parquet(example / f"weights.{c}.l2.ldscore.parquet")
    w[w.SNP.isin(keep)].to_parquet(out / "annotations" / f"weights.{c}.l2.ldscore.parquet", index=False)
    g = np.asarray(bed.compute(), dtype=float)
    g = np.where(np.isnan(g), np.nanmean(g, axis=1, keepdims=True), g)
    g = (g - g.mean(axis=1, keepdims=True)) / g.std(axis=1, keepdims=True)
    for start in range(1, int(bim.pos.max()) + 1, 3_000_000):
        inside = ((bim.pos >= start) & (bim.pos <= start + 3_000_000)).to_numpy()
        if not inside.any():
            continue
        prefix = out / "ld" / f"chr{c}_{start}_{start + 3_000_000}"
        snps = bim[inside]
        pd.DataFrame({"rsid": snps.snp, "chromosome": c, "position": snps.pos, "allele1": snps.a0,
                      "allele2": snps.a1}).to_csv(f"{prefix}.gz", sep="\t", index=False)
        r = g[inside] @ g[inside].T / g.shape[1]
        np.fill_diagonal(r, 0.5)
        sparse.save_npz(f"{prefix}.npz", sparse.coo_matrix(np.tril(r).astype(np.float32)))
