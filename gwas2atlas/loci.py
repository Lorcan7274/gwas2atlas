import pandas as pd
from scipy.stats import norm


def define_loci(df, p_threshold=5e-8, gap=250_000, pad=250_000):
    z_min = norm.isf(p_threshold / 2)
    sig = df[df.z.abs() >= z_min]
    rows = []
    for chrom, g in sig.groupby("chrom", sort=False):
        pos = g.pos.sort_values()
        block = (pos.diff() > gap).cumsum()
        for _, p in pos.groupby(block):
            rows.append((chrom, max(1, p.min() - pad), p.max() + pad, len(p)))
    loci = pd.DataFrame(rows, columns=["chrom", "start", "end", "n_significant"])
    loci.insert(0, "locus_id", range(1, len(loci) + 1))
    return loci


def assign_loci(df, loci):
    parts = []
    for locus in loci.itertuples():
        inside = df[(df.chrom == locus.chrom) & df.pos.between(locus.start, locus.end)]
        parts.append(inside.assign(locus_id=locus.locus_id))
    if not parts:
        return df.iloc[0:0].assign(locus_id=pd.Series(dtype="int64"))
    return pd.concat(parts, ignore_index=True)
