import pandas as pd
from scipy.stats import norm

from .sumstats import chrom_label

# GRCh37 regions the Sniff paper leaves out of every step: the MHC and two long-range LD regions
LONG_RANGE_LD_HG19 = [("6", 25_500_000, 33_500_000), ("8", 8_000_000, 12_000_000), ("11", 46_000_000, 57_000_000)]


def significant(df, p_threshold):
    return df[df.z.abs() >= norm.isf(p_threshold / 2)]


def define_loci(df, p_threshold=5e-8, gap=250_000, pad=250_000):
    rows = []
    for chrom, g in significant(df, p_threshold).groupby("chrom", sort=False):
        pos = g.pos.sort_values()
        # clusters whose padded regions would overlap become one locus
        block = (pos.diff() > max(gap, 2 * pad)).cumsum()
        for _, p in pos.groupby(block):
            rows.append((chrom, max(1, p.min() - pad), p.max() + pad, len(p)))
    loci = pd.DataFrame(rows, columns=["chrom", "start", "end", "n_significant"])
    loci.insert(0, "locus_id", range(1, len(loci) + 1))
    return loci


def define_windows(df, p_threshold=5e-8, size=3_000_000, stride=1_000_000):
    """Every tiled window (start = 1 + k * stride, as PolyFun lays them out) that holds a significant variant."""
    rows = []
    for chrom, g in significant(df, p_threshold).groupby("chrom", sort=False):
        counts = {}
        for pos in g.pos:
            for k in range(max(0, -(-(pos - 1 - size) // stride)), (pos - 1) // stride + 1):
                counts[k] = counts.get(k, 0) + 1
        for k in sorted(counts):
            start = 1 + k * stride
            rows.append((f"chr{chrom}_{start}_{start + size}", chrom, start, start + size, counts[k]))
    return pd.DataFrame(rows, columns=["locus_id", "chrom", "start", "end", "n_significant"])


def read_loci(path):
    """Regions to fine-map from a tab-separated table: chrom, start, end, and locus_id if they have names."""
    t = pd.read_csv(path, sep="\t", dtype={"chrom": str, "locus_id": str})
    t["chrom"] = chrom_label(t.chrom)
    named = "chr" + t.chrom + "_" + t.start.astype(str) + "_" + t.end.astype(str)
    t["locus_id"] = t.locus_id.fillna(named) if "locus_id" in t.columns else named
    repeated = t.locus_id[t.locus_id.duplicated()].unique()
    if len(repeated):
        raise ValueError(f"{path} gives these locus_id values to more than one region: {', '.join(repeated)}")
    return t[["locus_id", "chrom", "start", "end"]]


def drop_regions(df, regions):
    inside = pd.Series(False, index=df.index)
    for chrom, start, end in regions:
        inside |= (df.chrom == str(chrom)) & df.pos.between(start, end)
    return df[~inside].reset_index(drop=True)


def overlaps(locus, regions):
    return any(locus.chrom == str(chrom) and locus.start <= end and locus.end >= start for chrom, start, end in regions)


def in_locus(df, locus):
    return df[(df.chrom == locus.chrom) & df.pos.between(locus.start, locus.end)]
