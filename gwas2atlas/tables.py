import numpy as np
import pandas as pd

VARIANT_COLUMNS = [
    "GenomicLocus", "Zscore", "A1", "PP", "trait", "lineage", "credible set", "locus_id",
    "VAR_ID", "chr", "start", "chrom38", "pos38", "ref38", "alt38", "n_assign",
]
ASSIGNMENT_COLUMNS = [
    "GenomicLocus", "studyId", "studyLocusId", "trait", "pip", "zScore",
    "study_n_sets", "trait_n_studies",
]


def genomic_locus(df):
    return "chr" + df.chrom + ":" + df.pos.astype(str) + ":" + df.ref + ":" + df.alt


def build_assignments(finemapped, study_id, trait, pip_min=0.001):
    f = finemapped[finemapped.cs.notna() & (finemapped.pip >= pip_min)].copy()
    f["GenomicLocus"] = genomic_locus(f)
    f["studyId"] = study_id
    f["studyLocusId"] = study_id + "_" + f.locus_id.astype(str) + "_" + f.cs.astype(int).astype(str)
    f["trait"] = trait
    f["zScore"] = f.z
    f["study_n_sets"] = f.studyLocusId.nunique()
    f["trait_n_studies"] = 1
    return f, f[ASSIGNMENT_COLUMNS].reset_index(drop=True)


def build_variants(f, clump_gap=250_000):
    v = (
        f.groupby("GenomicLocus", sort=False)
        .agg(chrom=("chrom", "first"), pos=("pos", "first"), ref=("ref", "first"),
             alt=("alt", "first"), max_pip=("pip", "max"), n_assign=("studyLocusId", "size"))
        .reset_index()
    )
    v["_o"] = v.chrom.astype(int)
    v = v.sort_values(["_o", "pos"]).reset_index(drop=True)
    clump = ((v.chrom != v.chrom.shift()) | ((v.pos - v.pos.shift()) > clump_gap)).cumsum()
    return pd.DataFrame({
        "GenomicLocus": v.GenomicLocus,
        "Zscore": np.nan,
        "A1": v.alt,
        "PP": v.max_pip,
        "trait": "ALL",
        "lineage": "none",
        "credible set": "clump_" + clump.astype(str),
        "locus_id": clump,
        "VAR_ID": v.chrom + ":" + v.pos.astype(str) + "_" + v.ref + "_" + v.alt,
        "chr": v.chrom, "start": v.pos,
        "chrom38": "chr" + v.chrom, "pos38": v.pos, "ref38": v.ref, "alt38": v.alt,
        "n_assign": v.n_assign,
    })[VARIANT_COLUMNS]


def unscored(variants, scored_table_path):
    scored = pd.read_csv(scored_table_path, sep="\t", usecols=["GenomicLocus"])
    return variants[~variants.GenomicLocus.isin(set(scored.GenomicLocus))].reset_index(drop=True)
