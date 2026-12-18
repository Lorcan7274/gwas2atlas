import gzip
import json
import re
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import ndtri_exp

from . import sumstats

API = "https://www.ebi.ac.uk/gwas/rest/api/v2"
EUROPEAN_SHARE = 0.8
# the Catalog could not check these: palindromic with no frequency to go on (9), or no test possible (14 to 18)
UNCHECKED = {9, 14, 15, 16, 17, 18}
FORMATS = {
    "pre-GWAS-SSF": {
        "chrom": "hm_chrom", "pos": "hm_pos", "ref": "hm_other_allele", "alt": "hm_effect_allele",
        "beta": "hm_beta", "odds_ratio": "hm_odds_ratio", "se": "standard_error",
        "eaf": "hm_effect_allele_frequency", "n": "n", "hm_code": "hm_code",
    },
    "GWAS-SSF": {
        "chrom": "chromosome", "pos": "base_pair_location", "ref": "other_allele", "alt": "effect_allele",
        "beta": "beta", "odds_ratio": "odds_ratio", "se": "standard_error", "eaf": "effect_allele_frequency",
        "info": "info", "mlog10p": "neg_log_10_p_value", "n": "n", "n_cases": "num_cases",
        "n_controls": "num_controls", "hm_code": "hm_code",
    },
}


def get_json(url):
    with urllib.request.urlopen(url, timeout=60) as response:
        return json.load(response)


def fetch_study(accession, cache_dir):
    """The study's record and ancestries from the GWAS Catalog API, kept in cache_dir so that a rerun needs no network."""
    path = Path(cache_dir) / f"gwas_catalog_{accession}.json"
    if path.exists():
        return json.loads(path.read_text())
    try:
        study = get_json(f"{API}/studies/{accession}")
        ancestries = get_json(f"{API}/studies/{accession}/ancestries").get("_embedded", {}).get("ancestries", [])
    except urllib.error.HTTPError as e:
        if e.code == 404:
            raise ValueError(f"The GWAS Catalog API has no study {accession}") from None
        raise ValueError(f"The GWAS Catalog API answered {e.code} for {accession}") from None
    except urllib.error.URLError as e:
        raise ValueError(f"Could not reach the GWAS Catalog API at {API}: {e.reason}") from None
    meta = {"study": study, "ancestries": ancestries}
    path.write_text(json.dumps(meta, indent=1))
    return meta


def parse_sample_size(text):
    """Cases, controls and the total from the Catalog's initial_sample_size, such as '1,661 ... cases, 115,793 ... controls'."""
    counts = {"cases": 0, "controls": 0, "other": 0}
    for part in re.split(r",\s+(?=(?:up to\s+)?~?\d)|\s+and\s+(?=(?:up to\s+)?~?\d)", (text or "").strip()):
        m = re.match(r"(?:up to\s+)?~?(\d[\d,]*)\s+(.+)", part)
        if not m:
            raise ValueError(f"no count of people in {part!r}")
        words = m[2].lower()
        case, control = re.search(r"\bcases?\b", words), re.search(r"\bcontrols?\b", words)
        if case and control:
            raise ValueError(f"cannot tell the cases from the controls in {part!r}")
        counts["cases" if case else "controls" if control else "other"] += int(m[1].replace(",", ""))
    if (counts["cases"] or counts["controls"]) and not (counts["cases"] and counts["controls"] and not counts["other"]):
        raise ValueError("it counts cases or controls without the other, or mixes them with other people")
    return {"cases": counts["cases"], "controls": counts["controls"], "total": sum(counts.values())}


def effective_n(cases, controls):
    return 4 / (1 / cases + 1 / controls)


def groups(ancestry):
    return [g["ancestral_group"] for g in ancestry.get("ancestral_groups", [])]


def european_share(ancestries):
    """The fraction of the discovery samples of European ancestry alone, or None if the Catalog's counts cannot tell."""
    initial = [a for a in ancestries if a.get("type") == "initial"]
    if not initial:
        return None
    european = [groups(a) == ["European"] for a in initial]
    if any(a.get("number_of_individuals") is None for a in initial):
        return 1.0 if all(european) else None
    total = sum(a["number_of_individuals"] for a in initial)
    return sum(a["number_of_individuals"] for a, e in zip(initial, european) if e) / total if total else None


def describe_ancestry(ancestries):
    parts = []
    for a in ancestries:
        if a.get("type") == "initial":
            n = a.get("number_of_individuals")
            parts.append(" and ".join(groups(a)) or "not given")
            parts[-1] += "" if n is None else f" {n:,}"
    return "; ".join(parts) or "no discovery ancestry listed"


def check_ancestry(meta):
    """The European share of the discovery samples; raises unless it is high enough for UK Biobank LD."""
    share = european_share(meta["ancestries"])
    if share is None or share < EUROPEAN_SHARE:
        how = "cannot be told from the GWAS Catalog" if share is None else f"is {share:.0%}"
        raise ValueError(
            f"{meta['study'].get('accession_id')} is not predominantly of European ancestry: the European share of "
            f"its discovery samples {how} ({describe_ancestry(meta['ancestries'])}), and UK Biobank LD suits a "
            f"GWAS that is at least {EUROPEAN_SHARE:.0%} European. Use a plink panel of the matching ancestry "
            "(finemap.ld_bfile), or set allow_ancestry_mismatch: true to run with UK Biobank LD anyway.")
    return share


def chain_source(path):
    """The build a chain file lifts from, hg19 or hg38, told by the length it gives chromosome 1; None if it does not say."""
    lengths = {249_250_621: "hg19", 248_956_422: "hg38"}
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt") as fh:
        for line in fh:
            f = line.split()
            if len(f) > 3 and f[0] == "chain" and f[2] in ("chr1", "1"):
                return lengths.get(int(f[3]))
    return None


def read_harmonised(path):
    """The harmonised file's columns under our names, and which of the two formats it is in."""
    header = list(pd.read_csv(path, sep="\t", nrows=0).columns)
    if "hm_chrom" in header:
        form = "pre-GWAS-SSF"
    elif {"hm_code", "chromosome"} <= set(header):
        form = "GWAS-SSF"
    else:
        raise ValueError(f"{path} is not a GWAS Catalog harmonised file: it has neither hm_chrom, as files from before "
                         "GWAS-SSF do, nor chromosome and hm_code, as GWAS-SSF files do")
    spec = FORMATS[form]
    names = {ours: theirs for ours, theirs in spec.items() if theirs in header}
    if "beta" not in names and "odds_ratio" not in names:
        raise ValueError(f"{path} has no effect column: neither {spec['beta']} nor {spec['odds_ratio']}")
    if "se" not in names and "p_value" not in header and "mlog10p" not in names:
        raise ValueError(f"{path} has neither standard_error nor a p-value column, so no Z-score can be had")
    raw = pd.read_csv(path, sep="\t", usecols=list(names.values()), dtype={names["chrom"]: str})
    return pd.DataFrame({ours: raw[theirs] for ours, theirs in names.items()}), form


def log10_p(text):
    """log10 of a p-value written as text, exact even below 1e-308, where the float would be 0."""
    m = re.fullmatch(r"\s*(\d*\.?\d+)(?:[eE]([-+]?\d+))?\s*", str(text))
    return np.log10(float(m[1])) + int(m[2] or 0) if m and float(m[1]) > 0 else np.nan


def z_from_p(path, rows, mlog10p=None):
    """Unsigned Z-scores of the given rows from the file's p-values."""
    if mlog10p is not None:
        log10 = -mlog10p
    elif "p_value" in pd.read_csv(path, sep="\t", nrows=0).columns:
        p = pd.read_csv(path, sep="\t", usecols=["p_value"], dtype=str, keep_default_na=False).p_value
        log10 = p[rows].map(log10_p)
    else:
        return pd.Series(np.nan, index=rows)
    return pd.Series(-ndtri_exp(np.log(10) * log10.to_numpy(float) - np.log(2)), index=rows)


def load_sumstats(path, meta, min_maf=None, min_info=None):
    """Summary statistics from a harmonised file, with each change made to them noted in attrs['notes']."""
    df, form = read_harmonised(path)
    notes = [f"{path} is a {form} harmonised file"]
    unchecked = df.hm_code.isin(UNCHECKED) if "hm_code" in df else pd.Series(False, index=df.index)
    kept = ~unchecked & df[["chrom", "pos", "ref", "alt"]].notna().all(axis=1)
    if (~kept).any():
        notes.append(f"{(~kept).sum():,} rows the GWAS Catalog could not harmonise (no harmonised position or "
                     "alleles, or hm_code 9 or 14 to 18) are left out")
    df = df[kept].copy()
    for c in ("eaf", "info"):
        if c in df and df[c].isna().all():
            df = df.drop(columns=c)
            notes.append(f"the file gives no {'allele frequency' if c == 'eaf' else 'INFO score'}, so "
                         f"{'min_maf' if c == 'eaf' else 'min_info'} is not applied")
    beta = df.beta if "beta" in df else pd.Series(np.nan, index=df.index)
    if "odds_ratio" in df:
        from_or = beta.isna() & (df.odds_ratio > 0)
        beta = beta.where(~from_or, np.log(df.odds_ratio.where(from_or)))
        if from_or.any():
            notes.append(f"{from_or.sum():,} variants have an odds ratio and no beta; their beta is log(odds ratio)")
    se = df.se if "se" in df else pd.Series(np.nan, index=df.index)
    from_p = ~(se > 0) & beta.notna()
    if from_p.any():
        rows = from_p.index[from_p]
        z = z_from_p(path, rows, df.mlog10p[rows] if "mlog10p" in df else None)
        se = se.where(~from_p, (beta[rows] / z).abs())
        notes.append(f"{from_p.sum():,} variants have no standard error; their Z-score comes from the p-value "
                     "and the sign of the effect")
    df["beta"], df["se"] = beta, se
    n, how = sample_size(df, meta)
    notes.append(how)
    extra = [c for c in ("odds_ratio", "mlog10p", "n_cases", "n_controls", "hm_code") if c in df]
    out = sumstats.prepare(df.drop(columns=extra).assign(n=n), min_maf, min_info)
    out.attrs["n_read"] += int((~kept).sum())
    out.attrs["notes"] = notes
    return out


def complete(df, *columns):
    return len(df) > 0 and all(c in df and df[c].notna().all() and (df[c] > 0).all() for c in columns)


def sample_size(df, meta):
    """Each variant's sample size, effective for a case-control study, and a sentence saying where it came from."""
    accession = meta["study"].get("accession_id", "the study")
    if complete(df, "n_cases", "n_controls"):
        n = effective_n(df.n_cases, df.n_controls)
        return n, (f"sample size: the effective sample size 4 / (1/num_cases + 1/num_controls) of each variant, "
                   f"from the file's num_cases and num_controls (median {n.median():,.0f})")
    text = meta["study"].get("initial_sample_size")
    try:
        counts = parse_sample_size(text)
    except ValueError as e:
        raise ValueError(f"The GWAS Catalog gives no usable sample size for {accession} ({text!r}): {e}. "
                         "Run it as an ordinary file, with sumstats.columns and sumstats.n.") from None
    if counts["cases"]:
        n = effective_n(counts["cases"], counts["controls"])
        return n, (f"sample size: the effective sample size 4 / (1/{counts['cases']:,} + 1/{counts['controls']:,}) "
                   f"= {n:,.0f} from the GWAS Catalog's cases and controls ({text!r}), not their total of "
                   f"{counts['total']:,}")
    if complete(df, "n"):
        return df.n, f"sample size: each variant's total, from the file's n column (median {df.n.median():,.0f})"
    return counts["total"], f"sample size: the total of {counts['total']:,}, from the GWAS Catalog ({text!r})"
