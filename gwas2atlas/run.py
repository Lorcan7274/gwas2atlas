import argparse
import glob
import subprocess
import sys
from pathlib import Path

import pandas as pd
import yaml

from . import abf, ld, loci, polyfun, sumstats, susie, tables


def say(msg):
    print(msg, flush=True)


def ld_build(cfg):
    f = cfg.get("finemap", {})
    uses_ukb = f.get("method") == "polyfun" or f.get("ld") == "ukb"
    return f.get("ld_build", "hg19" if uses_ukb else "hg38")


def preflight(cfg):
    if not cfg.get("genome_fasta") and not cfg.get("allow_unverified_alleles", False):
        sys.exit("genome_fasta is not set, so alleles cannot be checked against hg38. "
                 "Set it, or set allow_unverified_alleles: true to skip the check on purpose.")
    if cfg.get("finemap", {}).get("method") == "abf" and "se" not in cfg["sumstats"]["columns"]:
        sys.exit("method: abf needs beta and se columns; Z-scores alone are not enough.")
    if ld_build(cfg) != "hg38" and not cfg.get("output_chain"):
        sys.exit("The LD reference is not GRCh38, so the fine-mapped variants have to be lifted. "
                 "Set output_chain to a chain file such as hg19ToHg38.over.chain.gz.")


def stage_sumstats(cfg, out):
    path = out / "sumstats.parquet"
    if path.exists():
        say(f"[1 sumstats] reusing {path}")
        return pd.read_parquet(path)
    s = cfg["sumstats"]
    df = sumstats.load_sumstats(s["path"], s["columns"], n=s.get("n"), sep=s.get("sep", "\t"),
                                min_maf=s.get("min_maf", 0.001), min_info=s.get("min_info", 0.6))
    if s.get("chain"):
        df = sumstats.clean(sumstats.liftover(df, s["chain"]))
        say(f"[1 sumstats] lifted to {ld_build(cfg)} with {s['chain']}")
    df.to_parquet(path, index=False)
    say(f"[1 sumstats] {len(df):,} variants -> {path}")
    return df


def stage_loci(cfg, out, df):
    c, f = cfg.get("loci", {}), cfg.get("finemap", {})
    p = c.get("p_threshold", 5e-8)
    if f.get("ld") == "ukb":
        df = loci.drop_regions(df, f.get("exclude", loci.LONG_RANGE_LD_HG19))
    if c.get("file"):
        table = loci.read_loci(c["file"])
    elif f.get("ld") == "ukb":
        table = loci.define_windows(df, p, f.get("window_size", 3_000_000), f.get("window_stride", 1_000_000))
    else:
        table = loci.define_loci(df, p, c.get("gap", 250_000), c.get("pad", 250_000))
    table.to_csv(out / "loci.tsv", sep="\t", index=False)
    say(f"[2 loci] {len(table):,} loci -> {out / 'loci.tsv'}")
    return table, df


def load_ld(f, prefix, locus, g):
    if f.get("ld") == "ukb":
        window = ld.fetch_ukb_window(f["ld_dir"], locus, f.get("ld_url", ld.UKB_LD_URL))
        if window is None:
            return None, None
        return ld.align_to_ukb(g, *ld.read_ukb_window(window))
    command = ld.plink_command(f["ld_bfile"], locus, prefix, ld.find_plink(f.get("plink")))
    done = subprocess.run(command, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    if "All variants excluded" in done.stderr:
        return None, None
    if done.returncode:
        sys.exit(f"plink failed on locus {locus.locus_id}:\n{done.stderr}")
    return ld.align_to_panel(g, ld.read_bim(prefix + ".bim"), ld.read_square(prefix + ".ld.gz"))


def finemap_locus(cfg, work, locus, g):
    f = cfg.get("finemap", {})
    coverage = f.get("coverage", 0.95)
    if f.get("method", "susie") == "abf":
        pip = abf.abf_pips(g.beta, g.se, f.get("prior_sd", 0.2))
        return g.assign(pip=pip, cs=pd.Series(abf.credible_set(pip, coverage), index=g.index).map({True: 1})), None
    prefix = str(work / f"locus_{locus.locus_id}")
    n_before = len(g)
    if n_before < 2:
        left_out = f.get("exclude", loci.LONG_RANGE_LD_HG19) if f.get("ld") == "ukb" else []
        where = ("outside the regions left out for long-range LD" if loci.overlaps(locus, left_out)
                 else "in the summary statistics")
        say(f"[3 finemap] locus {locus.locus_id}: fewer than two variants {where}, skipped")
        return None, None
    g, r = load_ld(f, prefix, locus, g)
    if g is None:
        say(f"[3 finemap] locus {locus.locus_id}: the LD reference does not cover this region, skipped")
        return None, None
    priors = None
    if f.get("priors"):
        paths = tuple(p.format(chrom=locus.chrom) for p in f["priors"])
        keep = polyfun.attach_priors(g.assign(_i=range(len(g))), polyfun.read_priors(paths, locus.chrom))
        g, r, priors = keep.drop(columns="_i"), r[keep._i.to_numpy()][:, keep._i.to_numpy()], keep.prior.to_numpy()
    say(f"[3 finemap] locus {locus.locus_id}: {len(g):,} of {n_before:,} variants are in the LD reference")
    if len(g) < 2:
        return None, None
    pip, cs, mismatch = susie.run_susie(
        g.z_panel.to_numpy(), r, g.n.median(), prefix, prior_weights=priors,
        max_causal=f.get("max_causal", 10), coverage=coverage, rscript=f.get("rscript", "Rscript"),
        estimate_residual_variance=f.get("estimate_residual_variance", False),
        check_ld=f.get("max_ld_mismatch", 0.2) is not None)
    return g.assign(pip=pip, cs=cs), mismatch


def stage_finemap(cfg, out, table, df):
    work = out / "finemap"
    work.mkdir(exist_ok=True)
    limit = cfg.get("finemap", {}).get("max_ld_mismatch", 0.2)
    parts, flagged = [], []
    for locus in table.itertuples():
        done = work / f"locus_{locus.locus_id}.parquet"
        if done.exists():
            parts.append(pd.read_parquet(done))
            continue
        fm, mismatch = finemap_locus(cfg, work, locus, loci.in_locus(df, locus))
        if fm is None:
            continue
        if mismatch is not None:
            say(f"[3 finemap] locus {locus.locus_id}: s = {mismatch:.2f}, {fm.cs.nunique()} credible sets")
            if limit is not None and mismatch > limit:
                flagged.append((locus.locus_id, mismatch))
                continue
        fm = fm.assign(locus_id=locus.locus_id, from_centre=(fm.pos - (locus.start + locus.end) / 2).abs())
        fm.to_parquet(done, index=False)
        parts.append(fm)
    for locus_id, mismatch in flagged:
        say(f"[3 finemap] locus {locus_id} left out: Z-scores disagree with the LD reference (s = {mismatch:.2f})")
    say(f"[3 finemap] {len(parts):,} loci fine-mapped, {len(flagged):,} left out")
    if not parts:
        return df.iloc[0:0].assign(pip=pd.Series(dtype=float), cs=pd.Series(dtype=float), locus_id=None)
    return merge_windows(parts)


def merge_windows(parts):
    """One row per variant: its result from the window it sits nearest the middle of, with each credible set kept whole."""
    both = pd.concat(parts, ignore_index=True)
    both["_variant"] = both.groupby(sumstats.KEY, sort=False).ngroup()
    home = both.sort_values("from_centre", kind="stable").drop_duplicates("_variant")
    members = both[both.cs.notna()]
    leads = members.loc[members.groupby(["locus_id", "cs"]).pip.idxmax()]
    # a set counts in the window its strongest variant is most central to; of two that share a variant, the more central stays
    leads = leads[leads.index.isin(home.index)].sort_values("from_centre", kind="stable")
    whole, taken = [], set()
    for lead in leads.itertuples():
        rows = members[(members.locus_id == lead.locus_id) & (members.cs == lead.cs)]
        if taken.isdisjoint(rows._variant):
            whole.append(rows)
            taken.update(rows._variant)
    rest = home[~home._variant.isin(taken)].assign(cs=float("nan"))
    return pd.concat(whole + [rest]).sort_index().drop(columns="_variant").reset_index(drop=True)


def to_hg38(cfg, kept):
    if cfg.get("output_chain") and ld_build(cfg) != "hg38":
        kept = sumstats.liftover(kept, cfg["output_chain"])
        say(f"[4 tables] lifted to GRCh38 with {cfg['output_chain']}; could not be lifted: {kept.attrs['n_unlifted']:,}")
    if cfg.get("genome_fasta"):
        kept = sumstats.orient_to_reference(kept, cfg["genome_fasta"])
        say(f"[4 tables] alleles swapped to match hg38: {kept.attrs['n_swapped']:,}; "
            f"dropped, neither allele matches: {kept.attrs['n_dropped']:,}")
    return kept


def stage_tables(cfg, out, finemapped):
    pip_min = cfg.get("pip_min", 0.001)
    members = finemapped[finemapped.cs.notna() & (finemapped.pip >= pip_min)]
    kept = sumstats.snvs(members)
    say(f"[4 tables] {len(members) - len(kept):,} of {len(members):,} credible-set variants are indels, "
        f"which the scorer cannot take; left out")
    kept = to_hg38(cfg, kept)
    kept, assignments = tables.build_assignments(kept, cfg["study_id"], cfg["trait"], pip_min)
    variants = tables.build_variants(kept)
    name = cfg["study_id"]
    variants.to_csv(out / f"{name}_variants_GR38.txt", sep="\t", index=False)
    assignments.to_parquet(out / f"{name}_assignments.parquet", index=False)
    say(f"[4 tables] {len(variants):,} variants, {len(assignments):,} assignments, "
        f"{assignments.studyLocusId.nunique():,} credible sets -> {out}")
    scored = cfg.get("scored_variants")
    if scored:
        new = tables.unscored(variants, scored)
        new.to_csv(out / f"{name}_unscored_GR38.txt", sep="\t", index=False)
        say(f"[4 tables] {len(new):,} of these are not in {scored} and still need scoring")


def stage_after(cfg, out):
    name = cfg["study_id"]
    paths = {
        "study_id": name, "out_dir": out,
        "variants": out / f"{name}_variants_GR38.txt",
        "assignments": out / f"{name}_assignments.parquet",
        "unscored": out / f"{name}_unscored_GR38.txt",
    }
    for template in cfg.get("after", []):
        command = template.format(**paths)
        say(f"[5 after] {command}")
        subprocess.run(command, shell=True, check=True)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="gwas2atlas", description="Fine-map one GWAS and write the atlas input tables")
    ap.add_argument("config", help="YAML file describing one GWAS")
    args = ap.parse_args(argv)
    cfg = yaml.safe_load(Path(args.config).read_text())
    preflight(cfg)
    out = Path(cfg["out_dir"])
    out.mkdir(parents=True, exist_ok=True)
    f = cfg.get("finemap", {})
    if f.get("method") == "polyfun":
        paths = sorted(p for pattern in f["results"] for p in glob.glob(pattern))
        if not paths:
            sys.exit(f"finemap.results matched no files: {f['results']}")
        finemapped = polyfun.read_results(paths, cfg.get("pip_min", 0.001))
        say(f"[3 finemap] read {len(finemapped):,} credible-set variants from {len(paths):,} PolyFun result files")
    else:
        df = stage_sumstats(cfg, out)
        table, df = stage_loci(cfg, out, df)
        finemapped = stage_finemap(cfg, out, table, df)
    stage_tables(cfg, out, finemapped)
    stage_after(cfg, out)


if __name__ == "__main__":
    main()
