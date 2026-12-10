import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd
import yaml

from . import abf, ld, loci, sumstats, susie, tables


def say(msg):
    print(msg, flush=True)


def stage_sumstats(cfg, out):
    path = out / "sumstats.parquet"
    if path.exists():
        say(f"[1 sumstats] reusing {path}")
        return pd.read_parquet(path)
    s = cfg["sumstats"]
    df = sumstats.load_sumstats(s["path"], s["columns"], n=s.get("n"), sep=s.get("sep", "\t"))
    chain = s.get("chain")
    if chain:
        df = sumstats.liftover(df, chain)
        say(f"[1 sumstats] lifted to GRCh38 with {chain}; could not be lifted: {df.attrs['n_unlifted']:,}")
    fasta = cfg.get("genome_fasta")
    if fasta:
        df = sumstats.orient_to_reference(df, fasta)
        say(f"[1 sumstats] alleles swapped to match hg38: {df.attrs['n_swapped']:,}; "
            f"dropped, neither allele matches: {df.attrs['n_dropped']:,}")
    elif not cfg.get("allow_unverified_alleles", False):
        sys.exit("genome_fasta is not set, so alleles cannot be checked against hg38. "
                 "Set it, or set allow_unverified_alleles: true to skip the check on purpose.")
    df.to_parquet(path, index=False)
    say(f"[1 sumstats] {len(df):,} variants -> {path}")
    return df


def stage_loci(cfg, out, df):
    c = cfg.get("loci", {})
    table = loci.define_loci(df, c.get("p_threshold", 5e-8), c.get("gap", 250_000), c.get("pad", 250_000))
    table.to_csv(out / "loci.tsv", sep="\t", index=False)
    say(f"[2 loci] {len(table):,} loci -> {out / 'loci.tsv'}")
    return table, loci.assign_loci(df, table)


def finemap_locus(cfg, work, locus, g):
    f = cfg.get("finemap", {})
    coverage = f.get("coverage", 0.95)
    if f.get("method", "susie") == "abf":
        pip = abf.abf_pips(g.beta, g.se, f.get("prior_sd", 0.2))
        return g.assign(pip=pip, cs=pd.Series(abf.credible_set(pip, coverage), index=g.index).map({True: 1})), None
    prefix = str(work / f"locus_{locus.locus_id}")
    subprocess.run(ld.plink_command(f["ld_bfile"], locus, prefix, ld.find_plink(f.get("plink"))),
                   check=True, stdout=subprocess.DEVNULL)
    n_before = len(g)
    g, r = ld.align_to_panel(g, ld.read_bim(prefix + ".bim"), ld.read_square(prefix + ".ld.gz"))
    say(f"[3 finemap] locus {locus.locus_id}: {len(g):,} of {n_before:,} variants are in the LD panel")
    if len(g) < 2:
        return g.assign(pip=float("nan"), cs=float("nan")).iloc[0:0], None
    pip, cs, mismatch = susie.run_susie(
        g.z_panel.to_numpy(), r, g.n.median(), prefix,
        max_causal=f.get("max_causal", 10), coverage=coverage, rscript=f.get("rscript", "Rscript"))
    return g.assign(pip=pip, cs=cs), mismatch


def stage_finemap(cfg, out, table, in_loci):
    work = out / "finemap"
    work.mkdir(exist_ok=True)
    limit = cfg.get("finemap", {}).get("max_ld_mismatch", 0.2)
    parts, flagged = [], []
    for locus in table.itertuples():
        done = work / f"locus_{locus.locus_id}.parquet"
        if done.exists():
            parts.append(pd.read_parquet(done))
            continue
        fm, mismatch = finemap_locus(cfg, work, locus, in_loci[in_loci.locus_id == locus.locus_id])
        if mismatch is not None and mismatch > limit:
            flagged.append((locus.locus_id, mismatch))
            continue
        if mismatch is not None:
            say(f"[3 finemap] locus {locus.locus_id}: s = {mismatch:.2f}, {fm.cs.nunique()} credible sets")
        fm.to_parquet(done, index=False)
        parts.append(fm)
    for locus_id, mismatch in flagged:
        say(f"[3 finemap] locus {locus_id} left out: Z-scores disagree with the LD panel (s = {mismatch:.2f})")
    say(f"[3 finemap] {len(parts):,} loci fine-mapped, {len(flagged):,} left out")
    if not parts:
        return in_loci.iloc[0:0].assign(pip=pd.Series(dtype=float), cs=pd.Series(dtype=float))
    return pd.concat(parts, ignore_index=True)


def stage_tables(cfg, out, finemapped):
    kept, assignments = tables.build_assignments(
        finemapped, cfg["study_id"], cfg["trait"], cfg.get("pip_min", 0.001))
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
    out = Path(cfg["out_dir"])
    out.mkdir(parents=True, exist_ok=True)
    df = stage_sumstats(cfg, out)
    table, in_loci = stage_loci(cfg, out, df)
    stage_tables(cfg, out, stage_finemap(cfg, out, table, in_loci))
    stage_after(cfg, out)


if __name__ == "__main__":
    main()
