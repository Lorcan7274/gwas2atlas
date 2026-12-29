import argparse
import glob
import hashlib
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd
import yaml

from . import abf, catalog, ld, loci, polyfun, sniff, sumstats, susie, tables

PACKAGE = Path(__file__).parent
FIT_CODE = ["abf.py", "ld.py", "loci.py", "polyfun.py", "run.py", "susie.py", "susie_rss.R"]
# settings that say where to find things or how to filter the results, never what a fit gives; the key names the engine itself
NOT_IN_FIT = {"ld_dir", "ld_url", "rscript", "plink", "max_ld_mismatch", "results", "engine", "device"}
NUMBERS = {"sumstats": ["n", "min_maf", "min_info"], "loci": ["p_threshold", "gap", "pad"],
           "finemap": ["max_causal", "coverage", "max_ld_mismatch", "prior_sd"], None: ["pip_min"]}
LISTS = {"finemap": ["priors", "results"], None: ["after"]}


def say(msg):
    print(f"{time.strftime('%H:%M:%S')} {msg}", flush=True)


def duration(seconds):
    m = round(seconds / 60)
    return f"{int(seconds)} s" if seconds < 60 else f"{m} min" if m < 60 else f"{m // 60} h {m % 60:02d} min"


def settle(cfg):
    """The config with text numbers (5e-8) made numbers, single strings and nulls made lists, and pip_min: null made 0."""
    for section, names in NUMBERS.items():
        block = cfg if section is None else cfg.get(section) or {}
        for k in names:
            if isinstance(block.get(k), str):
                try:
                    block[k] = float(block[k])
                except ValueError:
                    sys.exit(f"{k} should be a number, not {block[k]!r}")
    for section, names in LISTS.items():
        block = cfg if section is None else cfg.get(section) or {}
        for k in names:
            if isinstance(block.get(k), str):
                block[k] = [block[k]]
            elif k in block and block[k] is None:
                block[k] = []
    if "pip_min" in cfg and cfg["pip_min"] is None:
        cfg["pip_min"] = 0.0
    if "study_id" not in cfg and from_catalog(cfg):
        cfg["study_id"] = cfg["sumstats"].get("accession")
    cfg["study_id"] = str(cfg["study_id"])
    return cfg


def from_catalog(cfg):
    return (cfg.get("sumstats") or {}).get("source") == "gwas_catalog"


def method(cfg):
    return cfg.get("finemap", {}).get("method", "susie")


def engine(cfg):
    """susie-torch, unless the config asks for susieR or names the Rscript to run it with."""
    f = cfg.get("finemap", {})
    return f.get("engine", "susier" if "rscript" in f else "torch")


def sniff_priors(cfg):
    return "sniff" in cfg.get("finemap", {}).get("priors", [])


def uses_ukb_ld(cfg):
    return method(cfg) == "susie" and cfg.get("finemap", {}).get("ld") == "ukb"


def build_known(cfg):
    return method(cfg) == "polyfun" or cfg.get("finemap", {}).get("ld") == "ukb"


def ld_build(cfg):
    return cfg.get("finemap", {}).get("ld_build", "hg19" if build_known(cfg) else "hg38")


def preflight(cfg):
    if not cfg.get("genome_fasta") and not cfg.get("allow_unverified_alleles", False):
        sys.exit("genome_fasta is not set, so alleles cannot be checked against hg38. "
                 "Set it, or set allow_unverified_alleles: true to skip the check on purpose.")
    f = cfg.get("finemap", {})
    if method(cfg) != "polyfun":
        preflight_sumstats(cfg)
        preflight_sniff(cfg)
    if method(cfg) == "susie":
        preflight_engine(cfg)
        preflight_fit(cfg)
    if method(cfg) == "abf" and not from_catalog(cfg) and not {"beta", "se"} <= set(cfg["sumstats"]["columns"]):
        sys.exit("method: abf needs beta and se columns; Z-scores alone are not enough.")
    if cfg.get("output_chain") and "ld_build" not in f and not build_known(cfg):
        sys.exit("output_chain is set, but with a plink panel or method: abf the build of the fine-mapped positions "
                 "is not known. Set finemap.ld_build to hg19 to lift them, or to hg38 if they are on GRCh38 already.")
    if ld_build(cfg) != "hg38" and not cfg.get("output_chain"):
        sys.exit("The LD reference is not GRCh38, so the fine-mapped variants have to be lifted. "
                 "Set output_chain to a chain file such as hg19ToHg38.over.chain.gz.")
    files = [cfg.get("genome_fasta"), cfg.get("output_chain")]
    if method(cfg) == "polyfun":
        if not f.get("results"):
            sys.exit("method: polyfun needs finemap.results, the PolyFun output files to read.")
    else:
        s = cfg["sumstats"]
        files += [s["path"], s.get("chain"), cfg.get("loci", {}).get("file")]
        files += [p for p in f.get("priors", []) if "{" not in p and not sniff_priors(cfg)]
        if f.get("ld_bfile") and f.get("ld") != "ukb":
            files.append(f["ld_bfile"] + ".bed")
    missing = [str(p) for p in files if p and not os.path.exists(p)]
    if missing:
        sys.exit(f"These files do not exist: {', '.join(missing)}")
    chain = cfg.get("sumstats", {}).get("chain")
    if method(cfg) != "polyfun" and from_catalog(cfg) and chain and catalog.chain_source(chain) == "hg19":
        sys.exit(f"sumstats.chain {chain} lifts from GRCh37, but GWAS Catalog harmonised files are on GRCh38. "
                 "Use a GRCh38-to-GRCh37 chain such as hg38ToHg19.over.chain.gz.")
    for template in cfg.get("after", []):
        try:
            template.format(**after_paths(cfg, Path(cfg["out_dir"])))
        except (KeyError, IndexError, ValueError, AttributeError) as e:
            sys.exit(f"after command {template!r} cannot be filled in ({e}); write a literal brace as {{{{ or }}}}.")


def preflight_sumstats(cfg):
    s = cfg["sumstats"]
    if s.get("source") not in (None, "file", "gwas_catalog"):
        sys.exit(f"sumstats.source should be gwas_catalog or left out, not {s['source']!r}")
    if not from_catalog(cfg):
        return
    accession = str(s.get("accession", ""))
    if not re.fullmatch(r"GCST\d+", accession):
        sys.exit("sumstats.source: gwas_catalog needs sumstats.accession, the study's accession such as GCST90027158.")
    named = re.search(r"GCST\d+", Path(s["path"]).name)
    if named and named[0] != accession:
        sys.exit(f"sumstats.path {s['path']} names {named[0]}, but sumstats.accession is {accession}.")
    if "columns" in s or "n" in s:
        sys.exit("With source: gwas_catalog the columns and sample size come from the file and the GWAS Catalog; "
                 "remove sumstats.columns and sumstats.n.")
    if ld_build(cfg) == "hg19" and not s.get("chain"):
        sys.exit("GWAS Catalog harmonised files are on GRCh38 and UK Biobank LD is on GRCh37. Set sumstats.chain to a "
                 "GRCh38-to-GRCh37 chain such as hg38ToHg19.over.chain.gz, and output_chain to hg19ToHg38.over.chain.gz.")


def preflight_sniff(cfg):
    if not sniff_priors(cfg):
        return
    if cfg["finemap"]["priors"] != ["sniff"]:
        sys.exit("finemap.priors is either sniff or a list of prior files, not both.")
    if not uses_ukb_ld(cfg):
        sys.exit("priors: sniff needs method: susie with ld: ukb, because the Sniff annotations and PolyFun's LD "
                 "scores are for UK Biobank variants on GRCh37.")
    s = cfg.get("sniff") or {}
    absent = [f"sniff.{k}" for k in ("polyfun", "python", "annotations") if not s.get(k)]
    if absent:
        sys.exit(f"priors: sniff needs {', '.join(absent)}, as config/example.yaml shows.")
    scripts = [str(Path(s["polyfun"]) / n) for n in sniff.SCRIPTS if not (Path(s["polyfun"]) / n).exists()]
    if scripts:
        sys.exit(f"sniff.polyfun should be a checkout of PolyFun's sniff-paper branch, but it lacks {', '.join(scripts)}.")
    if not (os.path.isfile(s["python"]) and os.access(s["python"], os.X_OK)):
        sys.exit(f"sniff.python {s['python']} is not a program; give the python of PolyFun's own environment.")
    missing = sniff.missing_files(s["annotations"])
    if missing:
        sys.exit(f"sniff.annotations {s['annotations']} lacks {len(missing)} of the {len(sniff.needed())} files "
                 f"PolyFun needs, such as {missing[0]}. Run gwas2atlas-sniff-annotations {s['annotations']} "
                 "to download them.")


def preflight_engine(cfg):
    f = cfg.get("finemap", {})
    if engine(cfg) not in ("torch", "susier"):
        sys.exit(f"finemap.engine should be torch or susier, not {f['engine']!r}")
    if engine(cfg) == "torch" and "rscript" in f:
        sys.exit("finemap.rscript is set, but finemap.engine is torch, which does not use R. Remove one of them.")
    unused = [f"finemap.{k}" for k in ("device", "dtype") if k in f]
    if engine(cfg) == "susier" and unused:
        asked = "finemap.engine is susier" if "engine" in f else "finemap.rscript is set, so the fits run in susieR"
        sys.exit(f"{' and '.join(unused)} only {'apply' if len(unused) > 1 else 'applies'} to susie-torch, but {asked}. "
                 f"Remove {'them' if len(unused) > 1 else 'it'}, or remove finemap.{'engine' if 'engine' in f else 'rscript'} "
                 "to fit with susie-torch.")
    if f.get("dtype", "float64") not in ("float64", "float32"):
        sys.exit(f"finemap.dtype should be float64 or float32, not {f['dtype']!r}")


def preflight_fit(cfg):
    f = cfg.get("finemap", {})
    causal, coverage, estimate = f.get("max_causal", 10), f.get("coverage", 0.95), f.get("estimate_residual_variance", False)

    def number(x):
        return isinstance(x, (int, float)) and not isinstance(x, bool)

    if not number(causal) or causal < 1 or causal != int(causal):
        sys.exit(f"finemap.max_causal should be a whole number of at least 1, not {causal!r}")
    if not number(coverage) or not 0 < coverage <= 1:
        sys.exit(f"finemap.coverage should be above 0 and at most 1, not {coverage!r}")
    if not isinstance(estimate, bool):
        sys.exit(f"finemap.estimate_residual_variance should be true or false, not {estimate!r}")


def study_metadata(cfg, out):
    """The GWAS Catalog's record of the study, after checking that its ancestry suits the LD reference."""
    accession = cfg["sumstats"]["accession"]
    try:
        meta = catalog.fetch_study(accession, out)
    except ValueError as e:
        sys.exit(str(e))
    say(f"[0 study] {accession}: {meta['study'].get('disease_trait')}; discovery samples: "
        f"{catalog.describe_ancestry(meta['ancestries'])}")
    if uses_ukb_ld(cfg):
        try:
            catalog.check_ancestry(meta)
        except ValueError as e:
            if not cfg.get("allow_ancestry_mismatch", False):
                sys.exit(str(e))
            say(f"[0 study] allow_ancestry_mismatch is set, so UK Biobank LD is used anyway: {e}")
    cfg.setdefault("trait", meta["study"].get("disease_trait") or accession)
    return meta


def fingerprint(*parts):
    return hashlib.sha256(json.dumps(parts, sort_keys=True, default=str).encode()).hexdigest()[:16]


def stamp(path):
    if not path:
        return None
    st = os.stat(path)
    return [str(path), st.st_size, st.st_mtime_ns]


def code_hash(names):
    return fingerprint(*[hashlib.sha256((PACKAGE / n).read_bytes()).hexdigest() for n in names])


def stage_sumstats(cfg, out, meta=None):
    s = cfg["sumstats"]
    path, key_path = out / "sumstats.parquet", out / "sumstats.key"
    key = fingerprint(s, meta, stamp(s["path"]), stamp(s.get("chain")),
                      code_hash(["sumstats.py", "catalog.py", "run.py"]))
    if path.exists() and key_path.exists() and key_path.read_text() == key:
        say(f"[1 sumstats] reusing {path}")
        return pd.read_parquet(path), key
    if path.exists():
        say(f"[1 sumstats] {path} was made from other settings, another input or older code; rebuilding it")
    if meta is None:
        df = sumstats.load_sumstats(s["path"], s["columns"], n=s.get("n"), sep=s.get("sep", "\t"),
                                    min_maf=s.get("min_maf", 0.001), min_info=s.get("min_info", 0.6))
    else:
        try:
            df = catalog.load_sumstats(s["path"], meta, min_maf=s.get("min_maf", 0.001), min_info=s.get("min_info", 0.6))
        except ValueError as e:
            sys.exit(f"[1 sumstats] {e}")
        for note in df.attrs["notes"]:
            say(f"[1 sumstats] {note}")
    a = df.attrs
    say(f"[1 sumstats] {a['n_read']:,} rows read. Left out: {a['n_quality']:,} below min_maf or min_info or missing "
        f"those values, {a['n_invalid']:,} off chromosomes 1 to 22 or with an invalid allele or effect, "
        f"{a['n_repeated']:,} listed more than once with different statistics")
    if s.get("chain"):
        lifted = sumstats.liftover(df, s["chain"])
        say(f"[1 sumstats] lifted to {ld_build(cfg)} with {s['chain']}; could not be lifted: "
            f"{lifted.attrs['n_unlifted']:,}; left out because two positions landed on one: {lifted.attrs['n_clashing']:,}")
        df = sumstats.clean(lifted)
    if df.empty:
        sys.exit("[1 sumstats] no variant is left; check the chromosome labels, the column mapping and the filters")
    key_path.unlink(missing_ok=True)
    df.to_parquet(path, index=False)
    key_path.write_text(key)
    say(f"[1 sumstats] {len(df):,} variants -> {path}")
    return df, key


def stage_priors(cfg, out, df, data_key):
    """Sniff priors for this GWAS from PolyFun, which then take the place of finemap.priors."""
    s, sm = cfg["sniff"], cfg["sumstats"]
    maf, info = sm.get("min_maf", 0.001) or 0, sm.get("min_info", 0.6) or 0
    scripts = [hashlib.sha256((Path(s["polyfun"]) / n).read_bytes()).hexdigest() for n in sniff.SCRIPTS]
    annotations = [stamp(Path(s["annotations"]) / n) for n in sniff.needed()]
    key = fingerprint(data_key, s, maf, info, annotations, scripts, code_hash(["sniff.py"]))
    try:
        template = sniff.compute_priors(df, s, out / "sniff", cfg["finemap"]["ld_dir"], key, maf, info, say=say)
    except RuntimeError as e:
        sys.exit(f"[1 priors] {e}")
    cfg["finemap"]["priors"] = [template]
    say(f"[1 priors] Sniff priors -> {template}")


def stage_loci(cfg, out, df):
    c, f = cfg.get("loci", {}), cfg.get("finemap", {})
    p = c.get("p_threshold", 5e-8)
    if uses_ukb_ld(cfg):
        df = loci.drop_regions(df, f.get("exclude", loci.LONG_RANGE_LD_HG19))
    if c.get("file"):
        try:
            table = loci.read_loci(c["file"])
        except ValueError as e:
            sys.exit(str(e))
    elif uses_ukb_ld(cfg):
        table = loci.define_windows(df, p)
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
    n_before = len(g)
    if n_before < (1 if method(cfg) == "abf" else 2):
        left_out = f.get("exclude", loci.LONG_RANGE_LD_HG19) if uses_ukb_ld(cfg) else []
        where = ("outside the regions left out for long-range LD" if loci.overlaps(locus, left_out)
                 else "in the summary statistics")
        few = "no variants" if method(cfg) == "abf" else "fewer than two variants"
        say(f"[3 finemap] locus {locus.locus_id}: {few} {where}, skipped")
        return None
    if method(cfg) == "abf":
        pip = abf.abf_pips(g.beta, g.se, f.get("prior_sd", 0.2))
        cs = pd.Series(abf.credible_set(pip, coverage), index=g.index).map({True: 1})
        return g.assign(pip=pip, cs=cs, ld_mismatch=float("nan"), converged=True)
    prefix = str(work / f"locus_{locus.locus_id}")
    g, r = load_ld(f, prefix, locus, g)
    if g is None:
        say(f"[3 finemap] locus {locus.locus_id}: the LD reference does not cover this region, skipped")
        return None
    found, priors, note = len(g), None, ""
    if f.get("priors"):
        paths = tuple(p.format(chrom=locus.chrom) for p in f["priors"])
        table = polyfun.read_priors(paths, locus.chrom)
        if table.empty:
            sys.exit(f"[3 finemap] the prior files hold no variant on chromosome {locus.chrom}: {', '.join(paths)}")
        keep = polyfun.attach_priors(g.assign(_i=range(len(g))), table)
        g, r, priors = keep.drop(columns="_i"), r[keep._i.to_numpy()][:, keep._i.to_numpy()], keep.prior.to_numpy()
        note = f", {len(g):,} of them with a prior"
    say(f"[3 finemap] locus {locus.locus_id}: {found:,} of {n_before:,} variants are in the LD reference{note}")
    if len(g) < 2:
        return None
    settings = dict(prior_weights=priors, max_causal=f.get("max_causal", 10), coverage=coverage,
                    estimate_residual_variance=f.get("estimate_residual_variance", False),
                    check_ld=f.get("max_ld_mismatch", 0.2) is not None)
    if engine(cfg) == "susier":
        fit = susie.run_susie(g.z_panel.to_numpy(), r, g.n.median(), prefix, rscript=f.get("rscript", "Rscript"), **settings)
    else:
        fit = susie.fit_torch(g.z_panel.to_numpy(), r, g.n.median(), device=f.get("device"),
                              dtype=f.get("dtype", "float64"), **settings,
                              say=lambda note: say(f"[3 finemap] locus {locus.locus_id}: {note}"))
    pip, cs, mismatch, converged = fit
    return g.assign(pip=pip, cs=cs, ld_mismatch=float("nan") if mismatch is None else mismatch, converged=converged)


def locus_key(cfg, data_key, locus, tool=None):
    f = cfg.get("finemap", {})
    settings = {k: v for k, v in f.items() if k not in NOT_IN_FIT}
    settings["check_ld"] = f.get("max_ld_mismatch", 0.2) is not None
    priors = [stamp(p.format(chrom=locus.chrom)) for p in f.get("priors", [])]
    panel = stamp(f["ld_bfile"] + ".bed") if f.get("ld_bfile") and f.get("ld") != "ukb" else None
    return fingerprint(data_key, settings, priors, panel, [locus.chrom, locus.start, locus.end], code_hash(FIT_CODE), tool)


def stage_finemap(cfg, out, table, df, data_key, tool=None):
    work = out / "finemap"
    work.mkdir(exist_ok=True)
    limit = cfg.get("finemap", {}).get("max_ld_mismatch", 0.2)
    parts, left_out, reused = [], [], 0
    start, fitting, fitted = time.monotonic(), 0.0, 0
    for i, locus in enumerate(table.itertuples()):
        left = f", about {duration(fitting / fitted * (len(table) - i))} left" if fitted else ""
        say(f"[3 finemap] region {i + 1} of {len(table)} (locus {locus.locus_id}), "
            f"{duration(time.monotonic() - start)} elapsed{left}")
        done, key_path = work / f"locus_{locus.locus_id}.parquet", work / f"locus_{locus.locus_id}.key"
        key = locus_key(cfg, data_key, locus, tool)
        again = done.exists() and key_path.exists() and key_path.read_text() == key
        if again:
            fm = pd.read_parquet(done)
        else:
            began = time.monotonic()
            try:
                fm = finemap_locus(cfg, work, locus, loci.in_locus(df, locus))
            except susie.FitError as e:
                left_out.append((locus.locus_id, f"SuSiE stopped: {e}"))
                continue
            finally:
                fitting, fitted = fitting + time.monotonic() - began, fitted + 1
            if fm is None:
                continue
            if method(cfg) == "susie":
                s = fm.ld_mismatch.iloc[0]
                say(f"[3 finemap] locus {locus.locus_id}: " + ("" if pd.isna(s) else f"s = {s:.2f}, ")
                    + f"{fm.cs.nunique()} credible sets")
            fm = fm.assign(locus_id=locus.locus_id, from_centre=(fm.pos - (locus.start + locus.end) / 2).abs())
            key_path.unlink(missing_ok=True)
            fm.to_parquet(done, index=False)
            key_path.write_text(key)
        s = fm.ld_mismatch.iloc[0]
        if limit is not None and not pd.isna(s) and s > limit:
            left_out.append((locus.locus_id, f"Z-scores disagree with the LD reference (s = {s:.2f})"))
            continue
        if not fm.converged.iloc[0]:
            say(f"[3 finemap] locus {locus.locus_id}: SuSiE did not converge, so its PIPs and credible sets may be wrong")
        reused += again
        parts.append(fm.drop(columns="converged"))
    for locus_id, why in left_out:
        say(f"[3 finemap] locus {locus_id} left out: {why}")
    say(f"[3 finemap] {len(parts):,} loci fine-mapped, {reused:,} of them reused from an earlier run with the same "
        f"settings and input; {len(left_out):,} left out")
    if not parts:
        if len(table):
            sys.exit("[3 finemap] no region could be fine-mapped; the lines above say why")
        return df.iloc[0:0].assign(pip=pd.Series(dtype=float), cs=pd.Series(dtype=float), locus_id=None)
    return merge_windows(parts)


def merge_windows(parts):
    """One row per variant: its result from the window it sits nearest the middle of, with each credible set kept whole."""
    both = pd.concat(parts, ignore_index=True)
    both["_variant"] = both.groupby(sumstats.KEY, sort=False).ngroup()
    home = both.sort_values("from_centre", kind="stable").drop_duplicates("_variant")
    members = both[both.cs.notna()]
    tops = members.loc[members.groupby(["locus_id", "cs"]).pip.idxmax()]
    # at-home sets first, then sets whose top its home window also puts in a set; a later overlapping set is dropped
    at_home = tops.index.isin(home.index)
    backed = tops._variant.map(home.set_index("_variant").cs).notna().to_numpy()
    leads = tops.assign(_later=~at_home)[at_home | backed].sort_values(["_later", "from_centre"], kind="stable")
    whole, taken = [], set()
    for lead in leads.itertuples():
        rows = members[(members.locus_id == lead.locus_id) & (members.cs == lead.cs)]
        if taken.isdisjoint(rows._variant):
            whole.append(rows)
            taken.update(rows._variant)
    counted = {(r.locus_id.iloc[0], r.cs.iloc[0]) for r in whole}
    contested = set(zip(leads.locus_id, leads.cs))
    for top, variant in zip(tops.itertuples(), tops._variant):
        if (top.locus_id, top.cs) in counted or variant in taken:
            continue
        where = f"({top.chrom}:{top.pos}, PIP {top.pip:.3f})"
        why = (f"it shares variants with a set counted before it, and its top variant {where} is in no set"
               if (top.locus_id, top.cs) in contested else
               f"the window its top variant {where} sits nearest the middle of put that variant in no set")
        say(f"[3 finemap] credible set {int(top.cs)} of {top.locus_id} left out: {why}")
    rest = home[~home._variant.isin(taken)].assign(cs=float("nan"))
    return pd.concat(whole + [rest]).sort_index().drop(columns="_variant").reset_index(drop=True)


def to_hg38(cfg, kept):
    if cfg.get("output_chain") and ld_build(cfg) != "hg38":
        lifted = sumstats.liftover(kept, cfg["output_chain"])
        say(f"[4 tables] lifted to GRCh38 with {cfg['output_chain']}; could not be lifted: {lifted.attrs['n_unlifted']:,}; "
            f"left out because two positions landed on one: {lifted.attrs['n_clashing']:,}")
        if len(kept) and lifted.empty:
            sys.exit("[4 tables] no variant could be lifted; check that the chain file names the same chromosomes")
        kept = lifted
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


def after_paths(cfg, out):
    name = cfg["study_id"]
    return {
        "study_id": name, "out_dir": out,
        "variants": out / f"{name}_variants_GR38.txt",
        "assignments": out / f"{name}_assignments.parquet",
        "unscored": out / f"{name}_unscored_GR38.txt",
    }


def stage_after(cfg, out):
    for template in cfg.get("after", []):
        command = template.format(**after_paths(cfg, out))
        say(f"[5 after] {command}")
        subprocess.run(command, shell=True, check=True)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="gwas2atlas", description="Fine-map one GWAS and write the atlas input tables")
    ap.add_argument("config", help="YAML file describing one GWAS")
    args = ap.parse_args(argv)
    cfg = settle(yaml.safe_load(Path(args.config).read_text()))
    preflight(cfg)
    out = Path(cfg["out_dir"])
    out.mkdir(parents=True, exist_ok=True)
    f = cfg.get("finemap", {})
    if method(cfg) == "polyfun":
        paths = sorted({p for pattern in f["results"] for p in glob.glob(pattern)})
        if not paths:
            sys.exit(f"finemap.results matched no files: {f['results']}")
        try:
            rows = polyfun.read_results(paths)
        except ValueError as e:
            sys.exit(str(e))
        rows["chrom"] = sumstats.chrom_label(rows.chrom)
        rows = rows[rows.chrom.isin(sumstats.AUTOSOMES)]
        if rows.from_centre.isna().any() and rows.duplicated(sumstats.KEY).any():
            sys.exit("Some variants are in more than one PolyFun result file, and the files have no "
                     "DISTANCE_FROM_CENTER column to choose between them.")
        finemapped = merge_windows([rows.fillna({"from_centre": 0.0})])
        say(f"[3 finemap] read {len(paths):,} PolyFun result files: {finemapped.cs.notna().sum():,} "
            f"credible-set variants on chromosomes 1 to 22")
    else:
        tool, where, meta = None, "", study_metadata(cfg, out) if from_catalog(cfg) else None
        if method(cfg) == "susie":
            try:
                if engine(cfg) == "susier":
                    tool = f"susieR {susie.version(f.get('rscript', 'Rscript'))}"
                else:
                    tool = susie.torch_version()
                    where = f" on {susie.torch_device(f.get('device'))} in {f.get('dtype', 'float64')}"
            except RuntimeError as e:
                sys.exit(str(e))
        df, data_key = stage_sumstats(cfg, out, meta)
        if sniff_priors(cfg):
            stage_priors(cfg, out, df, data_key)
        table, df = stage_loci(cfg, out, df)
        if tool:
            say(f"[3 finemap] fitting with {tool}{where}")
        finemapped = stage_finemap(cfg, out, table, df, data_key, tool)
    stage_tables(cfg, out, finemapped)
    stage_after(cfg, out)


if __name__ == "__main__":
    main()
