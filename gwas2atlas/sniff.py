import argparse
import base64
import hashlib
import json
import os
import resource
import shutil
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

BUCKET = "seqnn-share"
FOLDERS = ["sniff/processed_baselineLF_parquets/", "sniff/processed_borzoi_parquets/"]
LISTING = "https://storage.googleapis.com/storage/v1/b/{bucket}/o?prefix={prefix}&fields=items(name,size,md5Hash),nextPageToken"
DOWNLOAD = "https://storage.googleapis.com/{bucket}/{name}"
ANNOTATIONS = ["baselineLF2.2.UKB.", "borzoi."]
WEIGHTS = "weights.UKB."
CHROMS = range(1, 23)
OUTPUT = "polyfun"
SCRIPTS = ["munge_polyfun_sumstats.py", "polyfun.py"]


def needed():
    """The published files PolyFun's three stages read, one set per chromosome."""
    names = []
    for c in CHROMS:
        for prefix in ANNOTATIONS:
            names += [f"{prefix}{c}.annot.parquet", f"{prefix}{c}.l2.ldscore.parquet", f"{prefix}{c}.l2.M"]
        names.append(f"{WEIGHTS}{c}.l2.ldscore.parquet")
    return names


def missing_files(directory):
    return [n for n in needed() if not (Path(directory) / n).exists()]


def get_json(url):
    with urllib.request.urlopen(url, timeout=60) as response:
        return json.load(response)


def list_objects(prefix):
    items, token = [], None
    while True:
        url = LISTING.format(bucket=BUCKET, prefix=urllib.parse.quote(prefix, safe=""))
        page = get_json(url + (f"&pageToken={urllib.parse.quote(token)}" if token else ""))
        items += page.get("items", [])
        token = page.get("nextPageToken")
        if not token:
            return items


def download(url, target, size, md5):
    """Fetch url to target through a .part file, keeping it only if its size and MD5 match the bucket's."""
    part = target.with_name(target.name + ".part")
    digest = hashlib.md5()
    with urllib.request.urlopen(url, timeout=120) as response, open(part, "wb") as fh:
        while chunk := response.read(1 << 22):
            digest.update(chunk)
            fh.write(chunk)
    got, got_size = base64.b64encode(digest.digest()).decode(), part.stat().st_size
    if got_size != size or got != md5:
        part.unlink()
        raise ValueError(f"{url} arrived damaged: {got_size} bytes with MD5 {got}, where the bucket lists "
                         f"{size} bytes with MD5 {md5}")
    part.rename(target)


def fetch_annotations(directory, say=print):
    """Download the published Sniff and baseline-LF annotations, LD scores and weights once; files already there are kept."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    objects = {item["name"].rsplit("/", 1)[1]: item for folder in FOLDERS for item in list_objects(folder)}
    absent = [n for n in needed() if n not in objects]
    if absent:
        raise ValueError(f"the Sniff bucket gs://{BUCKET} lacks {len(absent)} of the files PolyFun needs, "
                         f"such as {absent[0]}")
    todo = [n for n in needed() if not ((directory / n).exists()
                                        and (directory / n).stat().st_size == int(objects[n]["size"]))]
    total = sum(int(objects[n]["size"]) for n in todo)
    say(f"{len(needed()) - len(todo)} of {len(needed())} files are already in {directory}; "
        f"downloading {len(todo)}, {total / 1e9:.1f} GB")
    start, done = time.monotonic(), 0
    for i, name in enumerate(todo, 1):
        item = objects[name]
        download(DOWNLOAD.format(bucket=BUCKET, name=item["name"]), directory / name, int(item["size"]), item["md5Hash"])
        done += int(item["size"])
        say(f"{i} of {len(todo)}: {name}, {done / 1e9:.1f} of {total / 1e9:.1f} GB in "
            f"{time.monotonic() - start:.0f} s")
    return todo


def fetch_main(argv=None):
    ap = argparse.ArgumentParser(prog="gwas2atlas-sniff-annotations",
                                 description="Download the published annotations and LD scores that Sniff priors need")
    ap.add_argument("directory", help="where to keep them; give the same directory as sniff.annotations in each config")
    args = ap.parse_args(argv)
    try:
        fetch_annotations(args.directory)
    except (ValueError, OSError) as e:
        sys.exit(str(e))
    size = sum((Path(args.directory) / n).stat().st_size for n in needed())
    print(f"all {len(needed())} files are in {args.directory}, {size / 1e9:.1f} GB")


def munge_input(df):
    """The summary statistics as munge_polyfun_sumstats.py reads them, with A1 the effect allele."""
    out = pd.DataFrame({
        "SNP": df.chrom + ":" + df.pos.astype(str) + ":" + df.ref + ":" + df.alt,
        "CHR": df.chrom.astype(int), "BP": df.pos.astype(np.int64), "A1": df.alt, "A2": df.ref, "Z": df.z, "N": df.n,
    })
    if "maf" in df:
        out["MAF"] = df.maf
    elif "eaf" in df:
        out["MAF"] = np.minimum(df.eaf, 1 - df.eaf)
    if "info" in df:
        out["INFO"] = df["info"]
    return out


def prior_files(work):
    return [Path(work) / f"{OUTPUT}.{c}.snpvar_constrained.gz" for c in CHROMS]


def stages(s, work, ld_dir, min_maf, min_info):
    """PolyFun's commands for one GWAS, in order: munging, the three prior stages, stage 2 one chromosome at a time."""
    python, polyfun = s["python"], Path(s["polyfun"])
    annotations = Path(s["annotations"])
    munged, prefix = str(work / "sumstats_munged.parquet"), str(work / OUTPUT)
    ref_ld = ",".join(str(annotations / p) for p in ANNOTATIONS)
    weights = str(annotations / WEIGHTS)
    run = [python, str(polyfun / "polyfun.py"), "--output-prefix", prefix, "--allow-missing"]
    out = [("munge", [python, str(polyfun / "munge_polyfun_sumstats.py"), "--sumstats", str(work / "sumstats.tsv.gz"),
                      "--out", munged, "--min-maf", str(min_maf), "--min-info", str(min_info)]),
           ("h2_L2", run + ["--compute-h2-L2", "--sumstats", munged, "--ref-ld-chr", ref_ld, "--w-ld-chr", weights])]
    out += [(f"ldscores_chr{c}", run + ["--compute-ldscores", "--ld-ukb", "--ld-dir", str(ld_dir), "--chr", str(c)])
            for c in CHROMS]
    out.append(("h2_bins", run + ["--compute-h2-bins", "--sumstats", munged, "--w-ld-chr", weights]))
    return out


def run_stage(name, command, work, env):
    """Run one PolyFun command with its output in work/<name>.log; True if it ran, False if an earlier run finished it."""
    done = work / f"{name}.done"
    if done.exists():
        return False
    start = time.monotonic()
    with open(work / f"{name}.log", "w") as fh:
        code = subprocess.run(command, stdout=fh, stderr=subprocess.STDOUT, env=env, cwd=work).returncode
    if code:
        raise RuntimeError(f"PolyFun's {name} step stopped with exit code {code}; its output is in {work / f'{name}.log'}")
    done.write_text(f"{time.monotonic() - start:.0f}\n")
    return True


def compute_priors(df, s, work, ld_dir, key, min_maf=0.001, min_info=0.6, say=print):
    """Sniff priors for one GWAS; reruns with the same key resume from the first unfinished step."""
    work = Path(work)
    key_path = work / "inputs.key"
    if work.exists() and not (key_path.exists() and key_path.read_text() == key):
        say(f"[1 priors] {work} was made from other summary statistics or settings; starting again")
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    Path(ld_dir).mkdir(parents=True, exist_ok=True)
    if not key_path.exists():
        munge_input(df).to_csv(work / "sumstats.tsv.gz", sep="\t", index=False)
        key_path.write_text(key)
    env = dict(os.environ, PATH=str(Path(s["python"]).parent) + os.pathsep + os.environ.get("PATH", ""))
    plan = stages(s, work, ld_dir, min_maf, min_info)
    start = time.monotonic()
    if all((work / f"{name}.done").exists() for name, _ in plan):
        say(f"[1 priors] reusing the priors in {work}")
    for i, (name, command) in enumerate(plan, 1):
        if not (work / f"{name}.done").exists():
            say(f"[1 priors] PolyFun step {i} of {len(plan)}: {name}, {time.monotonic() - start:.0f} s elapsed")
        if run_stage(name, command, work, env):
            peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1e6
            say(f"[1 priors] {name} took {(work / f'{name}.done').read_text().strip()} s; "
                f"largest PolyFun process so far {peak:.1f} GB")
    absent = [str(p) for p in prior_files(work) if not p.exists()]
    if absent:
        raise RuntimeError(f"PolyFun finished without writing {', '.join(absent[:2])}")
    return str(work / f"{OUTPUT}.{{chrom}}.snpvar_constrained.gz")
