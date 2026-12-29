import gc
import json
import os
import re
import signal
import subprocess
import warnings
from importlib import metadata
from pathlib import Path

import numpy as np
import pandas as pd

R_SCRIPT = Path(__file__).with_name("susie_rss.R")
# what CUDA and its libraries say when a GPU has no memory left, besides PyTorch's own OutOfMemoryError
GPU_FULL = re.compile("out of memory|ALLOC_FAILED", re.IGNORECASE)


class FitError(RuntimeError):
    """SuSiE stopped on a locus."""


def signal_name(number):
    """The signal's name, for a message a reader can act on, or its number if Python does not know it."""
    try:
        return f"{signal.Signals(number).name} (signal {number})"
    except ValueError:
        return f"signal {number}"


def r_error(stderr):
    """R's error message, which it may spread over several lines, as one line."""
    lines = stderr.splitlines()
    start = next((i for i, x in enumerate(lines) if x.startswith("Error")), len(lines))
    body = []
    for x in lines[start:]:
        if x.startswith(("Execution halted", "In addition")):
            break
        body.append(x.strip())
    return " ".join(x for x in body if x)


def version(rscript="Rscript"):
    """The susieR version the given Rscript loads."""
    try:
        done = subprocess.run([rscript, "-e", 'cat(as.character(packageVersion("susieR")))'],
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    except OSError as e:
        raise RuntimeError(f"{rscript} cannot be run ({e.strerror}); finemap.engine: susier needs R with susieR, "
                           "and finemap.rscript when the Rscript to use is not on PATH") from e
    if done.returncode:
        raise RuntimeError(f"{rscript} cannot load susieR: {r_error(done.stderr) or done.stderr.strip()}")
    return done.stdout.strip()


def susie_command(z_path, ld_path, n, out_prefix, max_causal=10, coverage=0.95, rscript="Rscript",
                  prior_path=None, estimate_residual_variance=False, check_ld=True):
    return [rscript, str(R_SCRIPT), str(z_path), str(ld_path), str(int(n)),
            str(max_causal), str(coverage), str(out_prefix), str(prior_path or "none"),
            str(bool(estimate_residual_variance)).upper(), str(bool(check_ld)).upper()]


def run_susie(z, ld, n, work_prefix, prior_weights=None, **kwargs):
    """PIPs, credible-set numbers, the LD mismatch estimate (None if not checked) and whether the fit converged."""
    z_path, ld_path, prior_path = f"{work_prefix}.z.txt", f"{work_prefix}.ld.f32", None
    for old in (f"{work_prefix}.susie.tsv", f"{work_prefix}.susie.lambda.txt"):
        if os.path.exists(old):
            os.remove(old)
    np.savetxt(z_path, z)
    np.asarray(ld, dtype=np.float32).tofile(ld_path)
    if prior_weights is not None:
        prior_path = f"{work_prefix}.prior.txt"
        np.savetxt(prior_path, np.asarray(prior_weights) / np.sum(prior_weights))
    try:
        done = subprocess.run(susie_command(z_path, ld_path, n, work_prefix, prior_path=prior_path, **kwargs),
                              stderr=subprocess.PIPE, text=True)
    finally:
        os.remove(ld_path)
    message = r_error(done.stderr)
    # status 1 with an R error is SuSiE giving up on this locus; anything else (a kill, no susieR, no memory) stops the run
    if done.returncode == 1 and message and "cannot allocate" not in message:
        raise FitError(message)
    if done.returncode < 0:
        raise RuntimeError(f"Rscript was killed by {signal_name(-done.returncode)} on {work_prefix}"
                           f"{', which usually means the machine ran out of memory' if -done.returncode == signal.SIGKILL else ''}"
                           f"; a {len(z):,}-variant locus needs about {8 * len(z) ** 2 / 1e9:.1f} GB per copy of its LD matrix"
                           f"{': ' + message if message else ''}")
    if done.returncode:
        raise RuntimeError(f"Rscript exited with status {done.returncode} on {work_prefix}: "
                           f"{message or done.stderr.strip()[-2000:]}")
    if not os.path.exists(f"{work_prefix}.susie.tsv"):
        raise FitError("Rscript finished without writing its results")
    return read_susie(work_prefix)


def read_susie(prefix):
    fit = pd.read_csv(f"{prefix}.susie.tsv", sep="\t")
    with open(f"{prefix}.susie.lambda.txt") as fh:
        text = fh.read().strip()
    return fit.pip.to_numpy(), fit.cs.to_numpy(), None if text == "NA" else float(text), bool(fit.converged.all())


def torch_version():
    """susie-torch's release and, when pip installed it from a git commit, that commit."""
    try:
        import susie_torch
    except ImportError as e:
        raise RuntimeError(f"susie-torch cannot be loaded ({e}); reinstall gwas2atlas, or set finemap.engine: susier "
                           "to fit with susieR") from e
    try:
        origin = json.loads(metadata.distribution("susie-torch").read_text("direct_url.json") or "{}")
    except metadata.PackageNotFoundError:
        origin = {}
    commit = origin.get("vcs_info", {}).get("commit_id")
    return f"susie-torch {susie_torch.__version__}" + (f" at {commit[:12]}" if commit else "")


def torch_device(device=None):
    """The device susie-torch fits on: the one named, or a GPU when PyTorch finds one."""
    import torch

    found = torch.cuda.device_count() if torch.cuda.is_available() else 0
    if device is None:
        return "cuda" if found else "cpu"
    try:
        where = torch.device(device) if isinstance(device, str) else None
    except RuntimeError:
        where = None
    if where is None or where.type not in ("cpu", "cuda"):
        raise RuntimeError(f"finemap.device {device!r} is not a device the fits can run on; use cpu, cuda or cuda:N")
    if where.type == "cuda" and (where.index or 0) >= found:
        raise RuntimeError(f"finemap.device is {device}, but PyTorch finds " +
                           (f"{found} GPU{'s' if found > 1 else ''}, numbered from 0" if found else
                            "no NVIDIA GPU it can use; set it to cpu or leave it out"))
    return "cpu" if where.type == "cpu" else str(where)


def fit_torch(z, ld, n, prior_weights=None, max_causal=10, coverage=0.95, estimate_residual_variance=False,
              check_ld=True, device=None, dtype="float64", say=print):
    """What run_susie returns, fitted in this process by susie-torch with the R script's settings."""
    import susie_torch
    import torch

    # the R script reads its LD as float32 and its sample size as a whole number
    ld = np.asarray(ld, dtype=np.float32)
    prior = None if prior_weights is None else np.asarray(prior_weights) / np.sum(prior_weights)
    first = torch_device(device)

    def fit(where):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="IBSS algorithm did not converge")
            return susie_torch.fit(z, ld, int(n), L=max_causal, scaled_prior_variance=1e-4, prior_weights=prior,
                                   estimate_residual_variance=estimate_residual_variance, coverage=coverage,
                                   check_ld=check_ld, xcorr="unscaled", device=where, dtype=dtype)

    try:
        try:
            done = fit(first)
        except RuntimeError as e:
            if first == "cpu" or not (isinstance(e, torch.cuda.OutOfMemoryError) or GPU_FULL.search(str(e))):
                raise
            done = None
        # the refit starts once the except block has ended, which is when the failed fit lets go of its GPU memory
        if done is None:
            gc.collect()
            torch.cuda.empty_cache()
            say(f"the GPU ran out of memory on {len(z):,} variants; fitting them on the CPU")
            done = fit("cpu")
    except (susie_torch.FitError, torch.linalg.LinAlgError) as e:
        raise FitError(" ".join(str(e).split())) from e
    return done.pip, done.cs, done.s, done.converged
