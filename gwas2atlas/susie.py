import os
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

R_SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "susie_rss.R"


def susie_command(z_path, ld_path, n, out_prefix, max_causal=10, coverage=0.95, rscript="Rscript",
                  prior_path=None, estimate_residual_variance=False, check_ld=True):
    return [rscript, str(R_SCRIPT), str(z_path), str(ld_path), str(int(n)),
            str(max_causal), str(coverage), str(out_prefix), str(prior_path or "none"),
            str(bool(estimate_residual_variance)).upper(), str(bool(check_ld)).upper()]


def run_susie(z, ld, n, work_prefix, prior_weights=None, **kwargs):
    z_path, ld_path, prior_path = f"{work_prefix}.z.txt", f"{work_prefix}.ld.f32", None
    np.savetxt(z_path, z)
    np.asarray(ld, dtype=np.float32).tofile(ld_path)
    if prior_weights is not None:
        prior_path = f"{work_prefix}.prior.txt"
        np.savetxt(prior_path, np.asarray(prior_weights) / np.sum(prior_weights))
    try:
        subprocess.run(susie_command(z_path, ld_path, n, work_prefix, prior_path=prior_path, **kwargs), check=True)
    finally:
        os.remove(ld_path)
    return read_susie(work_prefix)


def read_susie(prefix):
    fit = pd.read_csv(f"{prefix}.susie.tsv", sep="\t")
    with open(f"{prefix}.susie.lambda.txt") as fh:
        text = fh.read().strip()
    return fit.pip.to_numpy(), fit.cs.to_numpy(), None if text == "NA" else float(text)
