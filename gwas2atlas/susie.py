import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

R_SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "susie_rss.R"


def susie_command(z_path, ld_path, n, out_prefix, max_causal=10, coverage=0.95, rscript="Rscript"):
    return [rscript, str(R_SCRIPT), str(z_path), str(ld_path), str(int(n)),
            str(max_causal), str(coverage), str(out_prefix)]


def run_susie(z, ld, n, work_prefix, **kwargs):
    z_path, ld_path = f"{work_prefix}.z.txt", f"{work_prefix}.ld.txt"
    np.savetxt(z_path, z)
    np.savetxt(ld_path, ld)
    subprocess.run(susie_command(z_path, ld_path, n, work_prefix, **kwargs), check=True)
    return read_susie(work_prefix)


def read_susie(prefix):
    fit = pd.read_csv(f"{prefix}.susie.tsv", sep="\t")
    with open(f"{prefix}.susie.lambda.txt") as fh:
        ld_mismatch = float(fh.read().strip())
    return fit.pip.to_numpy(), fit.cs.to_numpy(), ld_mismatch
