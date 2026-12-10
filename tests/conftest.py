import numpy as np
import pandas as pd
import pytest


@pytest.fixture
def toy_sumstats():
    rng = np.random.default_rng(7)
    rows = []
    for chrom, centre, causal_z in (("1", 1_000_000, 9.0), ("2", 5_000_000, -8.0)):
        pos = centre + np.arange(-200, 201) * 1000
        z = rng.standard_normal(len(pos)) + causal_z * 0.97 ** np.abs(np.arange(-200, 201))
        rows.append(pd.DataFrame({"chrom": chrom, "pos": pos, "z": z}))
    quiet = pd.DataFrame({"chrom": "3", "pos": 2_000_000 + np.arange(300) * 1000,
                          "z": rng.standard_normal(300)})
    df = pd.concat(rows + [quiet], ignore_index=True)
    df["ref"], df["alt"], df["se"], df["n"] = "A", "G", 0.01, 100_000
    df["beta"] = df.z * df.se
    return df
