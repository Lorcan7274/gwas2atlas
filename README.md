# gwas2atlas

gwas2atlas fine-maps one GWAS from its summary statistics and writes the two
tables that the Cherimoya cell-type atlas pipeline takes as input. Without
it, the atlas pipeline can use only GWAS that Open Targets has already
fine-mapped. The fine-mapping follows
[Srivastava et al. (2025)](https://doi.org/10.1101/2025.07.09.663936): SuSiE
on UK Biobank linkage disequilibrium (LD), with PolyFun's priors if you have
them.

## Install

```bash
pip install -e ".[genome,test]"
```

You also need R with `susieR`. The `plink` option needs `plink` 1.9.

## Run

```bash
gwas2atlas config/example.yaml
```

Copy `config/example.yaml` and edit it for your GWAS; its comments explain
the settings. A rerun continues where the last run stopped.

On Slurm, run `sbatch scripts/gwas2atlas.sbatch config/my_gwas.yaml` and set
`SETUP` to the command that loads your environment.

## What it does

1. Cleans the summary statistics and computes Z-scores.
2. Finds the regions that hold a genome-wide significant variant.
3. Fine-maps each region with SuSiE.
4. Lifts the variants in credible sets to GRCh38 and writes the two tables.
5. Runs the shell commands listed under `after`, such as the job that scores
   the variants.

## Where LD comes from

Choose one under `finemap`:

| Setting | LD source | Use it when |
|---|---|---|
| `ld: ukb` | UK Biobank LD, downloaded per 3 Mb window | the GWAS is European-ancestry; this is the paper's set-up |
| `ld: ukb` with `priors` | the same, weighted by PolyFun's per-SNP priors | you have run PolyFun to estimate priors |
| `method: polyfun` | none; reads PolyFun's results | PolyFun has already fine-mapped the GWAS |
| `ld_bfile` | a `plink` panel, such as one from `scripts/build_1000g_panel.sh` | UK Biobank LD does not fit the ancestry |
| `method: abf` | none; assumes one causal variant per region | you want a quick check |

The paper's own results for 15 UK Biobank traits are public in PolyFun's
format at `gs://seqnn-share/sniff/sniff_results_ukb_15/`.

## Output

| File | Contents |
|---|---|
| `<study_id>_variants_GR38.txt` | one row per variant, for the scorer |
| `<study_id>_assignments.parquet` | one row per variant in a credible set, with its posterior inclusion probability (PIP), for enrichment |
| `<study_id>_unscored_GR38.txt` | the variants missing from `scored_variants`, if you set it |

The columns match the tables the atlas pipeline builds from Open Targets.

## Things to know

- UK Biobank LD uses GRCh37. Give the summary statistics in GRCh37, or set
  `sumstats.chain` to lift them. `output_chain` lifts the results to GRCh38.
- `genome_fasta` must be GRCh38. The command uses it to make `ref` the
  reference base, which fixes the sign of every effect.
- Indels are fine-mapped but left out of the tables, because the atlas scorer
  takes only single-base changes.
- The command drops a region, and reports it, when the Z-scores disagree
  with the LD reference by more than `max_ld_mismatch`.
- `estimate_residual_variance` is off by default. PolyFun turns it on, so
  turn it on for a UK Biobank GWAS.
- A window of 14,642 variants needed more than 15 GB of memory, and
  full-size windows are larger. The Slurm script asks for 64 GB, which is
  untested.
- Treat small `plink` panels with care. A panel of 525 samples returned
  8 credible sets at one locus, and UK Biobank LD supported none of them.

## Status

On the same inputs, the fine-mapping gives the same PIPs and credible sets as
PolyFun's `finemapper.py` when `estimate_residual_variance` is on. It has run
only on chromosome 22, on a 15 GB machine. A cluster run, a whole genome and
the paper's frequency floor of 0.001 are untested.

## Tests

```bash
pytest
```
