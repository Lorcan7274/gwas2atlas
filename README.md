# gwas2atlas

gwas2atlas fine-maps one GWAS from its summary statistics and writes the two
tables that the Cherimoya cell-type atlas pipeline takes as input. Without
it, the atlas pipeline can use only GWAS that Open Targets has already
fine-mapped. The fine-mapping follows
[Srivastava et al. (2025)](https://doi.org/10.1101/2025.07.09.663936): SuSiE
on UK Biobank linkage disequilibrium (LD), with PolyFun's priors if you list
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

1. Cleans the summary statistics, which can give effect sizes with standard
   errors or Z-scores.
2. Finds the regions that hold a genome-wide significant variant, or reads
   them from the table named in `loci.file`.
3. Fine-maps each region with SuSiE.
4. Lifts the variants in credible sets to GRCh38 and writes the two tables.
5. Runs the shell commands listed under `after`, such as the job that scores
   the variants.

## Where LD comes from

Choose one under `finemap`:

| Setting | LD source | Use it when |
|---|---|---|
| `ld: ukb` | UK Biobank LD, downloaded per 3 Mb window | the GWAS is European-ancestry; this is the paper's set-up |
| `ld: ukb` with `priors` | the same, weighted by PolyFun's per-SNP priors | you want PolyFun's functional priors: list the two `snpvar_meta` files in its repository, computed from 15 UK Biobank traits, or priors from your own PolyFun run |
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
- Only chromosomes 1 to 22 are fine-mapped. The `ld: ukb` setting also skips
  three regions of long-range LD, on chromosomes 6, 8 and 11.
- Windows overlap, so a variant takes its result from the window it is most
  central to. A credible set is reported once, by the window its strongest
  variant is most central to.
- Treat small `plink` panels with care. A panel of 525 samples returned
  8 credible sets at one locus, and UK Biobank LD supported none of them.

## Time and memory

Fine-mapping takes most of the time. One 3 Mb window, on 4 CPUs:

| GWAS variants in the window | Windows timed | Time | Peak memory |
|---|---|---|---|
| under 4,000 | 6 | 15 s | 2.3 GB |
| 4,000 to 6,000 | 26 | 29 s | 2.9 GB |
| 6,000 to 8,000 | 91 | 48 s | 3.5 GB |
| 8,000 to 10,000 | 56 | 65 s | 4.3 GB |
| 10,000 to 12,000 | 7 | 2 min | 5.5 GB |
| 12,000 to 14,000 | 3 | 2 min 50 s | 6.3 GB |
| 14,000 to 16,245 | 2 | 5 min 20 s | 9.7 GB |

Times are medians and leave out the download; memory is the largest seen.
The windows come from the PTSD GWAS under Validation: 7.0 million variants,
215 windows, 3.5 hours of fine-mapping one window at a time. That run also
downloaded 235 GB of LD in 66 minutes, about 1 GB per window. The files stay
in `ld_dir` for later runs.

A lower frequency floor puts more variants in each window, and doubling them
more than triples the time. The Slurm script asks for 64 GB to allow for
that. No window above 16,245 variants has been run.

## Validation

The command reproduces a published fine-mapping when given its authors'
settings. The test was the European-ancestry PTSD GWAS of
[Nievergelt et al. (2024)](https://doi.org/10.1038/s41588-024-01707-9),
fine-mapped by its authors with PolyFun's precomputed priors, UK Biobank LD
and at most two causal variants per locus.

With those settings (`loci.file`, `priors`, `max_causal: 2`,
`estimate_residual_variance: true`), the command found a credible set at the
same 67 loci as the authors, and all 2,069 PIPs in their Supplementary
Table 12 came out within 0.0013 of the published values. On one window, the
command also gives the same PIPs and credible sets as PolyFun's
`finemapper.py`.

The defaults give a different result on that GWAS:

| | Loci that keep a credible set | Highest-PIP variant is the published one |
|---|---|---|
| Defaults | 54 of 67 | 17 of 54 |
| Defaults with `priors` | 49 of 67 | 45 of 49 |

The loci that lose their set have the weaker signals. Of the 13 lost under
the defaults, 11 keep their set when the same settings run on the published
loci, which are about 180 kb wide against the 3 Mb of a default window.

Untested: a cluster run, a frequency floor of 0.001, and the atlas scorer.

## Tests

```bash
pytest
```
