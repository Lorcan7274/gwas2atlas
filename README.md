# gwas2atlas

gwas2atlas takes the summary statistics of one GWAS, estimates which variants
are likely to be causal (fine-mapping), and writes the two tables that the
Cherimoya cell-type atlas pipeline takes as input. Without it, the atlas
pipeline can use only GWAS that Open Targets has already fine-mapped. It uses
the method of
[Srivastava et al. (2025)](https://doi.org/10.1101/2025.07.09.663936): the
SuSiE model, with linkage disequilibrium (LD) from UK Biobank and, if you
ask for them, PolyFun's priors.

## Install

```bash
pip install -e ".[genome,test]"
```

You also need R with the `susieR` package. LD from a `plink` panel needs
`plink` 1.9 as well.

## Run

```bash
gwas2atlas config/example.yaml
```

Copy `config/example.yaml` and edit it for your GWAS. Its comments explain
each setting. A rerun continues where the last run stopped.

On Slurm, run `sbatch scripts/gwas2atlas.sbatch config/my_gwas.yaml` and set
`SETUP` to the command that loads your environment.

## What it does

1. Cleans the summary statistics. They can give effect sizes with standard
   errors, or Z-scores.
2. Finds the regions that hold a genome-wide significant variant, or reads
   the regions from the table named in `loci.file`.
3. Fine-maps each region with SuSiE. Each variant gets a posterior inclusion
   probability (PIP), the probability that it is causal. A credible set is a
   group of correlated variants that holds a causal variant with 95%
   probability.
4. Converts the variants in credible sets to the GRCh38 genome build and
   writes the two tables.
5. Runs the shell commands listed under `after`, such as the job that scores
   the variants.

## Choosing the LD source

Set one of these under `finemap`:

| Setting | What it does | Use it when |
|---|---|---|
| `ld: ukb` | downloads UK Biobank LD for each 3 Mb window | the GWAS is of European ancestry |
| `ld: ukb` with `priors` | the same, and gives each variant PolyFun's prior probability of being causal | you want the fine-mapping to use functional annotation |
| `method: polyfun` | reads results that PolyFun has already produced | PolyFun has fine-mapped the GWAS |
| `ld_bfile` | computes LD from a `plink` panel | UK Biobank LD does not fit the ancestry |
| `method: abf` | uses no LD and assumes one causal variant per region | you want a quick check |

For `priors`, list the two `snpvar_meta` files in PolyFun's repository, which
hold priors computed from 15 UK Biobank traits. Files from your own PolyFun
run work too.

`scripts/build_1000g_panel.sh` builds a `plink` panel from 1000 Genomes.

## Output

| File | Contents |
|---|---|
| `<study_id>_variants_GR38.txt` | one row per variant, for the scorer |
| `<study_id>_assignments.parquet` | one row per variant in a credible set, with its PIP, for the enrichment step |
| `<study_id>_unscored_GR38.txt` | the variants missing from `scored_variants`, if you set it |

The columns match the tables the atlas pipeline builds from Open Targets.

## Things to know

- UK Biobank LD uses the GRCh37 build. Give the summary statistics in GRCh37,
  or set `sumstats.chain` to convert them. `output_chain` converts the
  results to GRCh38.
- `genome_fasta` must be GRCh38. The command uses it to find which allele is
  the reference base, so that every effect has the right sign.
- Only chromosomes 1 to 22 are fine-mapped. The `ld: ukb` setting also skips
  three regions of long-range LD, on chromosomes 6, 8 and 11.
- Indels are fine-mapped but left out of the tables, because the atlas scorer
  takes only single-base changes.
- The command drops a region, and reports it, when the Z-scores disagree
  with the LD reference by more than `max_ld_mismatch`.
- The 3 Mb windows overlap. A variant takes its result from the window whose
  middle it is nearest. A credible set is reported once, by the window whose
  middle its highest-PIP variant is nearest.
- `estimate_residual_variance` is off by default. PolyFun turns it on. Turn
  it on here when the GWAS itself comes from UK Biobank.
- Treat small `plink` panels with care. A panel of 525 samples returned
  8 credible sets at one locus, and UK Biobank LD supported none of them.

## Time and memory

A typical 3 Mb window takes under a minute and 3 to 4 GB of memory on
4 CPUs. Both grow with the number of GWAS variants in the window:

| GWAS variants in the window | Windows timed | Time | Peak memory |
|---|---|---|---|
| under 4,000 | 6 | 15 s | 2.3 GB |
| 4,000 to 6,000 | 26 | 29 s | 2.9 GB |
| 6,000 to 8,000 | 91 | 48 s | 3.5 GB |
| 8,000 to 10,000 | 56 | 65 s | 4.3 GB |
| 10,000 to 12,000 | 7 | 2 min | 5.5 GB |
| 12,000 to 14,000 | 3 | 2 min 50 s | 6.3 GB |
| 14,000 to 16,245 | 2 | 5 min 20 s | 9.7 GB |

Each time is the median for its row and leaves out the LD download. Each
memory figure is the largest in its row.

The windows are those of the PTSD GWAS described under Validation, which has
7.0 million variants and 215 windows. Fine-mapping it took 3.5 hours, one
window at a time. Downloading the LD took another 66 minutes and 235 GB of
disk, about 1 GB per window. The files stay in `ld_dir`, so a later run
downloads only the windows it lacks.

A GWAS that keeps rarer variants has more variants in each window, and time
grows faster than the variant count. The two largest windows held about
twice the variants of a typical one and took nearly seven times as long. No
window above 16,245 variants has been run. The Slurm script asks for 64 GB
to leave room.

## Validation

With the settings its authors used, the command reproduces a published
fine-mapping. The defaults are different settings, and they give a different
result.

The test was the European-ancestry PTSD GWAS of
[Nievergelt et al. (2024)](https://doi.org/10.1038/s41588-024-01707-9). Its
authors fine-mapped their own loci, about 180 kb wide, with PolyFun's priors,
UK Biobank LD and at most two causal variants per locus. They report a
credible set at 67 loci. The defaults fine-map 3 Mb windows, use no priors
and allow ten causal variants.

| Settings | Loci with a credible set | Loci where the highest-PIP variant is the published one |
|---|---|---|
| The authors' settings | 67 of 67 | 65 of 66 |
| Defaults with `priors` | 49 of 67 | 44 of 48 |
| Defaults | 54 of 67 | 17 of 53 |

The last column counts the loci in each row that have a credible set and
appear in the authors' Supplementary Table 12. That table lists variants for
66 of the 67 loci.

The authors' settings are `loci.file`, `priors`, `max_causal: 2` and
`estimate_residual_variance: true`. With them, all 2,069 PIPs in the
published table came out within 0.0013 of the published values. At the one
locus where the highest-PIP variant differs, the published table leaves out
the variant that the command ranks highest.

The priors decide which variant gets the highest PIP. The window width
decides whether a weak signal gets a credible set at all. All 18 loci that
have no set in the second row get one when the window is narrowed to the
published locus and nothing else changes.

On a single window, the command also gives the same PIPs and credible sets as
PolyFun's own `finemapper.py`.

Three things are untested. The command has not run on a cluster. It has not
run on a GWAS that keeps variants rarer than 1%, which puts more variants in
each window. Its tables have not been fed to the atlas scorer.

## Tests

```bash
pytest
```
