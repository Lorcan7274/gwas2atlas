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

You also need R with the `susieR` package. The `plink` panel route needs
`plink` 1.9 on the path.

## Run

```bash
gwas2atlas config/example.yaml
```

Copy `config/example.yaml` and edit it for your GWAS. Results go to
`out_dir`. A rerun reuses the cleaned summary statistics and every region
already fine-mapped.

On Slurm:

```bash
sbatch scripts/gwas2atlas.sbatch config/my_gwas.yaml
```

Set `SETUP` to the command that loads your environment. The job asks for
4 CPUs, 64 GB and 8 hours.

## Stages

| Stage | What it does | Writes |
|---|---|---|
| 1 sumstats | Filters on allele frequency and imputation quality (INFO), lifts positions if `sumstats.chain` is set, keeps autosomal single-nucleotide variants (SNVs) and indels, computes Z-scores | `sumstats.parquet` |
| 2 loci | Lists the regions that hold a genome-wide significant variant | `loci.tsv` |
| 3 finemap | For each region, takes LD from the reference and runs SuSiE | `finemap/locus_<id>.parquet` |
| 4 tables | Keeps the SNVs in credible sets, lifts them to GRCh38, makes `ref` the reference base, writes the tables | the two tables below |
| 5 after | Runs the shell commands listed under `after` | whatever they write |

Stages 1 to 3 work in the genome build of the LD reference, which is GRCh37
for UK Biobank LD. Give the summary statistics in that build, or set
`sumstats.chain` to lift them. Stage 4 lifts the results to GRCh38 with
`output_chain`. Liftover drops a variant that maps to no position, to more
than one, to another chromosome, or to the opposite strand.

Every effect sign downstream assumes `ref` is the GRCh38 reference base, so
the command stops at the start if `genome_fasta` is missing. Where the
alleles are the other way round, stage 4 swaps them and flips the sign of the
Z-score.
It drops a variant if neither allele matches. Set
`allow_unverified_alleles: true` to skip the check.

The frequency filter (`sumstats.min_maf`, default 0.001) needs a column
mapped to `maf` or `eaf`. The INFO filter (`sumstats.min_info`, default 0.6)
needs a column mapped to `info`. A filter without its column does nothing.

Stage 3 drops a region, and reports it, when `susieR` estimates that the
Z-scores disagree with the LD reference by more than `max_ld_mismatch`
(default 0.2). An LD reference from the wrong ancestry produces false
signals. Stage 3 also skips a region that has no variants in the LD
reference.

Stage 4 keeps a variant if it is in a credible set and its posterior
inclusion probability (PIP) is at least `pip_min` (default 0.001). It leaves
out indels, because the atlas scorer takes only single-base substitutions.
Indels still take part in fine-mapping, so a credible set made only of
indels never reaches the tables, and the PIPs of a set that is partly indels
sum to less than its coverage.

Use stage 5 to start the next pipeline, for example with an `sbatch` line
that scores the new variants. The command fills in `{variants}`,
`{assignments}`, `{unscored}`, `{out_dir}` and `{study_id}`. A command that
fails stops the run.

## Where LD comes from

### UK Biobank LD

```yaml
finemap:
  method: susie
  ld: ukb
  ld_dir: /path/to/ukb_ld
```

This is the paper's set-up. The LD comes from 337,000 British-ancestry UK
Biobank participants, so use it only for European-ancestry GWAS.

SuSiE runs in 3 Mb windows spaced 1 Mb apart. A variant that sits in several
windows takes its PIP from the window whose middle is nearest. The command
runs only the windows that hold a variant below `loci.p_threshold`; the paper
runs all 2,762.

The command downloads each window's two LD files into `ld_dir` the first
time it needs them. The four chromosome 22 windows tried so far took 1.2 to
1.7 GB each. The command skips a window that has no files.

As in the paper, the command excludes the MHC (chr6, 25.5 to 33.5 Mb) and
two long-range LD regions (chr8, 8 to 12 Mb; chr11, 46 to 57 Mb).
`finemap.exclude` replaces that list, and `finemap.ld_url` changes where the
files come from.

Two settings differ from PolyFun, the tool the paper uses:

- `finemap.estimate_residual_variance` is off by default, which suits a GWAS
  run on a sample other than UK Biobank. PolyFun turns it on. Turn it on for
  a UK Biobank GWAS, or to reproduce PolyFun's PIPs.
- `finemap.max_causal` sets the most causal variants SuSiE allows in a
  window. It defaults to 10. The paper does not state its value.

Memory grows with the square of the number of variants in a window. R peaked
at 7.2 GB on a window of 11,051 variants and ran out at 15 GB on one of
14,642. The LD file for one chromosome 22 window lists 24,163 variants. The
Slurm script asks for 64 GB, which is untested.

### PolyFun priors

```yaml
finemap:
  method: susie
  ld: ukb
  ld_dir: /path/to/ukb_ld
  priors:
    - /path/to/polyfun_output/mytrait.{chrom}.snpvar_constrained.gz
```

gwas2atlas does not estimate priors.
[PolyFun](https://github.com/omerwe/polyfun) estimates them from annotations
and writes one file per chromosome. List those files here; `{chrom}` stands
for the chromosome number.

Each file needs the columns `CHR BP A1 A2 SNPVAR`, as text or parquet. The
command rescales `SNPVAR` to sum to one within a window and passes it to
SuSiE as prior weights. It leaves out a variant that has no prior or a prior
of zero. With no priors, every variant gets the same prior.

### PolyFun results

```yaml
finemap:
  method: polyfun
  results: ["/path/to/polyfun_output/mytrait.*.txt.gz"]
```

Use this when PolyFun has already done the fine-mapping. The command skips
stages 1 to 3 and reads the columns `CHR BP A1 A2 Z PIP CREDIBLE_SET`, where
`A1` is the effect allele. Give it PolyFun's aggregated files, or per-locus
files whose regions do not overlap. It ignores `sumstats` and `loci`. It
still needs `output_chain`, because PolyFun's positions are GRCh37.

The paper's results for 15 UK Biobank traits are public in this format at
`gs://seqnn-share/sniff/sniff_results_ukb_15/`. One folder holds the results
under the baseline-LF prior, built from 187 standard annotations. The other
holds the results under the Sniff prior, which adds 102 Borzoi annotations.

### A plink reference panel

```yaml
finemap:
  method: susie
  ld_bfile: /path/to/panels/1000G_EUR
```

Use this when UK Biobank LD does not fit the ancestry of the GWAS. The panel
must be in `plink` format and match that ancestry. The command merges
genome-wide significant variants closer than `loci.gap` into one locus and
pads each side by `loci.pad`; both default to 250 kb. It assumes the panel is
GRCh38. If the panel is GRCh37, set `finemap.ld_build: hg19` and
`output_chain`.

`scripts/build_1000g_panel.sh` builds a panel from the 1000 Genomes 30x
phased release (GRCh38). It downloads the VCFs from EBI, keeps the samples
of one superpopulation that have no parent in the panel, and keeps biallelic
SNVs above 1% frequency:

```bash
bash scripts/build_1000g_panel.sh /path/to/panels EUR
```

Chromosome 22 is a 425 MB download. All 22 chromosomes need tens of GB of
disk.

Treat the results of a small panel with care. On a platelet-count GWAS, a
panel of 525 European samples held under a third of the variants in each
locus and returned 8 credible sets at one locus. UK Biobank LD supported
none of them.

### No LD

`method: abf` assumes one causal variant per locus and computes Wakefield
approximate Bayes factors. It needs no LD and no R. Use it to check a `susie`
run or to test the command.

## Output tables

The atlas pipeline reads two tables. Their columns match what its Open
Targets preparation step writes, so its scoring and enrichment steps read
them unchanged.

`<study_id>_variants_GR38.txt` is tab-separated, with one row per variant.
The scorer reads it.

| Column | Value |
|---|---|
| `GenomicLocus` | `chr<chrom>:<pos>:<ref>:<alt>`, the join key |
| `Zscore` | empty; the per-study Z is in the assignment table |
| `A1` | the alternate allele |
| `PP` | the variant's highest PIP; a placeholder, never used as a weight |
| `trait`, `lineage` | `ALL` and `none`; placeholders |
| `credible set`, `locus_id` | a positional clump at 250 kb |
| `VAR_ID` | `<chrom>:<pos>_<ref>_<alt>` |
| `chr`, `start`, `chrom38`, `pos38`, `ref38`, `alt38` | the position and alleles again, in the layouts the scorer expects |
| `n_assign` | how many assignment rows the variant has |

`<study_id>_assignments.parquet` has one row per variant in a credible set.
Enrichment takes its weights from this table.

| Column | Value |
|---|---|
| `GenomicLocus` | the join key |
| `studyId`, `trait` | from the config |
| `studyLocusId` | `<study_id>_<window or locus>_<credible set>` |
| `pip` | the variant's PIP |
| `zScore` | the variant's GWAS Z, for the alternate allele |
| `study_n_sets` | credible sets in this study |
| `trait_n_studies` | 1 |

A credible set takes its name from the window that found it. Each variant
keeps the result from its most central window, so a set that crosses from
the middle third of one window into the next splits in two and counts twice
in `study_n_sets`. PolyFun's aggregated output does the same.

Set `scored_variants` to a variant table that has already been scored, and
stage 4 also writes `<study_id>_unscored_GR38.txt`. That file holds the
variants that still need GPU time.

## What has been checked

Every check so far used chromosome 22 on a machine with 15 GB of memory.

- The SuSiE call here and PolyFun's `finemapper.py` give the same PIPs to
  within 0.0000005, and the same credible sets, when
  `estimate_residual_variance` is on. Both ran on one UK Biobank window of
  12,452 variants with the paper's published Z-scores and priors for mean
  platelet volume. With the setting off, the largest PIP difference was
  0.0024 and the credible sets did not change.
- The SuSiE call here reproduces the paper's published PIPs for mean
  platelet volume to within 0.0019 across the middle third of the window
  chr22:42,000,001-45,000,001. The input was cut to a minor allele frequency
  of 0.01; the paper used 0.001.
- The command read prior files that PolyFun estimated from its own example
  data and wrote tables from them.
- The command took a public platelet-count GWAS (GWAS Catalog GCST004603)
  from summary statistics to tables on UK Biobank LD. Four windows took
  9 minutes and gave 84 SNVs in 4 credible sets.
- The command converted the paper's published chromosome 22 results for mean
  platelet volume: 710 SNVs in 44 credible sets with the baseline-LF prior
  and 576 SNVs in 37 credible sets with the Sniff prior.

Not yet done:

- No GWAS has run on a cluster.
- No window has run at the paper's frequency floor of 0.001.
- No priors have been estimated for a real GWAS.
- The command fine-maps windows one after another, with no parallel jobs.

## Tests

```bash
pytest
```

The tests that need `plink` or `susieR` skip themselves when the tool is
missing.
