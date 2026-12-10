# gwas2atlas

Takes one GWAS's summary statistics, fine-maps it, and writes the two tables
the Cherimoya cell-type atlas pipeline reads as input.

The atlas pipeline can currently use only GWAS that Open Targets has already
fine-mapped, and only their variants with a PIP of 0.10 or more. This puts a
fine-mapping stage in front of it, so any GWAS with summary statistics can go
in and the PIP floor is yours to set.

It does not contain the atlas pipeline, the Cherimoya models, or any data.

## Where the fine-mapping comes from

The default route follows the fine-mapping in Srivastava et al.,
"Borzoi-informed fine mapping improves causal variant prioritization in
complex trait GWAS" (bioRxiv 2025, doi 10.1101/2025.07.09.663936). That paper
runs [PolyFun](https://github.com/omerwe/polyfun) and SuSiE as follows, and
this command does the same except where the second list says otherwise:

- LD comes from the UK Biobank summary LD that Weissbrod et al. released with
  PolyFun: 337,000 British-ancestry individuals, GRCh37 positions, one pair
  of files per 3 Mb window.
- SNPs below a minor allele frequency of 0.001 or an INFO score of 0.6 are
  removed. So are the MHC (chr6, 25.5 to 33.5 Mb) and two long-range LD
  regions (chr8, 8 to 12 Mb, and chr11, 46 to 57 Mb).
- SuSiE runs in 3 Mb windows laid out every 1 Mb. A SNP can sit in up to
  three windows and takes its PIP from the one it is nearest the middle of.
- The paper compares three priors: the same for every SNP (plain SuSiE),
  PolyFun's per-SNP prior from the 187 baseline-LF annotations, and that prior
  with 102 Borzoi annotations added, which the paper calls Sniff.

Where this command departs from the paper:

- It fine-maps only the windows that hold a variant below `loci.p_threshold`.
  The paper fine-maps all 2,762.
- It does not estimate priors. PolyFun does that from annotations and LD
  scores, and its per-SNP output goes in through `finemap.priors`. With no
  priors every SNP gets the same one.
- It calls `susieR::susie_rss` from `scripts/susie_rss.R` and does not run
  PolyFun's `finemapper.py`. `estimate_residual_variance` is off by default
  because most GWAS were not run on the UK Biobank sample; PolyFun turns it
  on. Set `finemap.estimate_residual_variance: true` for a UK Biobank GWAS,
  or to get the same PIPs as PolyFun on the same inputs (see Status).
- Indels are fine-mapped but not written to the tables (see Stages).
- The paper does not give its limit on causal SNPs per window. Here
  `finemap.max_causal` defaults to 10.

Fine-mapping that PolyFun has already done, with any prior, can be converted
directly (see "Results from PolyFun" below).

## Status

`pytest` covers every stage. The tests that go through `plink` and `susieR`
are skipped when either tool is missing.

Runs on real data so far, all on chromosome 22 and on a machine with 15 GB of
memory:

- A comparison with PolyFun itself. PolyFun's `finemapper.py`, from the
  paper's fork and with the `susieR` 0.11.92 it pins, and this repo's SuSiE
  call were given the same inputs for the window chr22:42,000,001-45,000,001:
  the UK Biobank LD file and the paper's published Z-scores, sample size and
  priors (`SNPVAR`) for mean platelet volume, cut to a MAF of 0.01 or more
  (12,452 variants). With `estimate_residual_variance: true` every PIP agrees
  to within 0.0000005 and the credible sets are identical, for the
  baseline-LF prior (8 sets) and the Sniff prior (7 sets). With it off, the
  default, the largest difference under the baseline-LF prior was 0.0024 and
  the sets were still identical. The two also agree on PolyFun's own example
  locus, where each computes LD from the same genotype files, this repo with
  `plink`. These comparisons called the Python functions directly and did
  not go through the command.
- A comparison with the paper's published PIPs. For the 4,563 variants in the
  middle third of that window, PolyFun and this repo both differ from the
  published values by at most 0.0006 with the baseline-LF prior and 0.0019
  with the Sniff prior, on input cut to a MAF of 0.01 where the paper used
  0.001. The six credible sets there are the same.
- Priors estimated by PolyFun. The three `polyfun.py` stages were run on
  PolyFun's example data, and the final per-SNP prior file matched PolyFun's
  reference output exactly. The command then read those files through
  `finemap.priors` and wrote tables. The example LD panel is too sparse for
  the fine-mapping result to mean anything.
- The UK Biobank route from summary statistics to tables, with no prior, on a
  public platelet-count GWAS (GWAS Catalog GCST004603, build 37,
  n = 166,066) cut to 40 to 47 Mb and to a MAF of 0.05 or more. Four windows
  took 9 minutes with the LD files already downloaded. More than 99.9% of the
  GWAS variants in each window were in the LD reference, and s was 0.00 in
  all four. The tables hold 84 SNVs in 4 credible sets; 10 more set members
  were indels. A signal that falls in several windows got the same PIPs in
  each, with one exception: a two-variant set found in the windows on either
  side was not found in the window it is most central in, so it is not in the
  tables.
- The PolyFun results route on the paper's published chromosome 22 files for
  mean platelet volume: 710 SNVs in 44 credible sets from the baseline-LF arm
  and 576 in 37 from the Sniff arm, after leaving out 77 and 76 indels. Every
  SNV lifted to GRCh38. `A1` was the hg38 reference base for all of them, so
  all were swapped.
- The `plink` route with a 1000 Genomes panel (525 European samples) on all
  of chromosome 22 of the same platelet-count GWAS: 7 loci, 18 credible sets
  and 68 variants in just over a minute. Between 27% and 31% of the GWAS
  variants in each locus were in the panel. One locus returned 8 credible
  sets that leave out its lead variant, with s = 0.11, under the 0.2 limit.
  None of the 12 variants in those sets is in a credible set under UK Biobank
  LD, so read `plink` panel results with many sets per locus with care.

Not done yet:

- Priors have not been estimated for a real GWAS. That takes genome-wide
  summary statistics and the annotation and LD-score files for all 22
  chromosomes, which did not fit on this machine.
- No window has been run at the paper's MAF floor of 0.001. R peaked at
  7.2 GB in the run above, whose largest window had 11,051 variants, and a
  window with 14,642 variants was killed at 15 GB. Memory grows with the
  square of the variant count, and the LD file for
  chr22:42,000,001-45,000,001 lists 24,163 variants. The Slurm script asks
  for 64 GB, which has not been tried.
- Nothing has been run on a cluster, and windows are fine-mapped one after
  another.
- Scoring and enrichment stay in the atlas pipeline (see `after` under
  Stages).

## Install

```bash
pip install -e ".[genome,test]"
```

The `susie` method needs R with `susieR`. The `plink` panel route also needs
`plink` 1.9 on the path. `susieR` checks the LD matrix for symmetry with the
`Rfast` package when it is installed and with base R otherwise; whether
installing it lowers peak memory has not been measured here.

## Run

```bash
gwas2atlas config/example.yaml
```

On Slurm, `sbatch scripts/gwas2atlas.sbatch config/example.yaml` runs the same
command as a CPU job; set `SETUP` to whatever loads your environment.

Copy `config/example.yaml` and edit it for your GWAS. Each stage writes into
`out_dir`, and a rerun reuses the cleaned summary statistics and any window
already fine-mapped.

## Stages

| Stage | What it does | Writes |
|---|---|---|
| 1 sumstats | Applies the frequency and INFO filters, lifts positions with `sumstats.chain` if it is set, keeps autosomal SNVs and indels and computes Z | `sumstats.parquet` |
| 2 loci | Lists the windows (or, for a `plink` panel, the merged loci) that hold a genome-wide significant variant | `loci.tsv` |
| 3 finemap | Per window: LD for the variants present in the reference, then `susie_rss` | `finemap/locus_<id>.parquet` |
| 4 tables | Keeps credible-set members with PIP of at least `pip_min`, leaves out indels, lifts the rest to GRCh38 with `output_chain`, makes `ref` the hg38 base, and writes the atlas inputs | the two tables below |
| 5 after | Runs the shell commands listed under `after`, with `{variants}`, `{assignments}`, `{unscored}`, `{out_dir}` and `{study_id}` filled in | whatever they write |

Stage 5 is how the next pipeline gets started, for example an `sbatch` line
that scores the unscored variants or runs enrichment on the two tables. A
command that fails stops the run.

Stages 1 to 3 work in the build of the LD reference, which is GRCh37 for the
UK Biobank files. The summary statistics have to be in that build, or
`sumstats.chain` has to take them there. Stage 4 is the only place positions
move to GRCh38. Liftover drops variants that do not map, map to another
chromosome, or land on the opposite strand.

The command stops before stage 1 if no genome FASTA is given, because every
effect sign downstream depends on `ref` being the hg38 reference base. Where
the alleles are the other way round, stage 4 swaps them and flips the sign of
Z. Set `allow_unverified_alleles: true` to skip the check on purpose.

The frequency filter uses a column mapped to `maf` or `eaf`, and the INFO
filter a column mapped to `info`. A filter whose column is not mapped is not
applied.

Indels stay in through fine-mapping, as they do in the paper's results, and
are left out at stage 4 because the atlas scorer takes single-base
substitutions only. A credible set made up only of indels therefore does not
reach the tables, and the PIPs of a set that is partly indels sum to less
than its coverage.

Stage 3 leaves a window out, and says so, when `susieR`'s consistency estimate
between the Z-scores and the LD reference exceeds `max_ld_mismatch`. A
reference that does not match the GWAS's ancestry produces false signals, so
a mismatched window is dropped instead of fine-mapped. A window or locus
with no variants in the LD reference is skipped.

## Fine-mapping routes

### UK Biobank LD

```yaml
finemap:
  method: susie
  ld: ukb
  ld_dir: /path/to/ukb_ld
```

Each window's two files are downloaded into `ld_dir` from the public bucket
the first time the window is needed and reused after that. A window with no
file in the bucket is skipped. `ld_url` points the download somewhere else,
`exclude` replaces the three excluded regions, and `window_size` and
`window_stride` change the layout, though the bucket only has files for the
default one. The four chromosome 22 windows downloaded so far were between
1.2 and 1.7 GB each.

The reference is British-ancestry, so it suits European-ancestry GWAS only.

To use PolyFun's priors, list its per-SNP files. `{chrom}` is replaced by the
chromosome number:

```yaml
finemap:
  method: susie
  ld: ukb
  ld_dir: /path/to/ukb_ld
  priors:
    - /path/to/polyfun_output/mytrait.{chrom}.snpvar_constrained.gz
```

The files need the columns `CHR BP A1 A2 SNPVAR`, as text or parquet.
`SNPVAR` is rescaled to sum to one within each window and passed to SuSiE as
prior weights. A variant with no prior, or a prior of zero, is left out of
the window.

### Results from PolyFun

```yaml
finemap:
  method: polyfun
  results: ["/path/to/polyfun_output/mytrait.*.txt.gz"]
```

This skips stages 1 to 3 and reads PolyFun's fine-mapping output: the columns
`CHR BP A1 A2 Z PIP CREDIBLE_SET`, with `A1` as the effect allele. Give it the
aggregated files, or per-locus files whose regions do not overlap. Variants
outside a credible set are dropped. `sumstats` and `loci` are not read.
`output_chain` is still required because PolyFun's positions are GRCh37.

The paper's own results for 15 UK Biobank traits are public in this format
under `gs://seqnn-share/sniff/sniff_results_ukb_15/`, one folder for the
baseline-LF prior and one for Sniff.

### A plink reference panel

```yaml
finemap:
  method: susie
  ld_bfile: /path/to/panels/1000G_EUR
```

This is for GWAS that UK Biobank LD does not fit. The panel is in `plink`
format and its ancestry has to match the GWAS. Loci are built by merging
genome-wide significant variants closer than `loci.gap` and padding each side
by `loci.pad`. The panel is taken to be GRCh38; set `finemap.ld_build: hg19`
and `output_chain` if it is not.

`scripts/build_1000g_panel.sh` builds a panel from the 1000 Genomes 30x phased
release (GRCh38). It downloads the per-chromosome VCFs from EBI, keeps the
samples of one superpopulation that have no parent in the panel, and keeps
biallelic SNVs above 1% frequency:

```bash
bash scripts/build_1000g_panel.sh /path/to/panels EUR
```

Chromosome 22 alone is a 425 MB download; all 22 need tens of GB of disk.
With a few hundred samples the panel cannot separate variants in near-perfect
LD, and it can produce credible sets that a larger reference does not (see
Status).

### No LD

`method: abf` assumes one causal variant per locus and uses Wakefield
approximate Bayes factors, so it needs no LD and no R. Use it to check a
`susie` run or to test the command.

## Output tables

These are the contract with the atlas pipeline. The columns copy what its
Open Targets preparation step writes, so its scoring and enrichment steps
read them unchanged.

`<study_id>_variants_GR38.txt`, tab-separated, one row per unique variant.
This is what gets scored.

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

`<study_id>_assignments.parquet`, one row per variant in a credible set.
These are the weights.

| Column | Value |
|---|---|
| `GenomicLocus` | the join key |
| `studyId`, `trait` | from the config |
| `studyLocusId` | `<study_id>_<window or locus>_<credible set>` |
| `pip` | posterior inclusion probability |
| `zScore` | the variant's GWAS Z, for the alternate allele |
| `study_n_sets` | credible sets in this study |
| `trait_n_studies` | 1 |

A credible set is named after the window it was found in. Because each
variant keeps the result from its most central window, a set that crosses
from the middle third of one window into the next is split in two and counts
twice in `study_n_sets`. PolyFun's aggregated output labels sets the same
way.

If `scored_variants` points at a variant table that has already been scored,
stage 4 also writes `<study_id>_unscored_GR38.txt` with the variants that are
new. Only those need GPU time.

## Tests

```bash
pytest
```
