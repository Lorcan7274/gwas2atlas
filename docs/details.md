# Details

The README covers running gwas2atlas. This page holds the evidence and the
rules behind it.

## Validation against the PTSD fine-mapping

The test case was the European PTSD GWAS of
[Nievergelt et al. (2024)](https://doi.org/10.1038/s41588-024-01707-9). Its
authors fine-mapped their own loci, about 180 kb wide, with UK Biobank LD, at
most two causal variants per locus, PolyFun's priors and
`estimate_residual_variance` on. The defaults fine-map 3 Mb windows with ten
causal variants, no priors and `estimate_residual_variance` off. Every run in
this section was fitted with susieR.

| Settings | Loci with a credible set | Top variant matches the paper's |
|---|---|---|
| The authors' | 67 of 67 | 65 of 66 |
| Defaults with `priors` | 49 of 67 | 44 of 48 |
| Defaults | 53 of 67 | 17 of 52 |

The last column compares the highest-PIP variant in the command's credible
sets with the highest-PIP variant in Supplementary Table 12, the authors'
list of credible-set variants. It counts only loci that have a credible set
and appear in Table 12, which lists 66 of the 67.

**The authors' settings.** At all 67 loci the credible sets hold as many
variants as Supplementary Table 11 gives, 2,152 in all. Table 12 lists 2,069
of them, and the command's PIP for each is within 0.00001 of the published
one. Locus 24 must be fitted on chr5:92,362,700-92,538,853, the region in
Supplementary Table 6, which holds the 332 variants Table 11 counts. The
narrower region Table 11 prints holds 307, gives 41 credible-set variants and
moves eight PIPs by up to 0.0013.

**The 83 unpublished PIPs.** Table 12 lists only variants that are also in
Supplementary Table 10, the variants with an r² of at least 0.6 with one of
the authors' independent significant variants in 1000 Genomes Europeans. The
other 83 credible-set variants have no published PIP. The one top-variant
mismatch is at a locus whose set has 27 variants, of which Table 12 lists 23.
The command's top variant there is one of the four left out.

**Priors.** They decide which variant ranks highest. The published analysis
used them too, so agreeing with it cannot show which ranking is right.

**Window width.** It decides whether a weak signal gets a credible set. All
18 loci with no set under defaults with `priors` get one when the window is
narrowed to the published locus and nothing else changes. At loci 38 and 75
a neighbouring 3 Mb window finds a set, but the merge below leaves it out.

**Purity.** Every pair of variants in a credible set must have an absolute
correlation of at least 0.5. susieR, and so PolyFun, checks only a random
100 variants of a larger set. Under the defaults, two chromosome 17 sets of
1,305 and 1,375 variants fail when every pair is checked, and the first
passed the random check in about five runs of six. gwas2atlas checks every
pair, so neither counts and a rerun gives the same tables.

**PolyFun.** On a single window with `estimate_residual_variance` on, the
command gives the same PIPs and credible sets as PolyFun's `finemapper.py`.
The one difference is an indel the command leaves out because the LD panel
lists its position in both allele orders.

## Overlapping windows

The 3 Mb windows overlap, so one credible set can be found in several. Each
set is reported once. As in PolyFun, a set counts first in the window its top
variant sits nearest the middle of. A set from another window counts after
those, and only if the top variant's own window also puts it in a set. A set
that shares a variant with one already counted is dropped, and the log names
any dropped set whose top variant ends up in no set. Under the defaults this
left 5 of the 67 published loci without a set.

With `method: polyfun`, give PolyFun's per-window result files. They carry
each variant's distance from the window's middle, so they merge the same way.
PolyFun's aggregated file splits a set that crosses a 1 Mb boundary in two.

## More on what the tables leave out

- Variants in no credible set can still have a high PIP. Under the defaults,
  the PTSD GWAS had five with a PIP above 0.5.
- With `ld: ukb`, the long-range LD regions on chromosomes 6, 8 and 11. A
  window that overlaps one is fine-mapped on its variants outside it.
  Srivastava's PolyFun fork leaves such windows out by default, and upstream
  PolyFun keeps them.
- A region where SuSiE does not converge is kept, and the log names it.
  Other failures, such as a SuSiE engine that will not load or a machine
  that runs out of memory, stop the run.

## Genome builds

When `output_chain` is set, the command lifts the fine-mapped variants to
GRCh38 unless `finemap.ld_build` is `hg38`. `ld_build` defaults to `hg19`
whenever the config has `ld: ukb` or `method: polyfun`, and to `hg38`
otherwise. Set `ld_build: hg38` for PolyFun results on GRCh38. Without
`ld: ukb`, a plink panel or `method: abf` cannot tell the build, so the
command asks for `ld_build` whenever `output_chain` is set.

## GWAS Catalog studies

With `sumstats.source: gwas_catalog`, gwas2atlas reads the study's harmonised
file (`*.h.tsv.gz` in the `harmonised/` folder of its FTP directory) and asks
version 2 of the GWAS Catalog REST API for the study's sample size and
ancestry. The first version of the API now answers 410 Gone. The answer is
saved as `gwas_catalog_<accession>.json` in `out_dir`, so a rerun needs no
network.

**Two formats.** Harmonised files come in two layouts, told apart by the
header. A file in neither, or with no effect column, or with neither a
standard error nor a p-value, stops the run with a message naming what is
missing.

| What gwas2atlas needs | Before GWAS-SSF, as GCST90027158 | GWAS-SSF, as GCST90310295 and GCST90479138 |
|---|---|---|
| chromosome, position | `hm_chrom`, `hm_pos` | `chromosome`, `base_pair_location` |
| `ref`, `alt` (the effect allele) | `hm_other_allele`, `hm_effect_allele` | `other_allele`, `effect_allele` |
| effect | `hm_beta`, else log of `hm_odds_ratio` | `beta`, else log of `odds_ratio` |
| standard error | `standard_error`, else from `p_value` | `standard_error`, else from `p_value` or `neg_log_10_p_value` |
| allele frequency, for `min_maf` | `hm_effect_allele_frequency` | `effect_allele_frequency` |
| INFO score, for `min_info` | none | `info` |
| sample size | `n` | `n`, or `num_cases` and `num_controls` |

**Variants left out.** gwas2atlas drops rows with no harmonised position or
alleles, and rows with `hm_code` 9 or 14 to 18, which the Catalog could not
check against its reference. It keeps codes 5 to 8, palindromic variants
(A/T or C/G) whose strand the Catalog assumed: they were 14% of the
GCST90027158 file. A wrong assumption there flips the sign of the effect, and
neither the Catalog nor the FASTA check can catch it.

**Effects and Z-scores.** Where a row has an odds ratio and no beta, the beta
is the log of the odds ratio. Where it has no standard error, the Z-score
comes from the p-value and the sign of the effect. The p-value is read as
text, so one too small for a float, such as the 5.75e-659 at APOE in
GCST90027158, still gives the right Z-score. The log counts the variants
each rule touched.

**Sample size.** gwas2atlas takes the first of these that applies, and the
log says which:

1. `num_cases` and `num_controls` in the file for every variant: each
   variant's effective sample size, 4 / (1/cases + 1/controls).
2. Cases and controls in the Catalog's `initial_sample_size`: the effective
   sample size from their totals. A case-control file's `n` column holds the
   total, so it is not used.
3. `n` in the file for every variant: that `n`.
4. Otherwise, the total in `initial_sample_size`.

The run stops when `initial_sample_size` cannot be read, as with "NR", cases
with no controls, or cases counted alongside trios. Such a study can still
run as an ordinary file with `sumstats.columns` and `sumstats.n`. The
Catalog counts proxy cases as cases: GCST90027158's 85,934 cases include
46,828 people with a parent who had Alzheimer's disease, which gives an
effective sample size of 283,145. To weight proxy cases down, run the study
as an ordinary file and set `sumstats.n` yourself.

**Ancestry.** With `ld: ukb`, gwas2atlas adds up the discovery samples the
Catalog lists as European alone. Samples of mixed or unreported ancestry
count as not European. Below 80%, or when the Catalog gives no counts and
some group is not European, the run stops before reading the file.
GCST000510, for example, lists 2,538 European samples and 3,477 of
unreported ancestry, 42% European. `allow_ancestry_mismatch: true` runs with
UK Biobank LD anyway and says so in the log. A run with `ld_bfile` is not
checked.

**Builds.** Harmonised files are on GRCh38 and UK Biobank LD is on GRCh37,
so `ld: ukb` needs `sumstats.chain` from GRCh38 to GRCh37 and
`output_chain` back. Preflight stops when `sumstats.chain` is missing or
lifts from GRCh37, which it tells from the length the chain file gives
chromosome 1.

**Real files.** Two full harmonised files, read on 4 CPUs:

| Study | Format | Rows | Left out unharmonised | Sample size | Kept | Time | Peak memory |
|---|---|---|---|---|---|---|---|
| GCST90027158, Alzheimer's disease | before GWAS-SSF | 21,101,022 | 105,041 | 283,145, effective | 16,341,606 | 90 s | 9.9 GB |
| GCST90310295, diastolic blood pressure | GWAS-SSF | 7,563,961 | 0 | per variant from `n`, median 1,027,890 | 7,563,959 | 27 s | 2.9 GB |

In GCST90027158, 27,435 rows had only an odds ratio, and 4,651,565 fell
below `min_maf` of 0.001 or had no allele frequency. A full `method: abf`
run on it took 3 minutes and gave credible sets at 55 of its 56 loci.

GCST90479138 has 36.9 million rows. Its first 12 million loaded in 70 s with
a peak of 6.3 GB, so the whole file needs about 19 GB, more than the 15 GB
test machine had.

## Time per window

| GWAS variants in the window | Windows timed | Median time | Peak memory |
|---|---|---|---|
| under 4,000 | 6 | 15 s | 2.3 GB |
| 4,000 to 6,000 | 26 | 29 s | 2.9 GB |
| 6,000 to 8,000 | 91 | 48 s | 3.5 GB |
| 8,000 to 10,000 | 56 | 65 s | 4.3 GB |
| 10,000 to 12,000 | 7 | 2 min | 5.5 GB |
| 12,000 to 14,000 | 3 | 2 min 50 s | 6.3 GB |
| 14,000 to 16,245 | 2 | 5 min 20 s | 9.7 GB |

susieR fitted these windows, and susie-torch has not been timed on them.
Times leave out the LD download, and memory is the largest in each row. Time
grows faster than the variant count: the two largest windows held about twice
the variants of a typical one and took nearly seven times as long.

## Sniff priors

`priors: sniff` computes the priors of
[Srivastava et al. (2025)](https://doi.org/10.1101/2025.07.09.663936) for the
GWAS before fine-mapping it. PolyFun estimates each variant's prior from 187
baseline-LF annotations and 102 annotations that summarise Borzoi's
predictions of variant effects, with UK Biobank LD. gwas2atlas writes the
summary statistics, after its own filters and liftover, in PolyFun's input
format and runs four steps in PolyFun's own environment:

1. `munge_polyfun_sumstats.py`, with `min_maf` and `min_info` from the config
2. `polyfun.py --compute-h2-L2`, with both annotation sets
3. `polyfun.py --compute-ldscores --ld-ukb`, one chromosome at a time, with
   the UK Biobank LD in `finemap.ld_dir`
4. `polyfun.py --compute-h2-bins`

Fine-mapping then reads `out_dir/sniff/polyfun.{chrom}.snpvar_constrained.gz`
as its priors. Each step logs to `out_dir/sniff`. A rerun starts at the first
unfinished step; new summary statistics or settings start from step 1.

**Setup.** PolyFun runs from the code the paper used, a fork pinned to its
`sniff-paper-v1` tag, in an environment of its own:

```bash
git clone --branch sniff-paper-v1 https://github.com/DivyanshiSrivastava/polyfun_sniff
micromamba create -n polyfun -c conda-forge python=3.11 "pandas<2" "numpy<2" "bitarray<3" "scikit-learn<1.2" "networkx<3" "pandera<0.24" "setuptools<81" scipy pyarrow tqdm pandas-plink rpy2 r-base r-susier=0.11.92 r-ckmeans.1d.dp "libblas=*=*openblas"
```

The fork needs scikit-learn below 1.2 and networkx below 3, pandas-plink needs
pandera below 0.24, and PolyFun imports `pkg_resources`, which setuptools 81
dropped. Installing a package later can lift a pin (it lifted pandas to 2.3 on
the test machine), so give them all at once. That command gives Python
3.11.17, pandas 1.5.3, numpy 1.26.4, bitarray 2.9.3, scikit-learn 1.1.3,
networkx 2.8.8, scipy 1.17.1, pyarrow 21.0.0, rpy2 3.5.11, pandas-plink 2.3.2,
pandera 0.22.1, R 4.1.3, susieR 0.11.92, Ckmeans.1d.dp 4.3.4 and OpenBLAS
0.3.34. The fork's own tests pass in it, apart from the FINEMAP test, which
needs the FINEMAP program.

Then download the annotations, their LD scores and the regression weights
once, into a directory every config can name as `sniff.annotations`:

```bash
gwas2atlas-sniff-annotations /path/to/sniff_annotations
```

That fetches 154 files, 65.0 GB, from the authors' public bucket
`gs://seqnn-share/sniff/`, checks each against the bucket's MD5 and keeps
files already there. On the test machine it took 39 s per GB, about 45
minutes in all.

**Published LD scores.** Computing the Borzoi LD scores with
`compute_ldscores_from_ld.py` reads all 933 UK Biobank windows on a 3 Mb
stride, 1.04 TB. Timed on chromosome 22 on 4 CPUs and scaled by each window's
variant count, it would take about 11.4 hours, and the largest window
(chr8:3-6 Mb, 51,229 variants) needs about 32 GB of memory. Recomputed from
public inputs, chromosome 22 matched the published file for all 271,699
variants to within 0.0003, so gwas2atlas uses the published files.

**Cost per GWAS.** Step 3 reads the same 933 windows, reusing those in
`ld_dir` and downloading the rest. Through PolyFun's code with 30 bins, one
chromosome 22 window took 54 s, close to the 58 s the LD-score step took, so
expect about 10.6 hours for the genome. Step 3's memory grows with the square
of a window's variant count, from 5.7 GB at 24,329 variants to about 22 GB for
the largest window. Step 2 reads the LD scores of all 289 annotations for 19.3
million variants at once, which take 52 GB in memory (chromosome 22 measured,
scaled by variant count) before PolyFun copies them to merge in the summary
statistics. Run Sniff priors on a node with well over 64 GB. No step has run
on a real GWAS yet; these numbers come from chromosome 22.

**Validation.** It has not been run. Reproducing one of the paper's 15 UK
Biobank traits needs that trait's BOLT-LMM summary statistics, which are in
the requester-pays bucket `gs://broad-alkesgroup-public-requester-pays` and
need a Google Cloud billing project to download, and a machine with the
memory above. To match the paper's input, map `z` to the square root of
`CHISQ_BOLT_LMM` with the sign of `BETA`, as PolyFun's munging does, and set
`sumstats.n` to the `N` in the published results. Then compare each
`polyfun.{chrom}.snpvar_constrained.gz` with the `SNPVAR` column of
`gs://seqnn-share/sniff/sniff_results_ukb_15/sniff/<trait>.<chrom>.txt.gz`,
matching on `CHR`, `BP`, `A1` and `A2`. Checked so far: the commands
gwas2atlas runs, against a stand-in for PolyFun, and all four steps of the
real PolyFun on PolyFun's example data, 3,475 variants with LD windows built
from its example panel.

## SuSiE engines

gwas2atlas fits each region with
[susie-torch](https://github.com/Lorcan7274/susie-torch), a PyTorch
implementation of SuSiE, inside its own process. With
`finemap.engine: susier`, or with `finemap.rscript` set and no engine, it
starts R for each region and fits with susieR.

**Settings.** Both engines fit the model PolyFun fits. Each effect starts
from a prior variance of 0.0001, and a credible set counts only if every pair
of its variants has an absolute correlation of at least 0.5. Both are given
the LD rounded to float32 and the sample size cut to a whole number, so they
fit the same numbers. susie-torch follows susieR 0.12.35. susieR 0.14.2
applies unequal prior weights differently, so with `priors` and that release
the two engines can differ.

**Agreement.** The engines have been compared on:

- One simulated region under seven settings, in gwas2atlas's tests, which fit
  with both engines wherever R is installed. The PIPs agree to within
  0.000001, and the credible sets, convergence and LD mismatch match.
- 300 random simulated regions of 2 to 149 variants, each under random
  settings. Both engines stopped on the same 10 regions with the same error.
  On the other 290 the PIPs agree to within 0.000001, and convergence and LD
  mismatch match. The credible sets match in all 221 regions fitted at a
  coverage below 1. At `coverage: 1` they match in 68 of 69 regions and
  differ by one variant in the other.
- One UK Biobank window, chr22:40,000,001-43,000,001, with 8,000 of its
  18,343 variants and Z-scores drawn from its LD, run through gwas2atlas with
  each engine. Both gave the same three credible sets, 20 variants in all,
  with PIPs within 5e-10.
- Twenty loci of the Alzheimer's disease GWAS GCST90027158 with UK Biobank
  LD, in
  [susie-torch's validation](https://github.com/Lorcan7274/susie-torch/blob/main/validation/README.md#real-gwas-loci).
  susie-torch's command line fitted the files gwas2atlas wrote for susieR. It
  gave the same credible sets, with PIPs within 4.5e-9.

No whole GWAS has been fitted with susie-torch through gwas2atlas, and
gwas2atlas has not run it on a GPU.

**Speed.** On the chromosome 22 window above, on 4 CPUs, the fit took 32 s
with susie-torch and 79 s with susieR on OpenBLAS.
[susie-torch's benchmark](https://github.com/Lorcan7274/susie-torch/blob/main/bench/README.md)
has it 2 to 3 times faster than susieR on 8 CPU cores. On an NVIDIA H200 it
was 11 times faster at 2,000 variants and 82 times faster at 16,000.

**Device and precision.** The fits run on a GPU when PyTorch finds one, and
the log names the device when fine-mapping starts. `finemap.device: cpu`
keeps them on the CPU, and `cuda:1` picks the second GPU. Any other name, or
a GPU PyTorch does not find, stops the run before the summary statistics are
read. In susie-torch's benchmark a fit of 16,000 variants used 11.5 GiB of
GPU memory. When a region does not fit in the GPU's memory, gwas2atlas fits
it on the CPU and the log names the region.

`finemap.dtype: float32` fits in single precision, which takes less memory.
On the chromosome 22 window above, on the CPU, the float64 fit added 2.0 GB
to the memory gwas2atlas was using and the float32 fit added 0.7 GB. The two
gave the same credible sets, with PIPs within 2e-8. On the twenty Alzheimer's
loci float32 also gave the same credible sets as float64, with PIPs up to
0.0028 away at APOE.

On the CPU, set `OMP_NUM_THREADS` to the number of CPUs the job asked for, as
`scripts/gwas2atlas.sbatch` does.

**Reruns.** Each saved fit records the engine, its version and, for
susie-torch, the commit pip installed it from. A rerun fits a region again
after a change of `engine` or `dtype`, and reuses it after a change of
`device`.

**R and OpenBLAS.** `engine: susier` needs R with the `susieR` package, and
`finemap.rscript` when the `Rscript` to use is not the first on `PATH`. R
does SuSiE's matrix products in its BLAS library. With R's reference BLAS,
one window of 15,000 variants took about an hour, and a 12-hour job timed out
after a dozen windows. This environment uses OpenBLAS:

```bash
mamba create -n susie -c conda-forge r-base=4.4 r-susier=0.12.35 "libblas=*=*openblas"
```

Set `OPENBLAS_NUM_THREADS` to the number of CPUs the job asked for.
`scripts/gwas2atlas.sbatch` sets it from `SLURM_CPUS_PER_TASK`. In R,
`sessionInfo()` names the BLAS library in use.
