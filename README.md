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
each setting. A rerun in the same `out_dir` reuses each region already
fine-mapped with the same settings, input, code and susieR version, and fits
the rest again.

The command works across two genome builds. UK Biobank LD is on GRCh37, so
give the summary statistics in GRCh37 or set `sumstats.chain` to convert
them. The tables are on GRCh38, so set `output_chain` to a chain file from
GRCh37 to GRCh38 and `genome_fasta` to a GRCh38 FASTA. When `output_chain`
is set, the command lifts the fine-mapped variants unless `finemap.ld_build`
is `hg38`. That setting is `hg19` by default for UK Biobank LD and PolyFun
results. With a plink panel or `method: abf` the command cannot tell the
build, so it asks for `finemap.ld_build` whenever `output_chain` is set. The
command uses the FASTA to find which allele is the reference base, so that
every effect has the right sign.

On Slurm, run `sbatch scripts/gwas2atlas.sbatch config/my_gwas.yaml` and set
`SETUP` to the command that loads your environment.

## What it does

1. Cleans the summary statistics. They can give effect sizes with standard
   errors, or Z-scores.
2. Picks the regions to fine-map. With UK Biobank LD these are the 3 Mb
   windows that hold a genome-wide significant variant. `loci.file` names a
   table of your own regions to use instead.
3. Fine-maps each region with SuSiE. Each variant gets a posterior inclusion
   probability (PIP), the probability that it is causal. A credible set is a
   group of correlated variants that holds a causal variant with 95%
   probability.
4. Converts the variants in credible sets to GRCh38 and writes the two
   tables.
5. Runs the shell commands listed under `after`, such as the job that scores
   the variants.

## Validation

With the settings its authors used, the command reproduces a published
fine-mapping. The defaults are different settings, and they give a different
result.

The test was the European-ancestry PTSD GWAS of
[Nievergelt et al. (2024)](https://doi.org/10.1038/s41588-024-01707-9). Its
authors fine-mapped their own loci, about 180 kb wide, with UK Biobank LD and
at most two causal variants per locus. They also used PolyFun's priors, which
give each variant a prior probability of being causal from its functional
annotation. They report a credible set at 67 loci. The defaults fine-map
3 Mb windows, use no priors and allow ten causal variants. They also leave
`estimate_residual_variance` off, and the authors' run had it on.

| Settings | Loci with a credible set | Loci where the highest-PIP variant is the published one |
|---|---|---|
| The authors' settings | 67 of 67 | 65 of 66 |
| Defaults with `priors` | 49 of 67 | 44 of 48 |
| Defaults | 53 of 67 | 17 of 52 |

At each locus, the last column compares the highest-PIP variant in the
command's credible sets with the highest-PIP variant in Supplementary
Table 12, the authors' list of credible-set variants. Each row counts only
the loci that have a credible set and appear in Table 12, which lists
variants for 66 of the 67 loci.

With the authors' settings, the credible sets at each of the 67 loci hold
as many variants as Supplementary Table 11 gives for that locus, 2,152 in
all. Table 12 lists 2,069 of them, and the command's PIP for each is
within 0.00001 of the published value. This needs locus 24 fitted on
chr5:92,362,700-92,538,853, the region Supplementary Table 6 gives. That
region holds the 332 variants Table 11 counts for the locus. The narrower
start and stop Table 11 prints hold 307, which give 41 credible-set
variants and move eight PIPs by up to 0.0013.

The other 83 variants have no published PIP. Table 12 lists only variants
that also appear in Supplementary Table 10. That table holds the variants
whose squared correlation (r²) with one of the authors' independent
significant variants is at least 0.6 in the 1000 Genomes European panel.
The one mismatch under the authors' settings is at a locus where the
credible set has 27 variants and Table 12 lists 23. The variant the
command ranks highest is one of the four left out.

The priors decide which variant gets the highest PIP. The published analysis
used them too, so this agreement cannot show which ranking is right.

The window width decides whether a weak signal gets a credible set at all.
All 18 loci that have no set in the second row get one when the window is
narrowed to the published locus and nothing else changes. At two of them,
loci 38 and 75, a neighbouring 3 Mb window does find a set, but the merge
leaves it out, as Output explains.

A credible set must also be pure: every pair of its variants must have a
correlation of at least 0.5 in absolute value. susieR, and so PolyFun, checks
only a random 100 variants of a larger set. Under the defaults, two sets on
chromosome 17, of 1,305 and 1,375 variants in neighbouring windows, fail when
every pair is checked. The first passed the random check in about five runs
of six. The command checks every pair, so neither set counts and the same
command always gives the same tables.

On a single window with `estimate_residual_variance` on, the command also
gives the same PIPs and credible sets as PolyFun's own `finemapper.py`. The
one difference is an indel that the command leaves out because the LD panel
lists its position in both allele orders.

Three things are untested. The command has not run on a cluster. It has not
run on a GWAS that keeps variants rarer than 1%, which puts more variants in
each window. Its tables have not been fed to the atlas scorer.

## Choosing settings

Under `finemap`, choose where the LD comes from:

| Setting | What it does | Use it when |
|---|---|---|
| `ld: ukb` | downloads UK Biobank LD for each 3 Mb window | the GWAS is of European ancestry |
| `ld_bfile` | computes LD from a `plink` panel | UK Biobank LD does not fit the ancestry |
| `method: polyfun` | skips fine-mapping and reads PolyFun's results | PolyFun has already fine-mapped the GWAS |
| `method: abf` | uses no LD and assumes one causal variant per region | you want a quick check |

`scripts/build_1000g_panel.sh` builds a `plink` panel from 1000 Genomes.
Treat small panels with care. A panel of 525 samples returned 8 credible
sets at one locus, and UK Biobank LD supported none of them.

Two more settings change the result, as Validation shows:

- `priors` gives each variant PolyFun's prior in place of an equal one. List
  the two `snpvar_meta` files in PolyFun's repository, which hold priors
  computed from 15 UK Biobank traits, or files from your own PolyFun run.
- `loci.file` replaces the 3 Mb windows with your own regions. Narrow
  regions keep credible sets for weak signals that the windows lose.

## Output

| File | Contents |
|---|---|
| `<study_id>_variants_GR38.txt` | one row per variant in a credible set, for the scorer |
| `<study_id>_assignments.parquet` | one row per variant per credible set, with its PIP and Z-score, for the enrichment step |
| `<study_id>_unscored_GR38.txt` | the variants missing from `scored_variants`, if you set it |

The columns match the tables the atlas pipeline builds from Open Targets.
Where two overlapping windows find the same credible set, the tables report
it once. As in PolyFun, a set counts first in the window its top variant
sits nearest the middle of. A set from any other window counts after those,
and only if the top variant's own window also puts it in a set. A set that shares a
variant with one already counted is dropped. When a dropped set's top
variant ends up in no set, the log names the set. Under the defaults, this
left 5 of the 67 published loci without a set.

With `method: polyfun`, give PolyFun's per-window result files. They carry
the distance of each variant from the window's middle, so the command can
merge them the same way. PolyFun's aggregated file splits a credible set
that crosses a 1 Mb boundary into two.

## What the tables leave out

- Variants in no credible set are left out, whatever their PIP. Under the
  defaults, the PTSD GWAS had five such variants with a PIP above 0.5.
- Credible-set variants with a PIP below `pip_min`, 0.001 by default, are
  left out.
- Indels are fine-mapped but left out, because the atlas scorer takes only
  single-base changes.
- Only chromosomes 1 to 22 are fine-mapped.
- With `ld: ukb`, three regions of long-range LD are skipped, on chromosomes
  6, 8 and 11. A window that overlaps one is fine-mapped on its variants
  outside the region. Srivastava's PolyFun fork leaves such windows out by
  default, and upstream PolyFun keeps them.
- A region is dropped, and named in the log, when its Z-scores disagree with
  the LD reference by more than `max_ld_mismatch`, or when SuSiE stops with
  an error on it. A region where SuSiE does not converge is kept and named in
  the log.
- A variant listed twice with different statistics is left out. So is an
  indel at a position that the LD panel or the prior files list in both
  allele orders, because it cannot be told which of the two it is.

## Time and memory

The PTSD GWAS has 7.0 million variants, which made 215 windows. On 4 CPUs,
fine-mapping took 3.5 hours, one window at a time, and peaked at 9.7 GB of
memory. Downloading the LD took another 66 minutes and 235 GB of disk, about
1 GB per window. The other steps took under a minute. The LD files stay in
`ld_dir`, so a later run downloads only the windows it lacks.

The cost of a window grows with the number of GWAS variants in it:

| GWAS variants in the window | Windows timed | Time | Peak memory |
|---|---|---|---|
| under 4,000 | 6 | 15 s | 2.3 GB |
| 4,000 to 6,000 | 26 | 29 s | 2.9 GB |
| 6,000 to 8,000 | 91 | 48 s | 3.5 GB |
| 8,000 to 10,000 | 56 | 65 s | 4.3 GB |
| 10,000 to 12,000 | 7 | 2 min | 5.5 GB |
| 12,000 to 14,000 | 3 | 2 min 50 s | 6.3 GB |
| 14,000 to 16,245 | 2 | 5 min 20 s | 9.7 GB |

Each time is the median for its row and leaves out the download. Each memory
figure is the largest in its row.

Time grows faster than the variant count. The two largest windows held about
twice the variants of a typical one and took nearly seven times as long. No
window above 16,245 variants has been run, so the Slurm script asks for
64 GB.

## Tests

```bash
pytest
```
