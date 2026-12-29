# gwas2atlas

gwas2atlas fine-maps one GWAS and writes the two tables the Cherimoya
cell-type atlas takes as input. With it, the atlas can use any GWAS with
summary statistics, not only those Open Targets has fine-mapped. It follows
[Srivastava et al. (2025)](https://doi.org/10.1101/2025.07.09.663936): SuSiE
on 3 Mb windows with UK Biobank LD, and PolyFun's priors if you ask for them.

Not yet tested: the Slurm script, a GWAS with variants rarer than 1%,
feeding the tables to the atlas scorer, Sniff priors on a real GWAS, and
susie-torch on a whole GWAS or on a GPU.

## Install

```bash
pip install -e ".[genome,test]"
```

This installs [susie-torch](https://github.com/Lorcan7274/susie-torch), which
runs SuSiE, from GitHub, so pip needs `git`. PyTorch comes with it. On Linux
that is a download of several gigabytes that includes CUDA, and you can
[install a CPU-only PyTorch first](https://pytorch.org/get-started/locally/)
to avoid it. The fits run on an NVIDIA GPU when PyTorch finds one, and on the
CPU otherwise.

You also need `plink` 1.9 if you compute LD from your own panel.

## Run

```bash
cp config/example.yaml config/my_gwas.yaml   # then edit it for your GWAS
gwas2atlas config/my_gwas.yaml
```

The summary statistics need columns for chromosome, position, `ref`, `alt`
(the effect allele), and either `beta` and `se` or `z`. Give the sample size
as a column or as `sumstats.n`.

For a GWAS Catalog study, give its accession and harmonised file instead, as
`config/gwas_catalog.yaml` does. gwas2atlas then maps the columns itself,
takes the sample size and ancestry from the Catalog, and refuses `ld: ukb`
for a study under 80% European. [docs/details.md](docs/details.md#gwas-catalog-studies)
has the rules.

On Slurm, run `sbatch scripts/gwas2atlas.sbatch config/my_gwas.yaml` with
`SETUP` set to the command that loads your environment. During fine-mapping
the log names the region it is on, as region 37 of 215, with the time spent
and an estimate of the time left. A rerun in the same
`out_dir` reuses each region already fine-mapped with the same settings,
input, code and version of the SuSiE engine, and fits the rest again.

## Settings that matter

The comments in `config/example.yaml` explain its settings. These are the
ones to get right.

**How to fine-map**, under `finemap`:

| Setting | What it does | Use it when |
|---|---|---|
| `ld: ukb` | runs SuSiE with UK Biobank LD | the GWAS is of European ancestry |
| `ld_bfile` | runs SuSiE with LD from a `plink` panel | UK Biobank does not match the ancestry |
| `method: polyfun` | imports finished PolyFun results instead | PolyFun has fine-mapped the GWAS |
| `method: abf` | assumes one causal variant per region, needs `beta` and `se` | you want a quick check |

`scripts/build_1000g_panel.sh` builds a panel from 1000 Genomes. Panels of a
few hundred samples can report spurious credible sets: one of 525 samples
gave 8 at one locus, and UK Biobank LD supported none of them. Use `ld: ukb` whenever the
ancestry allows.

**SuSiE engine.** `engine: torch`, the default, fits with susie-torch.
`engine: susier` fits with susieR, which needs R, and so does a config that
sets `rscript` and no engine. At a coverage below 1 the two gave the same
credible sets in every comparison, with PIPs within 0.000001.
`device: cpu` keeps susie-torch off the GPU.
[docs/details.md](docs/details.md#susie-engines) has the comparison, the GPU
memory a fit takes and the R setup.

**Genome build.** Set `genome_fasta` to a GRCh38 FASTA, used to orient each
effect to the reference allele, and set the chain files for your case:

| Your case | `sumstats.chain` (to the LD build) | `output_chain` (to GRCh38) |
|---|---|---|
| `ld: ukb`, GRCh37 summary statistics | none | hg19ToHg38 |
| `ld: ukb`, GRCh38 summary statistics, as every GWAS Catalog harmonised file | hg38ToHg19 | hg19ToHg38 |
| GRCh38 panel from `build_1000g_panel.sh` | hg19ToHg38 for GRCh37 summary statistics | none |
| `method: polyfun` on GRCh37 | not read | hg19ToHg38 |

Other cases need `finemap.ld_build`, as
[docs/details.md](docs/details.md#genome-builds) explains.

**`priors`** lists PolyFun's per-variant priors, such as the two
`snpvar_meta` files in PolyFun's repository. They decide which variant ranks
highest in a credible set. `priors: sniff` computes Sniff priors for the GWAS
first, which takes a separate PolyFun environment, 65 GB of annotations and
at least 11 hours per GWAS; [docs/details.md](docs/details.md#sniff-priors)
has the setup.

**`loci.file`** replaces the 3 Mb windows with your own regions. Narrow
regions keep credible sets for weak signals that the windows lose.

## Output

| File | Contents |
|---|---|
| `<study_id>_variants_GR38.txt` | one row per credible-set variant, for the scorer |
| `<study_id>_assignments.parquet` | one row per variant per credible set, with its PIP and Z-score, for the enrichment step |
| `<study_id>_unscored_GR38.txt` | the variants not yet in the atlas's scored list (`scored_variants`), which still need scoring |

The columns match the tables the atlas builds from Open Targets. The tables
leave out:

- variants in no credible set, and credible-set variants with a posterior
  inclusion probability (PIP) below `pip_min`, 0.001 by default
- indels and other changes longer than one base, which the scorer cannot take
- chromosomes other than 1 to 22, and with `ld: ukb` the long-range LD
  regions on chromosomes 6, 8 and 11
- variants the LD reference lacks and, with `priors`, variants with no prior
- variants dropped by the quality filters, a liftover or the FASTA allele
  check, which the log counts
- a variant listed twice with different statistics, and an indel whose
  position the LD panel or prior files list in both allele orders
- regions whose Z-scores disagree with the LD by more than
  `max_ld_mismatch`, or where SuSiE stops with an error, which the log names

## Validation

The test case was the European PTSD GWAS of
[Nievergelt et al. (2024)](https://doi.org/10.1038/s41588-024-01707-9), which
reports a credible set at 67 loci.

| Settings | Loci with a credible set | Top variant matches the paper's |
|---|---|---|
| The authors' loci and settings | 67 of 67 | 65 of 66 |
| Defaults with `priors` | 49 of 67 | 44 of 48 |
| Defaults | 53 of 67 | 17 of 52 |

The last column counts loci where both the command and the paper's variant
list have a set. With the authors' loci and settings, the command gives the
published credible-set size at every locus and every published PIP to within
0.00001. The defaults use wider windows, more causal variants, no priors and no
residual-variance estimate. All three rows were fitted with susieR, and
susie-torch has not been run on this GWAS.
[docs/details.md](docs/details.md) has the full comparison.

## Time and memory

The PTSD GWAS has 7.0 million variants in 215 windows. On 4 CPUs with susieR,
fine-mapping took 3.5 hours and peaked at 9.7 GB of memory. The UK Biobank
LD for those windows took 66 minutes to download and 235 GB of disk, about
1 GB per window, and later runs reuse it from `ld_dir`.

susie-torch has not been timed on a whole GWAS. On one window of 8,000
variants on 4 CPUs, its fit took 32 s and susieR's took 79 s.

## Tests

```bash
pytest
```
