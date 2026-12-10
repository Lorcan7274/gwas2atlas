# gwas2atlas

Takes one GWAS's summary statistics, fine-maps it, and writes the two tables
the Cherimoya cell-type atlas pipeline reads as input.

The atlas pipeline can currently use only GWAS that Open Targets has already
fine-mapped, and only their variants with a PIP of 0.10 or more. This puts a
fine-mapping stage in front of it, so any GWAS with summary statistics can go
in and the PIP floor is yours to set.

It does not contain the atlas pipeline, the Cherimoya models, or any data.

## Status

The Python stages run and are tested on synthetic loci (`pytest`). The two
steps that call outside tools, `plink` for LD and `susieR` for fine-mapping,
are written but have not been run against the real tools yet. Until they
have, `finemap.method: abf` runs the whole command with no LD and no R.

Not built yet: liftover (positions must already be GRCh38), submitting Slurm
jobs, and starting the atlas pipeline once the tables are written.

## Install

```bash
pip install -e ".[genome,test]"
```

The `susie` method also needs `plink` 1.9 on the path and R with `susieR`.

## Run

```bash
gwas2atlas config/example.yaml
```

Copy `config/example.yaml` and edit it for your GWAS. Each stage writes into
`out_dir`, and a rerun reuses the cleaned summary statistics and any locus
already fine-mapped.

## Stages

| Stage | What it does | Writes |
|---|---|---|
| 1 sumstats | Keeps autosomal biallelic SNVs, computes Z, and makes `ref` the hg38 base, re-signing the effect where the alleles were swapped | `sumstats.parquet` |
| 2 loci | Merges genome-wide significant variants closer than `gap` into one locus and pads each side | `loci.tsv` |
| 3 finemap | Per locus: LD from the reference panel with `plink`, then `susie_rss` | `finemap/locus_<id>.parquet` |
| 4 tables | Keeps credible-set members with PIP of at least `pip_min` and writes the atlas inputs | the two tables below |

Stage 1 stops if no genome FASTA is given, because every effect sign
downstream depends on `ref` being the reference base. Set
`allow_unverified_alleles: true` to skip the check on purpose.

Stage 3 leaves a locus out, and says so, when `susieR`'s consistency estimate
between the Z-scores and the LD panel exceeds `max_ld_mismatch`. A panel that
does not match the GWAS's ancestry produces false signals, so a mismatched
locus is dropped instead of fine-mapped.

## Fine-mapping methods

`susie` allows several causal variants per locus and needs a reference panel
in `plink` format whose ancestry matches the GWAS.

`abf` assumes one causal variant per locus and uses Wakefield approximate
Bayes factors, so it needs no LD. Use it to check a `susie` run or to test
the command.

## Output tables

These are the contract with the atlas pipeline. The columns copy what its
`01d_prepare_opentargets.py` writes, so its scoring and enrichment steps read
them unchanged.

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
| `studyLocusId` | `<study_id>_<locus>_<credible set>` |
| `pip` | posterior inclusion probability |
| `zScore` | the variant's GWAS Z, for the alternate allele |
| `study_n_sets` | credible sets in this study |
| `trait_n_studies` | 1 |

If `scored_variants` points at a variant table that has already been scored,
stage 4 also writes `<study_id>_unscored_GR38.txt` with the variants that are
new. Only those need GPU time.

## Tests

```bash
pytest
```
