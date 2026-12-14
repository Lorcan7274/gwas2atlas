# Details

The README covers running gwas2atlas. This page holds the evidence and the
rules behind it.

## Validation against the PTSD fine-mapping

The test case was the European PTSD GWAS of
[Nievergelt et al. (2024)](https://doi.org/10.1038/s41588-024-01707-9). Its
authors fine-mapped their own loci, about 180 kb wide, with UK Biobank LD, at
most two causal variants per locus, PolyFun's priors and
`estimate_residual_variance` on. The defaults fine-map 3 Mb windows with ten
causal variants, no priors and `estimate_residual_variance` off.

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
  Other R failures, such as a missing susieR or running out of memory, stop
  the run.

## Genome builds

When `output_chain` is set, the command lifts the fine-mapped variants to
GRCh38 unless `finemap.ld_build` is `hg38`. `ld_build` defaults to `hg19`
whenever the config has `ld: ukb` or `method: polyfun`, and to `hg38`
otherwise. Set `ld_build: hg38` for PolyFun results on GRCh38. Without
`ld: ukb`, a plink panel or `method: abf` cannot tell the build, so the
command asks for `ld_build` whenever `output_chain` is set.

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

Times leave out the LD download, and memory is the largest in each row. Time
grows faster than the variant count: the two largest windows held about twice
the variants of a typical one and took nearly seven times as long.
