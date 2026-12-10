#!/usr/bin/env bash
# Build a plink reference panel for one ancestry from the 1000 Genomes 30x phased release (GRCh38).
#   bash scripts/build_1000g_panel.sh OUT_DIR [SUPERPOP=EUR] [CHROMS="1 2 ... 22"]
set -euo pipefail

OUT=${1:?usage: build_1000g_panel.sh OUT_DIR [SUPERPOP] [CHROMS]}
POP=${2:-EUR}
CHROMS=${3:-$(seq 1 22)}
PLINK=${PLINK:-plink}
MAF=${MAF:-0.01}
BASE=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage
VCFS=$BASE/working/20220422_3202_phased_SNV_INDEL_SV

mkdir -p "$OUT/vcf"
curl -fsS -o "$OUT/samples.txt" "$BASE/20130606_g1k_3202_samples_ped_population.txt"
awk -v p="$POP" 'NR > 1 && $7 == p && $3 == 0 && $4 == 0 {print $2, $2}' "$OUT/samples.txt" > "$OUT/keep_$POP.txt"
N=$(wc -l < "$OUT/keep_$POP.txt")
[ "$N" -gt 0 ] || { echo "no samples for superpopulation $POP (AFR AMR EAS EUR SAS)" >&2; exit 1; }
echo "$POP: $N samples with no parent in the panel"

: > "$OUT/merge_$POP.txt"
for C in $CHROMS; do
  V=$OUT/vcf/chr$C.vcf.gz
  [ -s "$V" ] || curl -fS --retry 4 -C - -o "$V" \
    "$VCFS/1kGP_high_coverage_Illumina.chr$C.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
  "$PLINK" --vcf "$V" --double-id --keep "$OUT/keep_$POP.txt" \
    --snps-only just-acgt --biallelic-only strict --maf "$MAF" \
    --keep-allele-order --make-bed --out "$OUT/${POP}_chr$C" > /dev/null
  echo "$OUT/${POP}_chr$C" >> "$OUT/merge_$POP.txt"
  echo "chr$C: $(wc -l < "$OUT/${POP}_chr$C.bim") variants"
done

if [ "$(wc -l < "$OUT/merge_$POP.txt")" -gt 1 ]; then
  "$PLINK" --merge-list "$OUT/merge_$POP.txt" --keep-allele-order --make-bed --out "$OUT/1000G_$POP" > /dev/null
else
  for X in bed bim fam; do cp "$(cat "$OUT/merge_$POP.txt").$X" "$OUT/1000G_$POP.$X"; done
fi
echo "panel: $OUT/1000G_$POP  ($(wc -l < "$OUT/1000G_$POP.bim") variants, $N samples)"
