#!/bin/bash
# Run one GWAS as a batch job:  sbatch scripts/gwas2atlas.sbatch config/my_gwas.yaml
# CPU only. Each locus is checkpointed, so resubmitting after a timeout continues where it stopped.
#SBATCH --job-name=gwas2atlas
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=gwas2atlas_%j.out

set -euo pipefail
CONFIG=${1:?usage: sbatch gwas2atlas.sbatch CONFIG.yaml}
# SETUP is whatever makes gwas2atlas, plink and Rscript visible, e.g. "module load R plink && conda activate g2a"
[ -n "${SETUP:-}" ] && eval "$SETUP"
for tool in gwas2atlas Rscript; do
  command -v "$tool" > /dev/null || { echo "FATAL: $tool is not on PATH; set SETUP" >&2; exit 1; }
done
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
gwas2atlas "$CONFIG"
