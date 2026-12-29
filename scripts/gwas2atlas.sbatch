#!/bin/bash
# Run one GWAS as a batch job:  sbatch scripts/gwas2atlas.sbatch config/my_gwas.yaml
# It asks for CPUs only. To fit on a GPU, add your cluster's GPU request to the command, such as --gres=gpu:1.
# Each locus is checkpointed, so resubmitting after a timeout continues where it stopped.
#SBATCH --job-name=gwas2atlas
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=gwas2atlas_%j.out

set -euo pipefail
CONFIG=${1:?usage: sbatch gwas2atlas.sbatch CONFIG.yaml}
# SETUP makes gwas2atlas visible, with plink or Rscript if the config uses them, e.g. "module load plink && conda activate g2a"
[ -n "${SETUP:-}" ] && eval "$SETUP"
command -v gwas2atlas > /dev/null || { echo "FATAL: gwas2atlas is not on PATH; set SETUP" >&2; exit 1; }
# PyTorch reads the first and an OpenBLAS R, for engine: susier, the second
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
gwas2atlas "$CONFIG"
