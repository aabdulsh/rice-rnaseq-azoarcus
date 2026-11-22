#!/bin/bash
#SBATCH --job-name=rice_deseq2
#SBATCH --partition=teach
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=logs/deseq2.%j.out

set -euo pipefail

cd /project/stuckert/aabdulsh/rice_rnaseq

export TMPDIR="${SLURM_TMPDIR:-/tmp}"

./r_deseq2_env/bin/Rscript scripts/run_deseq2.R
