#!/bin/bash
#SBATCH --job-name=install_deseq2
#SBATCH --partition=teach
#SBATCH --cpus-per-task=2
#SBATCH --mem=15G
#SBATCH --time=03:00:00
#SBATCH --output=logs/install_deseq2.%j.out

set -euo pipefail

DIR="/project/stuckert/aabdulsh/rice_rnaseq"
cd "$DIR"

module load miniforge/25.11.0

export CONDA_PKGS_DIRS="$DIR/conda_pkgs"
mkdir -p "$CONDA_PKGS_DIRS"

ENV="$DIR/r_deseq2_env"

echo "Installing R and DESeq2..."

conda create -y \
    --prefix "$ENV" \
    --override-channels \
    -c conda-forge \
    -c bioconda \
    r-base \
    bioconductor-deseq2 \
    r-ggplot2 \
    r-pheatmap

echo "Checking installation..."

"$ENV/bin/Rscript" -e '
library(DESeq2)
library(ggplot2)
library(pheatmap)
cat("DESeq2 version:", as.character(packageVersion("DESeq2")), "\n")
cat("Installation successful!\n")
'
