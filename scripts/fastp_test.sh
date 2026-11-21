#!/bin/bash
#SBATCH --partition=teach
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=logs/fastp_test.%j.out

set -euo pipefail

DIR="/project/stuckert/aabdulsh/rice_rnaseq"
cd "$DIR"

FASTP="/project/stuckert/aabdulsh/lab7/software/fastp"
RUN="SRR14575440"

mkdir -p trimmed_data fastp_reports

"$FASTP" \
    -i "raw_data/${RUN}_1.fastq" \
    -I "raw_data/${RUN}_2.fastq" \
    -o "trimmed_data/${RUN}_1.trimmed.fastq.gz" \
    -O "trimmed_data/${RUN}_2.trimmed.fastq.gz" \
    -w 2 \
    -h "fastp_reports/${RUN}.html" \
    -j "fastp_reports/${RUN}.json" \
    --dont_overwrite

echo "fastp trimming completed for ${RUN}"
