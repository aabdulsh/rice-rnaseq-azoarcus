#!/bin/bash
#SBATCH --partition=teach
#SBATCH --cpus-per-task=2
#SBATCH --mem=15G
#SBATCH --time=02:00:00
#SBATCH --output=logs/star_align_test.%j.out

set -euo pipefail

DIR="/project/stuckert/aabdulsh/rice_rnaseq"
cd "$DIR"

STAR="/project/stuckert/aabdulsh/lab7/STAR-2.7.11b/bin/Linux_x86_64/STAR"

INDEX="$DIR/star_index"
RUN="SRR14575440"

READ1="$DIR/trimmed_data/${RUN}_1.trimmed.fastq.gz"
READ2="$DIR/trimmed_data/${RUN}_2.trimmed.fastq.gz"

mkdir -p "$DIR/alignment"

echo "Starting STAR alignment for $RUN"

"$STAR" --runMode alignReads \
    --runThreadN 2 \
    --genomeDir "$INDEX" \
    --readFilesIn "$READ1" "$READ2" \
    --readFilesCommand zcat \
    --outSAMtype BAM Unsorted \
    --outFileNamePrefix "$DIR/alignment/${RUN}_"

echo "STAR alignment completed for $RUN"
