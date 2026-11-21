#!/bin/bash
#SBATCH --partition=teach
#SBATCH --cpus-per-task=2
#SBATCH --mem=10G
#SBATCH --time=02:00:00
#SBATCH --output=logs/htseq_test.%j.out

set -euo pipefail

DIR="/project/stuckert/aabdulsh/rice_rnaseq"
cd "$DIR"

BAM="$DIR/alignment/SRR14575440_Aligned.out.bam"
GTF="$DIR/reference/IRGSP-1.0_representative_transcript_exon_2026-02-05.gtf"
OUTPUT="$DIR/counts/SRR14575440.gene.counts"

mkdir -p "$DIR/counts"

echo "Starting HTSeq counting"

htseq-count \
    -f bam \
    -r name \
    -s reverse \
    -t exon \
    -i gene_id \
    "$BAM" "$GTF" > "$OUTPUT"

echo "HTSeq counting completed"
