#!/bin/bash
#SBATCH --partition=teach
#SBATCH --cpus-per-task=2
#SBATCH --mem=15G
#SBATCH --time=02:00:00
#SBATCH --output=logs/rice_star_index.%j.out

set -e

# Project directories
DIR="/project/stuckert/aabdulsh/rice_rnaseq"
cd "$DIR"

# STAR executable
STAR="/project/stuckert/aabdulsh/lab7/STAR-2.7.11b/bin/Linux_x86_64/STAR"

# Rice reference files
GENOME="$DIR/reference/IRGSP-1.0_genome.fasta"
GTF="$DIR/reference/IRGSP-1.0_representative_transcript_exon_2026-02-05.gtf"

# STAR index output
INDEX="$DIR/star_index"
mkdir -p "$INDEX"

if [ ! -s "$INDEX/Genome" ]; then
    echo "Generating rice STAR genome index"
"$STAR" --runMode genomeGenerate \
    --runThreadN 2 \
    --genomeDir "$INDEX" \
    --genomeFastaFiles "$GENOME" \
    --sjdbGTFfile "$GTF" \
    --sjdbGTFfeatureExon exon \
    --genomeSAindexNbases 13 \
    --limitGenomeGenerateRAM 13000000000
else
    echo "STAR genome index already exists"
fi

echo "STAR indexing step finished"
