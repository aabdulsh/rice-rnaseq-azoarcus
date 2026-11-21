#!/bin/bash
#SBATCH --partition=teach
#SBATCH --cpus-per-task=2
#SBATCH --mem=15G
#SBATCH --time=12:00:00
#SBATCH --output=logs/process_batch1.%j.out

set -euo pipefail

DIR="/project/stuckert/aabdulsh/rice_rnaseq"
cd "$DIR"

module load sratoolkit/3.4.1
module load java/25.0.4

FASTQC="$DIR/../FastQC/fastqc"
FASTP="$DIR/../lab7/software/fastp"
STAR="$DIR/../lab7/STAR-2.7.11b/bin/Linux_x86_64/STAR"
GTF="$DIR/reference/IRGSP-1.0_representative_transcript_exon_2026-02-05.gtf"
INDEX="$DIR/star_index"

mkdir -p raw_data trimmed_data fastqc_results
mkdir -p fastp_reports alignment counts temp_fastq

while IFS= read -r RUN
do
    [ -n "$RUN" ] || continue

    echo "=================================="
    echo "Processing $RUN"
    echo "=================================="

    # Check shared filesystem capacity
    FREE_KB=$(df -Pk "$DIR" | awk 'NR==2 {print $4}')
    if [ "$FREE_KB" -lt 26214400 ]; then
        echo "Less than 25 GiB available. Stopping safely."
        exit 1
    fi

    # STEP 1: Download sequencing data
    if [ ! -s "raw_data/$RUN/$RUN.sra" ]; then
        prefetch "$RUN" --output-directory "$DIR/raw_data"
    fi

    # STEP 2: Convert to paired-end FASTQ
    if [ ! -s "raw_data/${RUN}_1.fastq" ] || \
       [ ! -s "raw_data/${RUN}_2.fastq" ]; then

        fasterq-dump "raw_data/$RUN/$RUN.sra" \
            --split-files \
            --threads 2 \
            --outdir raw_data \
            --temp temp_fastq
    fi

    # STEP 3: FastQC
    "$FASTQC" --threads 2 \
        --outdir fastqc_results \
        "raw_data/${RUN}_1.fastq" \
        "raw_data/${RUN}_2.fastq"

    # STEP 4: Paired-end trimming
    "$FASTP" \
        -i "raw_data/${RUN}_1.fastq" \
        -I "raw_data/${RUN}_2.fastq" \
        -o "trimmed_data/${RUN}_1.trimmed.fastq.gz" \
        -O "trimmed_data/${RUN}_2.trimmed.fastq.gz" \
        -w 2 \
        -h "fastp_reports/${RUN}.html" \
        -j "fastp_reports/${RUN}.json" \
        --dont_overwrite

    # STEP 5: STAR alignment
    "$STAR" --runMode alignReads \
        --runThreadN 2 \
        --genomeDir "$INDEX" \
        --readFilesIn \
            "trimmed_data/${RUN}_1.trimmed.fastq.gz" \
            "trimmed_data/${RUN}_2.trimmed.fastq.gz" \
        --readFilesCommand zcat \
        --outSAMtype BAM Unsorted \
        --outFileNamePrefix "alignment/${RUN}_"

    # STEP 6: HTSeq gene counting
    htseq-count \
        -f bam \
        -r name \
        -s reverse \
        -t exon \
        -i gene_id \
        "alignment/${RUN}_Aligned.out.bam" \
        "$GTF" > "counts/${RUN}.gene.counts.tmp"

    mv "counts/${RUN}.gene.counts.tmp" \
       "counts/${RUN}.gene.counts"

    echo "Completed $RUN"
done < metadata/batch1.txt

echo "All Batch 1 runs completed"
