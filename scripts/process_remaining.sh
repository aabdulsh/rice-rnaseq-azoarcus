#!/bin/bash
#SBATCH --job-name=rice_remaining
#SBATCH --partition=teach
#SBATCH --cpus-per-task=2
#SBATCH --mem=15G
#SBATCH --time=12:00:00
#SBATCH --output=logs/process_remaining.%j.out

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
REFERENCE_COUNTS="$DIR/sample_counts/GSM5320609.counts"

mkdir -p raw_data trimmed_data fastqc_results
mkdir -p fastp_reports alignment counts
mkdir -p temp_fastq sample_counts logs

# Validate the structure and gene IDs of each HTSeq output.
validate_count() {
    local FILE="$1"

    [[ -s "$FILE" ]] || return 1

    awk -F '\t' '
    BEGIN {genes=0; summary=0; valid=1}
    NF != 2 {valid=0}
    $1 ~ /^__/ {
        summary++
        if ($2 !~ /^[0-9]+$/) valid=0
        next
    }
    {
        genes++
        if ($2 !~ /^[0-9]+$/) valid=0
    }
    END {
        if (genes != 36061 || summary != 5 || !valid)
            exit 1
    }' "$FILE" || return 1

    diff -q \
        <(awk -F '\t' '$1 !~ /^__/ {print $1}' "$FILE") \
        <(cut -f1 "$REFERENCE_COUNTS") \
        >/dev/null
}

# Remove only large files belonging to a validated run.
cleanup_run() {
    local RUN="$1"

    validate_count "counts/${RUN}.gene.counts" || {
        echo "ERROR: Refusing cleanup; invalid count file for $RUN"
        return 1
    }

    [[ -s "raw_data/$RUN/$RUN.sra" ]] || return 1
    [[ -s "alignment/${RUN}_Log.final.out" ]] || return 1
    [[ -s "fastp_reports/${RUN}.json" ]] || return 1

    rm -f \
        "raw_data/${RUN}_1.fastq" \
        "raw_data/${RUN}_2.fastq" \
        "trimmed_data/${RUN}_1.trimmed.fastq.gz" \
        "trimmed_data/${RUN}_2.trimmed.fastq.gz" \
        "alignment/${RUN}_Aligned.out.bam"

    echo "Verified and cleaned intermediates for $RUN"
}

# Process one sequencing run.
process_run() {
    local RUN="$1"
    local COUNT_FILE="counts/${RUN}.gene.counts"

    echo "======================================"
    echo "Processing $RUN"
    echo "======================================"

    # Restart support: don't repeat successfully counted runs.
    if validate_count "$COUNT_FILE"; then
        echo "Valid counts already exist for $RUN; skipping processing."
        cleanup_run "$RUN"
        return
    fi

    # Ensure enough shared storage before starting another run.
    local FREE_KB
    FREE_KB=$(df -Pk "$DIR" | awk 'NR==2 {print $4}')

    if (( FREE_KB < 36700160 )); then
        echo "ERROR: Less than 35 GiB free. Stopping safely."
        exit 1
    fi

    # STEP 1: Download original SRA.
    if [[ ! -s "raw_data/$RUN/$RUN.sra" ]]; then
        prefetch "$RUN" --output-directory "$DIR/raw_data"
    fi

    [[ -s "raw_data/$RUN/$RUN.sra" ]] || {
        echo "ERROR: Missing SRA file for $RUN"
        exit 1
    }

    # Clear any partial output from a failed previous attempt.
    rm -f \
        "raw_data/${RUN}_1.fastq" \
        "raw_data/${RUN}_2.fastq" \
        "trimmed_data/${RUN}_1.trimmed.fastq.gz" \
        "trimmed_data/${RUN}_2.trimmed.fastq.gz" \
        "alignment/${RUN}_Aligned.out.bam" \
        "counts/${RUN}.gene.counts.tmp"

    # STEP 2: Convert SRA to paired-end FASTQ.
    fasterq-dump "raw_data/$RUN/$RUN.sra" \
        --split-files \
        --threads 2 \
        --outdir raw_data \
        --temp temp_fastq

    [[ -s "raw_data/${RUN}_1.fastq" ]]
    [[ -s "raw_data/${RUN}_2.fastq" ]]

    # STEP 3: FastQC.
    "$FASTQC" --threads 2 \
        --outdir fastqc_results \
        "raw_data/${RUN}_1.fastq" \
        "raw_data/${RUN}_2.fastq"

    # STEP 4: Paired-end trimming with fastp.
    "$FASTP" \
        -i "raw_data/${RUN}_1.fastq" \
        -I "raw_data/${RUN}_2.fastq" \
        -o "trimmed_data/${RUN}_1.trimmed.fastq.gz" \
        -O "trimmed_data/${RUN}_2.trimmed.fastq.gz" \
        -w 2 \
        -h "fastp_reports/${RUN}.html" \
        -j "fastp_reports/${RUN}.json"

    [[ -s "trimmed_data/${RUN}_1.trimmed.fastq.gz" ]]
    [[ -s "trimmed_data/${RUN}_2.trimmed.fastq.gz" ]]

    # STEP 5: STAR alignment.
    "$STAR" --runMode alignReads \
        --runThreadN 2 \
        --genomeDir "$INDEX" \
        --readFilesIn \
            "trimmed_data/${RUN}_1.trimmed.fastq.gz" \
            "trimmed_data/${RUN}_2.trimmed.fastq.gz" \
        --readFilesCommand zcat \
        --outSAMtype BAM Unsorted \
        --outFileNamePrefix "alignment/${RUN}_"

    [[ -s "alignment/${RUN}_Aligned.out.bam" ]]
    [[ -s "alignment/${RUN}_Log.final.out" ]]

    # STEP 6: HTSeq counting, using the same settings as Batch 1.
    htseq-count \
        -f bam \
        -r name \
        -s reverse \
        -t exon \
        -i gene_id \
        "alignment/${RUN}_Aligned.out.bam" \
        "$GTF" > "counts/${RUN}.gene.counts.tmp"

    # Only publish a complete, validated count file.
    if ! validate_count "counts/${RUN}.gene.counts.tmp"; then
        echo "ERROR: Invalid HTSeq counts for $RUN"
        exit 1
    fi

    mv "counts/${RUN}.gene.counts.tmp" "$COUNT_FILE"

    # Free space after successfully validating results.
    cleanup_run "$RUN"

    echo "COMPLETED: $RUN"
}

# Combine four SRR runs into one biological sample.
combine_sample() {
    local SAMPLE="$1"
    local LIST="metadata/${SAMPLE}_runs.txt"
    local OUT="sample_counts/${SAMPLE}.counts"
    local TMP="${OUT}.tmp"
    local RUN
    local -a FILES=()

    while IFS= read -r RUN; do
        [[ -n "$RUN" ]] || continue

        validate_count "counts/${RUN}.gene.counts" || {
            echo "ERROR: Invalid counts for $RUN"
            exit 1
        }

        FILES+=("counts/${RUN}.gene.counts")
    done < "$LIST"

    if (( ${#FILES[@]} != 4 )); then
        echo "ERROR: Expected four sequencing runs for $SAMPLE"
        exit 1
    fi

    paste "${FILES[@]}" | awk -F '\t' '
    $1 !~ /^__/ {
        if ($1 != $3 || $1 != $5 || $1 != $7) {
            print "ERROR: Gene ID mismatch" > "/dev/stderr"
            exit 1
        }
        print $1 "\t" ($2+$4+$6+$8)
    }' > "$TMP"

    [[ "$(wc -l < "$TMP")" -eq 36061 ]]

    diff -q \
        <(cut -f1 "$TMP") \
        <(cut -f1 "$REFERENCE_COUNTS") \
        >/dev/null

    mv "$TMP" "$OUT"
    echo "COMBINED: $SAMPLE -> $OUT"
}

# Main workflow: five biological samples, four SRR runs each.
for SAMPLE in \
    GSM5320610 \
    GSM5320611 \
    GSM5320612 \
    GSM5320613 \
    GSM5320614
do
    echo "######## SAMPLE: $SAMPLE ########"

    while IFS= read -r RUN; do
        [[ -n "$RUN" ]] || continue
        process_run "$RUN"
    done < "metadata/${SAMPLE}_runs.txt"

    combine_sample "$SAMPLE"

    echo "Finished biological sample $SAMPLE"
    df -h "$DIR"
done

echo "======================================"
echo "ALL 20 REMAINING RUNS COMPLETED"
echo "======================================"
