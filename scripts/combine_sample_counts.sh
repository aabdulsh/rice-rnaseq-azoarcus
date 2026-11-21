#!/bin/bash

set -euo pipefail

DIR="/project/stuckert/aabdulsh/rice_rnaseq"
cd "$DIR"

SAMPLE="GSM5320609"

RUNS=(
    SRR14575440
    SRR14575441
    SRR14575442
    SRR14575443
)

# Verify that all four count files exist
for RUN in "${RUNS[@]}"; do
    FILE="counts/${RUN}.gene.counts"

    if [ ! -s "$FILE" ]; then
        echo "ERROR: Missing or empty count file: $FILE"
        exit 1
    fi
done

# Verify matching gene identifiers and their order
for RUN in "${RUNS[@]:1}"; do
    if ! diff -q \
        <(cut -f1 "counts/${RUNS[0]}.gene.counts") \
        <(cut -f1 "counts/${RUN}.gene.counts") >/dev/null; then
        echo "ERROR: Gene IDs differ for $RUN"
        exit 1
    fi
done

mkdir -p sample_counts

# Combine gene counts across sequencing runs
paste \
    "counts/${RUNS[0]}.gene.counts" \
    "counts/${RUNS[1]}.gene.counts" \
    "counts/${RUNS[2]}.gene.counts" \
    "counts/${RUNS[3]}.gene.counts" |
awk -F '\t' '
    $1 !~ /^__/ {
        print $1 "\t" ($2 + $4 + $6 + $8)
    }
' > "sample_counts/${SAMPLE}.counts.tmp"

mv "sample_counts/${SAMPLE}.counts.tmp" \
   "sample_counts/${SAMPLE}.counts"

echo "Combined counts for $SAMPLE"
