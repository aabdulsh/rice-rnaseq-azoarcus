# Rice Root RNA-seq Analysis

## Research Question
Does inoculation with the beneficial endophytic bacterium
*Azoarcus olearius* BH72 alter gene expression in rice
(*Oryza sativa*) roots one day after inoculation?

## Dataset
- GEO accession: GSE174616
- BioProject: PRJNA730797
- Organism: Oryza sativa
- Experimental design: 3 inoculated and 3 uninoculated biological replicates
- Sequencing runs: 24 SRR accessions (4 runs per biological sample)

Sample metadata is available in `metadata/samples.tsv`.

## Analysis Workflow
1. Download raw sequencing data using NCBI SRA Toolkit.
2. Convert SRA files to paired-end FASTQ.
3. Evaluate read quality using FastQC.
4. Trim and filter reads using fastp.
5. Align reads to the rice reference genome using STAR.
6. Generate gene-level read counts using HTSeq.
7. Compare inoculated and control samples using DESeq2.
8. Visualize and interpret differential gene expression.

## Reference Genome
- Assembly: IRGSP-1.0 (Nipponbare)
- Source: Rice Annotation Project Database (RAP-DB)
- Annotation: IRGSP-1.0 representative transcript exon GTF (2026-02-05)

## Progress
- [x] Identified experimental samples and sequencing runs
- [x] Created sample metadata
- [x] Downloaded and converted first sequencing run
- [x] Completed FastQC for first sequencing run
- [x] Downloaded reference genome and annotation
- [x] Generated STAR genome index
- [ ] Complete fastp trimming
- [ ] Process remaining sequencing runs
- [ ] Complete STAR alignment
- [ ] Generate HTSeq gene counts
- [ ] Perform DESeq2 analysis
- [ ] Interpret biological results

## Reproducibility
Analysis scripts are maintained in the `scripts/` directory.
Large sequencing files and genome indices are excluded from GitHub.
