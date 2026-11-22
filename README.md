# Rice Root RNA-seq Analysis

## Research Question

Does inoculation with the endophytic bacterium
*Azoarcus olearius* BH72 alter gene expression in rice
(*Oryza sativa*) roots one day after inoculation?

## Dataset

- GEO accession: GSE174616
- BioProject: PRJNA730797
- Organism: Oryza sativa
- Biological replicates: 3 inoculated, 3 controls
- Sequencing runs: 24 paired-end SRR runs
- Four sequencing runs combined per biological sample

Sample-to-run assignments are documented in
`metadata/samples.tsv`.

## Reference Genome

- Assembly: IRGSP-1.0 (Nipponbare)
- Source: Rice Annotation Project Database (RAP-DB)
- Annotation: Representative transcript exon GTF,
  dated 2026-02-05

## Analysis Workflow

1. Download SRA sequencing data using NCBI SRA Toolkit.
2. Convert SRA archives to paired-end FASTQ using fasterq-dump.
3. Assess sequencing quality using FastQC.
4. Trim and filter reads using fastp.
5. Align reads against IRGSP-1.0 using STAR.
6. Count gene-level reads using HTSeq-count.
7. Sum four sequencing runs for each biological sample.
8. Perform differential expression using DESeq2.
9. Generate PCA, volcano, MA, and heatmap visualizations.

HTSeq-count was run with reverse-stranded counting
(-s reverse). This library-strandedness assumption
requires confirmation against the sequencing protocol.

## Differential Expression Results

Comparison: Inoculated versus Control.

- Genes in annotation: 36,061
- Genes retained after filtering: 26,846
- Significantly differentially expressed genes: 142
- Upregulated in inoculated samples: 53
- Downregulated in inoculated samples: 89

Significance threshold: Benjamini-Hochberg adjusted
p-value < 0.05.

Positive log2 fold changes indicate higher expression
in inoculated samples.

These findings are computational results and should
be interpreted in light of the experimental design,
sample quality, and annotation validation.

## Figures

- `figures/pca.png` — principal component analysis
- `figures/volcano.png` — differential expression
- `figures/ma_plot.png` — mean expression versus fold change
- `figures/heatmap.png` — top 20 most variable genes

## Repository Organization

- `metadata/` — sample assignments and accessions
- `scripts/` — preprocessing and statistical scripts
- `counts/` — gene counts for individual SRR runs
- `sample_counts/` — combined biological-sample counts
- `fastqc_results/` — sequencing quality-control reports
- `results/` — differential expression results
- `figures/` — scientific visualizations

## Progress

- [x] Identify experimental samples and sequencing runs
- [x] Prepare metadata
- [x] Download 24 sequencing runs
- [x] Complete sequencing quality control
- [x] Prepare reference genome and STAR index
- [x] Perform read trimming
- [x] Align sequencing reads
- [x] Generate HTSeq gene counts
- [x] Combine four runs per biological sample
- [x] Complete DESeq2 differential expression analysis
- [x] Generate PCA, volcano, MA, and heatmap figures
- [ ] Verify library strandedness and interpret gene functions
- [ ] Finalize biological interpretation and presentation

## Reproducibility

Scripts are included in `scripts/`. Raw sequencing data
can be obtained from NCBI SRA under PRJNA730797.

Large FASTQ, BAM, SRA, reference genome, Conda environment,
and STAR-index files are excluded from GitHub to avoid
unnecessary duplication and repository size.

Processing used STAR, FastQC, fastp, HTSeq-count,
and DESeq2 version 1.50.2.

This repository documents a student bioinformatics analysis
of an existing public RNA-seq dataset.
