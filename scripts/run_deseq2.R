suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(pheatmap)
})

dir.create("results", showWarnings=FALSE)
dir.create("figures", showWarnings=FALSE)

samples <- c(
  "GSM5320609", "GSM5320610", "GSM5320611",
  "GSM5320612", "GSM5320613", "GSM5320614"
)

condition <- factor(
  c("Inoculated", "Inoculated", "Inoculated",
    "Control", "Control", "Control"),
  levels=c("Control", "Inoculated")
)

metadata <- data.frame(
  sample=samples,
  condition=condition,
  row.names=samples
)

write.csv(metadata, "results/sample_metadata.csv",
          row.names=FALSE)

# Read one gene-count file per biological sample.
tables <- lapply(samples, function(sample) {
  path <- file.path("sample_counts", paste0(sample, ".counts"))
  if (!file.exists(path)) stop("Missing: ", path)

  x <- read.delim(path, header=FALSE,
                  col.names=c("gene", "count"),
                  stringsAsFactors=FALSE)

  if (nrow(x) != 36061 ||
      anyDuplicated(x$gene) ||
      anyNA(x$count) ||
      any(x$count < 0) ||
      any(x$count != floor(x$count))) {
    stop("Invalid counts: ", path)
  }
  x
})

# All samples must have identical gene IDs in identical order.
reference_genes <- tables[[1]]$gene
for (i in seq_along(tables)) {
  if (!identical(reference_genes, tables[[i]]$gene))
    stop("Gene identifiers differ in sample: ", samples[i])
}

count_matrix <- do.call(
  cbind, lapply(tables, function(x) x$count)
)

rownames(count_matrix) <- reference_genes
colnames(count_matrix) <- samples
storage.mode(count_matrix) <- "integer"

write.csv(count_matrix, "results/raw_count_matrix.csv")

cat("Samples:", ncol(count_matrix), "\n")
cat("Genes:", nrow(count_matrix), "\n")
cat("Total counts per sample:\n")
print(colSums(count_matrix))

# Use controls as the reference group.
dds <- DESeqDataSetFromMatrix(
  countData=count_matrix,
  colData=metadata,
  design=~condition
)

# Remove genes with very low counts across all samples.
dds <- dds[rowSums(counts(dds)) >= 10, ]

cat("Genes after low-count filtering:", nrow(dds), "\n")

set.seed(4324)
dds <- DESeq(dds)

res <- results(
  dds,
  contrast=c("condition", "Inoculated", "Control"),
  alpha=0.05
)

res <- res[order(res$padj, na.last=TRUE), ]

result_table <- data.frame(
  gene=rownames(res),
  as.data.frame(res),
  row.names=NULL
)

write.csv(result_table,
          "results/deseq2_all_genes.csv",
          row.names=FALSE)

significant <- subset(
  result_table,
  !is.na(padj) & padj < 0.05
)

write.csv(significant,
          "results/deseq2_significant_genes.csv",
          row.names=FALSE)

normalized <- counts(dds, normalized=TRUE)
write.csv(normalized, "results/normalized_counts.csv")

# Save a plain-text summary for the presentation.
n_sig <- nrow(significant)
n_up <- sum(significant$log2FoldChange > 0)
n_down <- sum(significant$log2FoldChange < 0)

summary_lines <- c(
  "Rice root RNA-seq: Azoarcus inoculation",
  "Comparison: Inoculated vs Control",
  "Biological replicates: 3 vs 3",
  paste("Genes in annotation:", nrow(count_matrix)),
  paste("Genes after filtering:", nrow(dds)),
  paste("Significant genes (adjusted p < 0.05):", n_sig),
  paste("Upregulated in inoculated:", n_up),
  paste("Downregulated in inoculated:", n_down),
  "",
  "Positive log2FoldChange = higher expression in inoculated",
  "Negative log2FoldChange = higher expression in control",
  "",
  "DESeq2 results:",
  capture.output(summary(res))
)

writeLines(summary_lines, "results/analysis_summary.txt")
cat(paste(summary_lines, collapse="\n"), "\n")

# Variance-stabilized counts for exploratory visualization.
vsd <- varianceStabilizingTransformation(dds, blind=FALSE)

# PCA plot.
pca_data <- plotPCA(vsd, intgroup="condition",
                    returnData=TRUE)
variance <- round(100 * attr(pca_data, "percentVar"))

pca_data$sample <- rownames(pca_data)

pca <- ggplot(
  pca_data,
  aes(x=PC1, y=PC2, color=condition, label=sample)
) +
  geom_point(size=4) +
  geom_text(vjust=-0.9, size=3.3, show.legend=FALSE) +
  labs(
    title="PCA of rice root RNA-seq samples",
    x=paste0("PC1: ", variance[1], "% variance"),
    y=paste0("PC2: ", variance[2], "% variance")
  ) +
  theme_bw(base_size=12)

ggsave("figures/pca.png", pca, width=8, height=6,
       dpi=180)

# Volcano plot.
volcano_data <- result_table[
  !is.na(result_table$padj) &
  !is.na(result_table$log2FoldChange), ]

volcano_data$minus_log10_padj <-
  -log10(pmax(volcano_data$padj, .Machine$double.xmin))

volcano_data$status <- ifelse(
  volcano_data$padj < 0.05 &
    volcano_data$log2FoldChange > 0,
  "Upregulated",
  ifelse(
    volcano_data$padj < 0.05 &
      volcano_data$log2FoldChange < 0,
    "Downregulated",
    "Not significant"
  )
)

volcano <- ggplot(
  volcano_data,
  aes(x=log2FoldChange,
      y=minus_log10_padj,
      color=status)
) +
  geom_point(alpha=0.6, size=1.1) +
  geom_hline(yintercept=-log10(0.05),
             linetype="dashed") +
  scale_color_manual(values=c(
    "Downregulated"="#3274A1",
    "Not significant"="grey65",
    "Upregulated"="#D44A4A"
  )) +
  labs(
    title="Differential expression after Azoarcus inoculation",
    x="Log2 fold change (Inoculated / Control)",
    y="-log10 adjusted p-value",
    color="Gene status"
  ) +
  theme_bw(base_size=12)

ggsave("figures/volcano.png", volcano,
       width=9, height=6, dpi=180)

# MA plot.
png("figures/ma_plot.png", width=1400, height=1000,
    res=160)
plotMA(res, ylim=c(-6, 6),
       main="Inoculated vs Control")
dev.off()

# Heatmap of the 20 most variable genes.
variances <- apply(assay(vsd), 1, var)
top_genes <- names(sort(variances, decreasing=TRUE))[
  seq_len(min(20, length(variances)))
]

annotation <- data.frame(
  Condition=metadata$condition,
  row.names=samples
)

png("figures/heatmap.png", width=1400,
    height=1100, res=160)

pheatmap(
  assay(vsd)[top_genes, , drop=FALSE],
  scale="row",
  annotation_col=annotation,
  main="Top 20 most variable rice genes"
)
dev.off()

saveRDS(dds, "results/deseq2_dataset.rds")

cat("\nANALYSIS COMPLETED SUCCESSFULLY\n")
