#!/usr/bin/env Rscript
# 01_rna_analysis.R
# RNA-seq QC and differential expression for endometriosis ECM project
# Inputs:  data/rna/rna_counts.csv, metadata/rna_metadata.csv
# Outputs: results/rna/*, results/figures/RNA_*

suppressPackageStartupMessages({
  library(DESeq2)
  library(tidyverse)
  library(pheatmap)
})

dir.create("results/rna", recursive = TRUE, showWarnings = FALSE)
dir.create("results/qc", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

## ---------------------------------------------------------------------------
## 1. Load inputs
## ---------------------------------------------------------------------------
counts_df <- read.csv("data/rna/rna_counts.csv", check.names = FALSE)
metadata  <- read.csv("metadata/rna_metadata.csv", stringsAsFactors = FALSE)

# Sanity: gene_id column present
stopifnot("gene_id" %in% names(counts_df))

rownames(counts_df) <- counts_df$gene_id
counts_df$gene_id <- NULL

counts <- as.matrix(counts_df)
storage.mode(counts) <- "numeric"

# Match metadata order to count matrix columns
metadata <- metadata[match(colnames(counts), metadata$sample_id), ]

stopifnot(!any(is.na(metadata$sample_id)))
stopifnot(all(metadata$sample_id == colnames(counts)))
stopifnot(all(counts >= 0, na.rm = TRUE))
stopifnot(all(counts == round(counts), na.rm = TRUE))

metadata$group <- factor(metadata$group, levels = c("NC", "EU", "EC"))
metadata$stage <- as.numeric(metadata$stage)

cat("Samples:", ncol(counts), "\n")
cat("Genes (raw):", nrow(counts), "\n")
cat("Group table:\n")
print(table(metadata$group))

## ---------------------------------------------------------------------------
## 2. Build DESeq2 object and filter low-count genes
## ---------------------------------------------------------------------------
dds <- DESeqDataSetFromMatrix(
  countData = round(counts),
  colData   = metadata %>% column_to_rownames("sample_id"),
  design    = ~ group
)

# Keep genes with >= 10 counts in >= 3 samples
keep <- rowSums(counts(dds) >= 10) >= 3
cat("Genes after filter:", sum(keep), "\n")
dds <- dds[keep, ]

## ---------------------------------------------------------------------------
## 3. Run DESeq2
## ---------------------------------------------------------------------------
dds <- DESeq(dds)

# Normalized counts
norm_counts <- counts(dds, normalized = TRUE)
write.csv(
  as.data.frame(norm_counts) %>% rownames_to_column("gene_id"),
  "results/rna/normalized_counts.csv",
  row.names = FALSE
)

# Variance-stabilized expression
vsd <- vst(dds, blind = FALSE)
vst_mat <- assay(vsd)
write.csv(
  as.data.frame(vst_mat) %>% rownames_to_column("gene_id"),
  "results/rna/vst_expression.csv",
  row.names = FALSE
)

## ---------------------------------------------------------------------------
## 4. QC: PCA and sample correlation
## ---------------------------------------------------------------------------
pca_data <- plotPCA(vsd, intgroup = "group", returnData = TRUE)
percentVar <- round(100 * attr(pca_data, "percentVar"))

p_pca <- ggplot(pca_data, aes(PC1, PC2, color = group, label = name)) +
  geom_point(size = 3) +
  geom_text(vjust = -0.8, size = 2.5, check_overlap = TRUE) +
  theme_classic() +
  labs(
    title = "RNA-seq PCA (VST expression)",
    x = paste0("PC1: ", percentVar[1], "%"),
    y = paste0("PC2: ", percentVar[2], "%")
  )

ggsave("results/figures/RNA_PCA.pdf", p_pca, width = 7, height = 6)

sample_cor <- cor(vst_mat, method = "spearman")
pdf("results/figures/RNA_sample_correlation.pdf", width = 8, height = 7)
pheatmap(
  sample_cor,
  annotation_col = data.frame(
    group = metadata$group,
    row.names = metadata$sample_id
  ),
  main = "RNA sample correlation (Spearman, VST)"
)
dev.off()

## ---------------------------------------------------------------------------
## 5. Differential expression: three pairwise contrasts
## ---------------------------------------------------------------------------
contrast_list <- list(
  EC_vs_NC = c("group", "EC", "NC"),
  EU_vs_NC = c("group", "EU", "NC"),
  EC_vs_EU = c("group", "EC", "EU")
)

for (nm in names(contrast_list)) {
  res <- results(dds, contrast = contrast_list[[nm]], alpha = 0.05)

  res_df <- as.data.frame(res) %>%
    rownames_to_column("gene_id") %>%
    arrange(padj)

  write.csv(
    res_df,
    paste0("results/rna/", nm, "_DEGs.csv"),
    row.names = FALSE
  )

  # Volcano plot
  plot_df <- res_df %>%
    mutate(
      status = case_when(
        !is.na(padj) & padj < 0.05 & log2FoldChange > 0 ~ "Up",
        !is.na(padj) & padj < 0.05 & log2FoldChange < 0 ~ "Down",
        TRUE ~ "Not significant"
      ),
      neglog10padj = -log10(pmax(padj, 1e-300))
    )

  p <- ggplot(plot_df, aes(log2FoldChange, neglog10padj, color = status)) +
    geom_point(alpha = 0.6, size = 1.2) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    scale_color_manual(values = c(Up = "firebrick", Down = "steelblue",
                                  `Not significant` = "grey70")) +
    theme_classic() +
    labs(
      title = nm,
      x = "log2 fold change",
      y = "-log10 adjusted p-value"
    )

  ggsave(
    paste0("results/figures/RNA_", nm, "_volcano.pdf"),
    p, width = 7, height = 6
  )

  cat(nm, ": ",
      sum(res_df$padj < 0.05, na.rm = TRUE), " DEGs (",
      sum(res_df$padj < 0.05 & res_df$log2FoldChange > 0, na.rm = TRUE), " up, ",
      sum(res_df$padj < 0.05 & res_df$log2FoldChange < 0, na.rm = TRUE), " down)\n",
      sep = "")
}

## ---------------------------------------------------------------------------
## 6. Exploratory ordered trend: NC=0 -> EU=1 -> EC=2
##    NOT a longitudinal progression model; group ordering only.
## ---------------------------------------------------------------------------
dds_trend <- dds
design(dds_trend) <- ~ stage
dds_trend <- DESeq(dds_trend)

trend_res <- results(dds_trend, name = "stage")

trend_df <- as.data.frame(trend_res) %>%
  rownames_to_column("gene_id") %>%
  arrange(padj)

write.csv(
  trend_df,
  "results/rna/ordered_group_trend.csv",
  row.names = FALSE
)

cat("Ordered trend: ",
    sum(trend_df$padj < 0.05, na.rm = TRUE), " genes padj<0.05 (",
    sum(trend_df$padj < 0.05 & trend_df$log2FoldChange > 0, na.rm = TRUE), " increasing, ",
    sum(trend_df$padj < 0.05 & trend_df$log2FoldChange < 0, na.rm = TRUE), " decreasing)\n",
    sep = "")

## ---------------------------------------------------------------------------
## 7. Session info
## ---------------------------------------------------------------------------
sink("results/qc/rna_session_info.txt")
cat("RNA analysis session info\n")
cat("Date:", as.character(Sys.time()), "\n\n")
print(sessionInfo())
sink()

cat("\nDone. Outputs in results/rna/ and results/figures/RNA_*\n")
