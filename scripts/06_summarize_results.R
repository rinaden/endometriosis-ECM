#!/usr/bin/env Rscript
# 06_summarize_results.R
# Consolidate key numbers from all result files into one summary.

suppressPackageStartupMessages({
  library(tidyverse)
})

dir.create("results/summary", recursive = TRUE, showWarnings = FALSE)

## ---- 1. RNA DEG counts ----
deg_summary <- lapply(c("EC_vs_NC", "EU_vs_NC", "EC_vs_EU"), function(f) {
  d <- read.csv(paste0("results/rna/", f, "_DEGs.csv"))
  data.frame(
    contrast = f,
    n_tested = nrow(d),
    n_sig = sum(d$padj < 0.05, na.rm = TRUE),
    n_up = sum(d$padj < 0.05 & d$log2FoldChange > 0, na.rm = TRUE),
    n_down = sum(d$padj < 0.05 & d$log2FoldChange < 0, na.rm = TRUE)
  )
}) %>% bind_rows()

write.csv(deg_summary, "results/summary/rna_deg_counts.csv", row.names = FALSE)
cat("\n=== RNA DEG counts ===\n")
print(deg_summary)

## ---- 2. Ordered trend ----
t <- read.csv("results/rna/ordered_group_trend.csv")
cat("\n=== Ordered trend (NC=0, EU=1, EC=2) ===\n")
cat("Genes padj<0.05:", sum(t$padj < 0.05, na.rm = TRUE), "\n")
cat("  increasing:", sum(t$padj < 0.05 & t$log2FoldChange > 0, na.rm = TRUE), "\n")
cat("  decreasing:", sum(t$padj < 0.05 & t$log2FoldChange < 0, na.rm = TRUE), "\n")

## ---- 3. ECM module trends ----
cat("\n=== ECM module trends (RNA) ===\n")
mt <- read.csv("results/integration/ECM_module_trends.csv")
print(mt)

## ---- 4. RNA-protein correlation ----
cat("\n=== RNA-protein correlation ===\n")
for (f in c("EC_vs_NC", "EC_vs_EU")) {
  cf <- paste0("results/integration/", f, "_RNA_protein_correlation.txt")
  if (file.exists(cf)) {
    cat("\n--- ", f, " ---\n", sep = "")
    cat(readLines(cf), sep = "\n")
  }
}

## ---- 5. Integration pattern counts ----
cat("\n=== Integration pattern counts ===\n")
pat <- lapply(c("EC_vs_NC", "EC_vs_EU", "EC_vs_NC_fibrosis"), function(f) {
  ff <- paste0("results/integration/", f, "_RNA_protein.csv")
  if (!file.exists(ff)) return(NULL)
  d <- read.csv(ff)
  data.frame(
    contrast = f,
    n_overlap = nrow(d),
    concordant_up = sum(d$pattern == "Concordant_up"),
    concordant_down = sum(d$pattern == "Concordant_down"),
    RNA_up_protein_down = sum(d$pattern == "RNA_up_protein_down"),
    RNA_down_protein_up = sum(d$pattern == "RNA_down_protein_up"),
    RNA_only = sum(d$pattern == "RNA_only"),
    Protein_only = sum(d$pattern == "Protein_only")
  )
}) %>% bind_rows()
print(pat)
write.csv(pat, "results/summary/integration_pattern_counts.csv", row.names = FALSE)

## ---- 6. ECM gene integration snapshot ----
cat("\n=== ECM genes in EC_vs_NC integration ===\n")
ecm_int <- read.csv("results/integration/EC_vs_NC_ECM_RNA_protein_candidates.csv")
ecm_int <- ecm_int %>% filter(!is.na(module))
cat("ECM module genes detected in both assays:", nrow(ecm_int), "\n")
print(ecm_int %>%
        select(gene_symbol, module, rna_log2FC, protein_log2FC,
               rna_padj, protein_padj, pattern) %>%
        arrange(module, gene_symbol))

## ---- 7. Top GO terms (EC vs NC upregulated) ----
cat("\n=== Top GO BP terms: EC vs NC upregulated ===\n")
go_up <- read.csv("results/integration/GO_upregulated_EC_vs_NC.csv")
if (nrow(go_up) > 0) {
  print(go_up %>%
          arrange(p.adjust) %>%
          select(Description, GeneRatio, p.adjust) %>%
          head(20))
} else {
  cat("No significant GO terms.\n")
}

## ---- 8. ECM-related GO terms check ----
cat("\n=== ECM-related GO terms present in EC vs NC upregulated ===\n")
ecm_keywords <- c("extracellular matrix", "collagen", "cell-substrate",
                  "wound healing", "proteolysis", "TGF")
if (nrow(go_up) > 0) {
  hits <- go_up %>%
    filter(grepl(paste(ecm_keywords, collapse = "|"),
                 Description, ignore.case = TRUE))
  if (nrow(hits) > 0) {
    print(hits %>% select(Description, GeneRatio, p.adjust))
  } else {
    cat("None of the target ECM keywords found.\n")
  }
}

cat("\nDone. Summary files in results/summary/\n")
