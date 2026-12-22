#!/usr/bin/env Rscript
# 03_ecm_module_scores.R
# RNA-only ECM module scores

suppressPackageStartupMessages({
  library(tidyverse)
  library(limma)
})

dir.create("results/integration", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

gene_sets <- read.csv("metadata/ecm_gene_sets.csv", stringsAsFactors = FALSE)

calculate_module_scores <- function(expr, metadata, assay_name) {
  expr <- as.matrix(expr)
  storage.mode(expr) <- "numeric"
  z_expr <- t(scale(t(expr)))
  z_expr[!is.finite(z_expr)] <- NA
  
  score_list <- list()
  for (module_name in unique(gene_sets$module)) {
    genes <- gene_sets %>% filter(module == module_name) %>% pull(gene_symbol)
    present <- intersect(genes, rownames(z_expr))
    message(assay_name, " / ", module_name, ": ", length(present), " genes detected")
    if (length(present) < 2) {
      warning("Too few genes for module: ", module_name)
      next
    }
    score_list[[module_name]] <- colMeans(z_expr[present, , drop = FALSE], na.rm = TRUE)
  }
  
  score_df <- as.data.frame(score_list)
  score_df$sample_id <- colnames(expr)
  score_df <- score_df %>%
    mutate(
      ECM_index = synthesis + inhibition + crosslinking - degradation,
      assay = assay_name
    ) %>%
    left_join(metadata, by = "sample_id")
  score_df
}

## ---- RNA ----
rna <- read.csv("results/rna/vst_expression.csv", check.names = FALSE)
rownames(rna) <- rna$gene_id
rna$gene_id <- NULL
rna <- as.matrix(rna)

if (grepl("^ENSG", sub("\\..*$", "", rownames(rna)[1]))) {
  library(org.Hs.eg.db)
  ensembl <- sub("\\..*$", "", rownames(rna))
  annotation <- AnnotationDbi::select(
    org.Hs.eg.db, keys = unique(ensembl),
    keytype = "ENSEMBL", columns = "SYMBOL"
  ) %>%
    filter(!is.na(SYMBOL)) %>%
    distinct(ENSEMBL, .keep_all = TRUE)
  rna_df <- as.data.frame(rna) %>%
    mutate(ENSEMBL = ensembl) %>%
    inner_join(annotation, by = "ENSEMBL")
  rna <- rna_df %>%
    dplyr::select(-ENSEMBL) %>%
    group_by(SYMBOL) %>%
    summarise(across(where(is.numeric), mean), .groups = "drop") %>%
    column_to_rownames("SYMBOL") %>%
    as.matrix()
} else {
  rownames(rna) <- toupper(rownames(rna))
}

rna_metadata <- read.csv("metadata/rna_metadata.csv")
rna_scores <- calculate_module_scores(rna, rna_metadata, "RNA")
write.csv(rna_scores, "results/integration/RNA_ECM_scores.csv", row.names = FALSE)

## ---- Plot ----
long <- rna_scores %>%
  dplyr::select(sample_id, group, synthesis, degradation, inhibition, crosslinking, ECM_index) %>%
  pivot_longer(
    cols = c(synthesis, degradation, inhibition, crosslinking, ECM_index),
    names_to = "module", values_to = "score"
  )

p <- ggplot(long, aes(group, score, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.12, size = 2) +
  facet_wrap(~ module, scales = "free_y") +
  theme_classic() +
  labs(title = "RNA ECM module scores (protein scores not computable)",
       x = "Tissue group", y = "Mean gene z-score")

ggsave("results/figures/RNA_ECM_module_scores.pdf", p, width = 10, height = 7)

## ---- Trend test ----
modules <- c("synthesis", "degradation", "inhibition", "crosslinking", "ECM_index")
trend_results <- lapply(modules, function(m) {
  fit <- lm(rna_scores[[m]] ~ rna_scores$stage)
  coef_df <- summary(fit)$coefficients
  data.frame(
    assay = "RNA", module = m,
    estimate = coef_df[2, 1], pvalue = coef_df[2, 4]
  )
}) %>%
  bind_rows() %>%
  mutate(padj = p.adjust(pvalue, method = "BH"))

write.csv(trend_results, "results/integration/ECM_module_trends.csv", row.names = FALSE)

sink("results/integration/protein_module_score_limitation.txt")
cat("Protein-level ECM module scores were not computed because no per-sample\n")
cat("protein abundance matrix was available. Protein evidence is limited to\n")
cat("group-level log2FC and p-values from Tables S4 and S8.\n")
cat("ECM_index is therefore RNA-only.\n")
sink()

cat("\nDone. Outputs in results/integration/ and results/figures/\n")