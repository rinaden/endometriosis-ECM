#!/usr/bin/env Rscript
# 04_ecm_gene_integration.R
# RNA-protein integration using RNA DEGs + Table S4/S8 protein DEPs.
# All dplyr verbs qualified with dplyr:: to avoid masking by AnnotationDbi.

suppressPackageStartupMessages({
  library(tidyverse)
  library(org.Hs.eg.db)
})

dir.create("results/integration", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

run_integration <- function(rna_file, prot_file, contrast_label, out_prefix) {
  
  rna <- read.csv(rna_file)
  protein <- read.csv(prot_file)
  
  ## Map RNA Ensembl -> symbol
  rna$gene_id_clean <- sub("\\..*$", "", rna$gene_id)
  if (grepl("^ENSG", rna$gene_id_clean[1])) {
    annotation <- AnnotationDbi::select(
      org.Hs.eg.db, keys = unique(rna$gene_id_clean),
      keytype = "ENSEMBL", columns = "SYMBOL"
    ) %>%
      dplyr::filter(!is.na(SYMBOL)) %>%
      dplyr::distinct(ENSEMBL, .keep_all = TRUE)
    rna <- rna %>%
      dplyr::left_join(annotation, by = c("gene_id_clean" = "ENSEMBL")) %>%
      dplyr::filter(!is.na(SYMBOL)) %>%
      dplyr::rename(gene_symbol = SYMBOL)
  } else {
    rna <- rna %>% dplyr::mutate(gene_symbol = toupper(gene_id_clean))
  }
  
  protein <- protein %>% dplyr::mutate(gene_symbol = toupper(gene_symbol))
  
  rna_small <- rna %>%
    dplyr::filter(!is.na(log2FoldChange)) %>%
    dplyr::group_by(gene_symbol) %>%
    dplyr::slice_min(order_by = padj, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::select(gene_symbol, rna_log2FC = log2FoldChange, rna_padj = padj)
  
  protein_small <- protein %>%
    dplyr::filter(!is.na(log2FC)) %>%
    dplyr::group_by(gene_symbol) %>%
    dplyr::slice_min(order_by = padj, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::select(gene_symbol, protein_log2FC = log2FC, protein_padj = padj)
  
  integrated <- dplyr::inner_join(rna_small, protein_small, by = "gene_symbol") %>%
    dplyr::mutate(
      RNA_sig = !is.na(rna_padj) & rna_padj < 0.05,
      Protein_sig = !is.na(protein_padj) & protein_padj < 0.05,
      pattern = case_when(
        RNA_sig & Protein_sig & rna_log2FC > 0 & protein_log2FC > 0 ~ "Concordant_up",
        RNA_sig & Protein_sig & rna_log2FC < 0 & protein_log2FC < 0 ~ "Concordant_down",
        RNA_sig & Protein_sig & rna_log2FC > 0 & protein_log2FC < 0 ~ "RNA_up_protein_down",
        RNA_sig & Protein_sig & rna_log2FC < 0 & protein_log2FC > 0 ~ "RNA_down_protein_up",
        RNA_sig & !Protein_sig ~ "RNA_only",
        !RNA_sig & Protein_sig ~ "Protein_only",
        TRUE ~ "Not_significant"
      )
    )
  
  write.csv(integrated,
            paste0("results/integration/", out_prefix, "_RNA_protein.csv"),
            row.names = FALSE)
  
  if (nrow(integrated) > 2) {
    cor_result <- cor.test(integrated$rna_log2FC, integrated$protein_log2FC,
                           method = "spearman", exact = FALSE)
    writeLines(capture.output(cor_result),
               paste0("results/integration/", out_prefix, "_RNA_protein_correlation.txt"))
    print(cor_result)
  } else {
    writeLines("Too few overlapping genes for correlation",
               paste0("results/integration/", out_prefix, "_RNA_protein_correlation.txt"))
  }
  
  gene_sets <- read.csv("metadata/ecm_gene_sets.csv", stringsAsFactors = FALSE)
  integrated_ecm <- integrated %>% dplyr::left_join(gene_sets, by = "gene_symbol")
  write.csv(integrated_ecm,
            paste0("results/integration/", out_prefix, "_ECM_RNA_protein_candidates.csv"),
            row.names = FALSE)
  
  discordant <- integrated_ecm %>%
    dplyr::filter(pattern %in% c("RNA_up_protein_down", "RNA_down_protein_up")) %>%
    dplyr::arrange(rna_padj, protein_padj)
  write.csv(discordant,
            paste0("results/integration/", out_prefix, "_discordant_candidates.csv"),
            row.names = FALSE)
  
  p <- ggplot(integrated, aes(rna_log2FC, protein_log2FC, color = pattern)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_point(alpha = 0.7, size = 1.5) +
    theme_classic() +
    labs(title = paste("RNA-protein fold-change:", contrast_label),
         x = "RNA log2 fold change", y = "Protein log2 fold change")
  ggsave(paste0("results/figures/RNA_protein_", out_prefix, ".pdf"),
         p, width = 8, height = 6)
  
  cat(out_prefix, ": ", nrow(integrated), " overlapping genes, ",
      sum(integrated$pattern == "Concordant_up"), " concordant up, ",
      sum(integrated$pattern == "Concordant_down"), " concordant down, ",
      nrow(discordant), " discordant\n", sep = "")
}

## EC vs NC - full protein set (Table S4)
run_integration(
  "results/rna/EC_vs_NC_DEGs.csv",
  "results/protein/EC_vs_NC_DEPs.csv",
  "EC vs NC (Table S4, full)",
  "EC_vs_NC"
)

## EC vs EU - fibrosis-related subset (Table S8)
run_integration(
  "results/rna/EC_vs_EU_DEGs.csv",
  "results/protein/EC_vs_EU_DEPs.csv",
  "EC vs EU (Table S8, fibrosis-related)",
  "EC_vs_EU"
)

## EC vs NC - fibrosis subset (Table S8)
run_integration(
  "results/rna/EC_vs_NC_DEGs.csv",
  "results/protein/EC_vs_NC_fibrosis_subset_DEPs.csv",
  "EC vs NC (Table S8, fibrosis-related)",
  "EC_vs_NC_fibrosis"
)

cat("\nDone. Outputs in results/integration/ and results/figures/\n")