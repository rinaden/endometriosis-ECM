#!/usr/bin/env Rscript
# 02_protein_analysis_from_tables.R
# Build protein differential tables from Tables S4 and S8.
# Strips \r\n characters from Excel column names.

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
})

dir.create("results/protein", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

s4_path <- "data/reference/12967_2024_5245_MOESM5_ESM.xlsx"
s8_path <- "data/reference/12967_2024_5245_MOESM9_ESM.xlsx"
stopifnot(file.exists(s4_path), file.exists(s8_path))

## ---- Read and clean column names ----
s4 <- read_excel(s4_path, sheet = "EC_vs_NC")
names(s4) <- gsub("[\r\n]", "", names(s4))

s8 <- read_excel(s8_path, sheet = "Fibrosis-related regulators")
names(s8) <- gsub("[\r\n]", "", names(s8))

cat("S4 columns:\n"); print(names(s4))
cat("S8 columns:\n"); print(names(s8))

## ---- EC vs NC from Table S4 (full protein set) ----
s4_clean <- s4 %>%
  transmute(
    gene_symbol = toupper(symbol),
    protein_id  = Protein,
    gene_id     = Gene,
    log2FC      = log2FC_Protein,
    pvalue      = Pvalue_Protein,
    rna_log2FC  = log2FC_RNA,
    rna_pvalue  = Pvalue_RNA,
    type        = Type,
    sig_flag    = sig
  ) %>%
  filter(!is.na(log2FC), !is.na(pvalue)) %>%
  mutate(padj = p.adjust(pvalue, method = "BH")) %>%
  arrange(padj)

write.csv(s4_clean, "results/protein/EC_vs_NC_DEPs.csv", row.names = FALSE)
cat("EC_vs_NC (Table S4, full):", nrow(s4_clean), "proteins\n")

## ---- EC vs EU from Table S8 ----
s8_ec_eu <- s8 %>%
  transmute(
    gene_symbol = toupper(Symbol),
    protein_id  = `Protein ID`,
    gene_id     = `Gene ID`,
    log2FC      = log2FC_Protein_ECEU,
    pvalue      = Pvalue_Protein_ECEU,
    rna_log2FC  = log2FC_RNA_ECEU,
    rna_pvalue  = Pvalue_RNA_ECEU,
    type        = Type_ECEU,
    ubi         = Ubi_ECEU,
    ubi_sig     = Ubi_sig_ECEU
  ) %>%
  filter(!is.na(log2FC), !is.na(pvalue)) %>%
  mutate(padj = p.adjust(pvalue, method = "BH")) %>%
  arrange(padj)

write.csv(s8_ec_eu, "results/protein/EC_vs_EU_DEPs.csv", row.names = FALSE)
cat("EC_vs_EU (Table S8, fibrosis):", nrow(s8_ec_eu), "proteins\n")

## ---- EC vs NC from Table S8 ----
s8_ec_nc <- s8 %>%
  transmute(
    gene_symbol = toupper(Symbol),
    protein_id  = `Protein ID`,
    gene_id     = `Gene ID`,
    log2FC      = log2FC_Protein_ECNC,
    pvalue      = Pvalue_Protein_ECNC,
    rna_log2FC  = log2FC_RNA_ECNC,
    rna_pvalue  = Pvalue_RNA_ECNC,
    type        = Type_ECNC,
    ubi         = Ubi_ECNC,
    ubi_sig     = Ubi_sig_ECNC
  ) %>%
  filter(!is.na(log2FC), !is.na(pvalue)) %>%
  mutate(padj = p.adjust(pvalue, method = "BH")) %>%
  arrange(padj)

write.csv(s8_ec_nc, "results/protein/EC_vs_NC_fibrosis_subset_DEPs.csv", row.names = FALSE)
cat("EC_vs_NC (Table S8, fibrosis):", nrow(s8_ec_nc), "proteins\n")

## ---- Source note ----
sink("results/protein/protein_source_note.txt")
cat("Protein differential abundance source:\n")
cat("- EC_vs_NC (full): Table S4 (MOESM5), sheet EC_vs_NC\n")
cat("- EC_vs_EU (fibrosis-related only): Table S8 (MOESM9)\n")
cat("- EC_vs_NC (fibrosis subset): Table S8 (MOESM9)\n")
cat("- EU_vs_NC: NOT AVAILABLE in either table\n")
cat("- Per-sample protein abundance matrix: NOT AVAILABLE\n")
cat("- Protein-level module scores: NOT COMPUTABLE\n")
cat("- padj computed by BH correction on reported p-values within each table\n")
cat("- \\r\\n characters stripped from column names after read_excel\n")
cat("\nCounts:\n")
cat("EC_vs_NC full:", nrow(s4_clean), "\n")
cat("EC_vs_EU fibrosis:", nrow(s8_ec_eu), "\n")
cat("EC_vs_NC fibrosis subset:", nrow(s8_ec_nc), "\n")
sink()

cat("\nDone. Outputs in results/protein/\n")