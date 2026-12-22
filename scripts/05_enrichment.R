#!/usr/bin/env Rscript
# 05_enrichment.R
# GO BP enrichment for RNA DEGs, using tested genes as background

suppressPackageStartupMessages({
  library(tidyverse)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
})

dir.create("results/integration", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

contrast <- Sys.getenv("CONTRAST", "EC_vs_NC")
cat("Running enrichment for:", contrast, "\n")

rna <- read.csv(paste0("results/rna/", contrast, "_DEGs.csv"))
rna$gene_id_clean <- sub("\\..*$", "", rna$gene_id)

if (grepl("^ENSG", rna$gene_id_clean[1])) {
  annotation <- bitr(
    unique(rna$gene_id_clean),
    fromType = "ENSEMBL", toType = c("SYMBOL", "ENTREZID"),
    OrgDb = org.Hs.eg.db
  )
  rna <- rna %>% left_join(annotation, by = c("gene_id_clean" = "ENSEMBL"))
} else {
  annotation <- bitr(
    unique(rna$gene_id_clean),
    fromType = "SYMBOL", toType = c("SYMBOL", "ENTREZID"),
    OrgDb = org.Hs.eg.db
  )
  rna <- rna %>% left_join(annotation,
                           by = c("gene_id_clean" = "SYMBOL"),
                           suffix = c("", "_mapped"))
}

sig <- rna %>% filter(!is.na(padj), padj < 0.05)
up_ids <- unique(sig %>% filter(log2FoldChange > 0) %>% pull(ENTREZID) %>% na.omit())
down_ids <- unique(sig %>% filter(log2FoldChange < 0) %>% pull(ENTREZID) %>% na.omit())
background_ids <- unique(rna$ENTREZID %>% na.omit())

cat("Background:", length(background_ids), "| up:", length(up_ids),
    "| down:", length(down_ids), "\n")

run_go <- function(ids, direction) {
  if (length(ids) < 10) {
    cat("Too few genes for", direction, "enrichment (n=", length(ids), ")\n")
    out <- data.frame()
  } else {
    ego <- enrichGO(
      gene = ids, universe = background_ids,
      OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
      ont = "BP", pAdjustMethod = "BH",
      pvalueCutoff = 0.05, qvalueCutoff = 0.10,
      readable = TRUE
    )
    out <- as.data.frame(ego)
  }
  write.csv(out,
            paste0("results/integration/GO_", direction, "_", contrast, ".csv"),
            row.names = FALSE)
  if (nrow(out) > 0) {
    pdf(paste0("results/figures/GO_", direction, "_", contrast, ".pdf"),
        width = 10, height = 7)
    print(dotplot(ego, showCategory = 20))
    dev.off()
  }
  out
}

ego_up <- run_go(up_ids, "upregulated")
ego_down <- run_go(down_ids, "downregulated")

cat("Upregulated GO terms:", nrow(ego_up), "\n")
cat("Downregulated GO terms:", nrow(ego_down), "\n")
if (nrow(ego_up) > 0) {
  cat("\nTop upregulated terms:\n")
  print(head(ego_up$Description, 15))
}
