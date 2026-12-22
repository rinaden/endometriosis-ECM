# Multi-Omics Analysis of Extracellular Matrix Remodelling in Endometriosis

**Identifying disease-associated and lesion-specific fibrotic signatures**

---

## Overview

Endometriosis is a chronic inflammatory disease characterised by endometrial-like tissue outside the uterus. Ectopic lesions undergo tissue remodelling and fibrosis, contributing to lesion persistence, altered tissue architecture, and pain.

Fibrosis is not simply an increase in collagen production — it is an imbalance between four processes:

- **ECM synthesis** — production of collagen, fibronectin, and other matrix components
- **ECM degradation** — breakdown of matrix proteins by MMPs and ADAMTS proteases
- **Inhibition of degradation** — restraint of MMP activity by TIMPs, SERPINE1, RECK
- **ECM maturation/crosslinking** — collagen cross-linking and matrix stabilisation (LOX, PLOD, P4HA)

This project dissects fibrosis into these four components and tests which one drives the ECM-accumulation signal across the **normal (NC) → eutopic (EU) → ectopic (EC)** tissue gradient, at both RNA and protein levels.

---

## Main Goal

To determine whether endometriosis involves a progressive shift toward extracellular matrix accumulation, and whether the molecular signatures of this shift differ between eutopic endometrium and ectopic lesions at the RNA and protein levels.

---

## Data Sources

| Assay | Source | Samples | Notes |
|---|---|---|---|
| RNA-seq | GEO **GSE212787** processed count matrix | 20 (6 NC, 7 EU, 7 EC)
| Proteomics | Article Supplementary **Table S4** (EC vs NC, full proteome) and **Table S8** (EC vs EU and EC vs NC, fibrosis-related regulators) | Group-level differential results | No per-sample protein abundance matrix was publicly available

**Key limitation:** no per-sample protein abundance matrix → protein-level module scores not computable; the ECM accumulation index is **RNA-only**. EU_vs_NC protein data not available in either table. EC_vs_EU protein data restricted to fibrosis-related regulators by construction.


### Scripts

| Script | Purpose |
|---|---|
| `scripts/00_install_packages.R` | Install required R/Bioconductor packages |
| `scripts/00a_prepare_rna_matrix.R` | Clean RNA count matrix column names |
| `scripts/00b_make_rna_metadata.R` | Build `metadata/rna_metadata.csv` |
| `scripts/00c_clean_gene_ids.R` | Drop empty gene_id rows; handle partial NAs |
| `scripts/01_rna_analysis.R` | DESeq2: three pairwise contrasts + ordered trend; PCA, correlation, volcano |
| `scripts/02_protein_analysis_from_tables.R` | Convert Tables S4/S8 to protein DEP tables with BH-corrected padj |
| `scripts/03_ecm_module_scores.R` | RNA-only ECM module z-scores; ECM_index; ordered trend test |
| `scripts/04_ecm_gene_integration.R` | RNA–protein integration; concordance classification; discordant candidates |
| `scripts/05_enrichment.R` | GO BP enrichment on RNA DEGs (tested genes as background) |
| `scripts/06_summarize_results.R` | Summary tables |

---

## Tools

| Tool | Version | Use |
|---|---|---|
| R | ≥ 4.2 | All analysis |
| DESeq2 | Bioconductor | RNA differential expression |
| limma | Bioconductor | RNA module z-scores; trend tests |
| clusterProfiler + enrichplot | Bioconductor | GO enrichment |
| org.Hs.eg.db + AnnotationDbi | Bioconductor | Ensembl → symbol/Entrez mapping |
| tidyverse | CRAN | Data wrangling |
| readxl | CRAN | Read supplementary `.xlsx` files |
| pheatmap | CRAN | Sample correlation heatmap |
| ggplot2 | CRAN | Figures |

---

## ECM Module Definition

26 curated genes across four modules (`metadata/ecm_gene_sets.csv`):

| Module | Genes |
|---|---|
| Synthesis | COL1A1, COL1A2, COL3A1, COL5A1, FN1, VCAN, POSTN |
| Degradation | MMP2, MMP3, MMP9, MMP14, ADAMTS2, ADAMTS4, ADAMTS5 |
| Inhibition | TIMP1, TIMP2, TIMP3, SERPINE1, RECK |
| Crosslinking | LOX, LOXL1, LOXL2, PLOD1, PLOD2, P4HA1, P4HA2 |

**ECM accumulation index:**

Exploratory index, not a validated measure of fibrosis or actual ECM turnover. MMP abundance does not directly measure MMP enzymatic activity.

---

## Key Findings

### 1. ECM accumulation index increases across NC → EU → EC (RNA)

| Module | Estimate per group step | padj | Direction |
|---|---|---|---|
| synthesis | 0.107 | 0.543 | not significant |
| degradation | 0.427 | 0.016 | increasing |
| **inhibition** | **0.836** | **0.00011** | **strongly increasing** |
| crosslinking | 0.252 | 0.048 | increasing |
| **ECM_index** | **0.768** | **0.0025** | **increasing** |

The shift toward matrix accumulation is driven primarily by **increased inhibition of degradation** (TIMP1/TIMP2/TIMP3/SERPINE1/RECK) and **increased crosslinking** (LOX/PLOD2) — **not by increased synthesis** (padj = 0.54).

### 2. RNA–protein concordance is moderate

| Contrast | Overlapping genes | Spearman rho | p |
|---|---|---|---|
| EC vs NC (Table S4, full proteome) | 7,733 | 0.440 | < 2.2e-16 |
| EC vs EU (Table S8, fibrosis-related) | 511 | 0.446 | < 2.2e-16 |

Pattern counts (EC vs NC): 342 concordant up, 674 concordant down, 103 discordant (62 RNA-up/protein-down + 41 RNA-down/protein-up), 1,422 RNA-only, 2,010 protein-only.

### 3. ECM genes with concordant RNA + protein evidence (EC vs NC)

22 of 26 ECM module genes detected in both assays. Strongest concordant upregulation:
- **TIMP1** (RNA +3.24, protein +1.50) — inhibition
- **TIMP2** (RNA +2.66, protein +1.83) — inhibition
- **MMP2** (RNA +1.79, protein +1.29) — degradation
- **COL1A2** (RNA +1.18, protein +0.71) — synthesis
- **LOX** (RNA +1.15, protein +1.46) — crosslinking

Protein-only changes (candidate post-transcriptional regulation): COL1A1, P4HA2, PLOD1, MMP14.

### 4. Functional enrichment confirms ECM remodelling

All seven target GO terms present among EC-upregulated genes: ECM organization (padj 9.9e-12), collagen fibril organization (2.5e-3), cell-substrate adhesion (1.1e-7), wound healing (5.0e-13), regulation of membrane protein ectodomain proteolysis (7.3e-3), collagen metabolic process (1.0e-3), collagen biosynthetic process (3.7e-2).

## References

Article: Multi-Omics Integration Highlights the Role of Ubiquitination in Endometriosis Fibrosis (2024), Journal of Translational Medicine

GEO: GSE212787

ProteomeXchange: PXD036497

Supplementary: 12967_2024_5245_MOESM5_ESM.xlsx (Table S4), 12967_2024_5245_MOESM9_ESM.xlsx (Table S8)
