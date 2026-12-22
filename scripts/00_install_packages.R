options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))

if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

BiocManager::install(c(
    "DESeq2", "limma", "org.Hs.eg.db", "AnnotationDbi",
    "clusterProfiler", "enrichplot"
), update = FALSE, ask = FALSE)

install.packages(c(
    "tidyverse", "pheatmap", "ggrepel", "patchwork", "msigdbr", "readxl"
))
