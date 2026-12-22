library(tidyverse)

raw <- read.csv("data/rna/rna_counts.csv", check.names = FALSE)

# Strip "Count_ " prefix and any leading/trailing whitespace
clean_names <- gsub("^Count_\\s*", "", names(raw))
clean_names <- trimws(clean_names)
clean_names[1] <- "gene_id"   # first column is gene_id

names(raw) <- clean_names

# Verify 20 sample columns
stopifnot(ncol(raw) == 21)
cat("Sample columns:\n")
print(names(raw)[-1])

write.csv(raw, "data/rna/rna_counts.csv", row.names = FALSE)