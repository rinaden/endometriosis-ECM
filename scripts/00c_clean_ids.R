library(tidyverse)

x <- read.csv("data/rna/rna_counts.csv", check.names = FALSE)

# Trim whitespace
x$gene_id <- trimws(x$gene_id)

# Drop rows with empty or NA gene_id
n_before <- nrow(x)
x <- x[!is.na(x$gene_id) & x$gene_id != "", ]
cat("Dropped", n_before - nrow(x), "rows with empty/NA gene_id\n")

# Handle NA in count columns
m <- as.matrix(x[, -1])
storage.mode(m) <- "numeric"

na_rows <- rowSums(is.na(m))
cat("Rows with any NA:", sum(na_rows > 0), "\n")

# Drop rows where ALL counts are NA (completely empty rows)
all_na <- rowSums(!is.na(m)) == 0
if (sum(all_na) > 0) {
  cat("Dropping", sum(all_na), "rows with all-NA counts\n")
  x <- x[!all_na, ]
  m <- m[!all_na, ]
}

# For remaining partial NAs, set to 0 (missing count = zero reads)
if (sum(is.na(m)) > 0) {
  cat("Setting", sum(is.na(m)), "partial NA counts to 0\n")
  m[is.na(m)] <- 0
}

x[, -1] <- as.data.frame(m)

# Verify
stopifnot(!any(duplicated(x$gene_id)))
stopifnot(!any(is.na(x$gene_id)))
stopifnot(all(x$gene_id != ""))
stopifnot(!any(is.na(m)))

write.csv(x, "data/rna/rna_counts.csv", row.names = FALSE)

cat("Final dimensions:", nrow(x), "x", ncol(x), "\n")
cat("Any NA in counts:", any(is.na(m)), "\n")
cat("Non-integer:", any(m != round(m)), "| negative:", any(m < 0), "\n")