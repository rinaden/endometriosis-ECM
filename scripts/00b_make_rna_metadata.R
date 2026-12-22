library(tidyverse)

samples <- c(
  "EU1S","EU2S","EU3S","EU4P","EU5P","EU6P","EU8P",
  "EC1S","EC6P","EC7P","EC8P","EC9P","EC11P","EC12P",
  "NC5P","NC6P","NC7P","NC8P","NC9P","NC10S"
)

group <- case_when(
  grepl("^EU", samples) ~ "EU",
  grepl("^EC", samples) ~ "EC",
  grepl("^NC", samples) ~ "NC"
)
stage <- case_when(group == "NC" ~ 0, group == "EU" ~ 1, group == "EC" ~ 2)

meta <- data.frame(sample_id = samples, group = group, stage = stage)
write.csv(meta, "metadata/rna_metadata.csv", row.names = FALSE)

cat("Group counts:\n")
print(table(meta$group))
