#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

args <- commandArgs(trailingOnly = TRUE)
ind <- as.integer(args[[1]])
cell_type <- args[[2]]
cov_path <- args[[3]]

set.seed(ind * 10 + 64)

scpc_cols <- paste0("scPC_", 1:5)
cov_data <- read_tsv(cov_path, show_col_types = FALSE)
perm_row <- sample.int(nrow(cov_data))

cov_data <- cov_data |>
  mutate(
    across(all_of(scpc_cols), \(x) x[perm_row], .names = "{.col}_perm")
  )

write_tsv(cov_data, paste0("permute-", cell_type, "-scpc_all-", ind, ".tsv"))
