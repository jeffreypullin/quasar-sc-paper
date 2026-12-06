#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(ggupset)
})

source("/home/jp2045/quasar-sc-paper/code/plot-utils.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("Usage: plot-sct-counts-egene-upset.R <sc-int-eqtl-hits.tsv>")
}

sets <- c(
  "QuASAR counts",
  "QuASAR SCT counts",
  "CASTIE counts",
  "CASTIE SCT counts"
)

hits <- read_tsv(args[1], show_col_types = FALSE) |>
  filter(
    cell_type == "B_all",
    model %in% c("p_glmm_sc", "castie"),
    data_type %in% c("counts", "sct_counts"),
    int_cov == "pseudotime",
    as.character(k) == "none"
  ) |>
  mutate(
    set = paste(
      if_else(model == "p_glmm_sc", "QuASAR", "CASTIE"),
      if_else(data_type == "counts", "counts", "SCT counts")
    )
  )

set_n <- hits |>
  distinct(set, feature_id) |>
  count(set, name = "n")
set_label <- setNames(
  paste0(sets, " (", coalesce(set_n$n[match(sets, set_n$set)], 0L), ")"),
  sets
)

membership <- hits |>
  distinct(feature_id, set) |>
  summarise(sets = list(unname(set_label[set])), .by = feature_id)

p <- membership |>
  ggplot(aes(x = sets)) +
  geom_bar(width = 0.7, fill = "#333333") +
  scale_x_upset(sets = unname(set_label)) +
  labs(x = NULL, y = "Number of eGenes") +
  theme_jp()

ggsave(
  "sct-counts-egene-upset.pdf",
  p,
  width = 8.5,
  height = 5
)
