#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(purrr)
})

source("/home/jp2045/quasar-sc-paper/code/plot-utils.R")

args <- commandArgs(trailingOnly = TRUE)
gene_prop_files <- read_tsv(args[1], show_col_types = FALSE)
cluster_sizes <- read_tsv(args[2], show_col_types = FALSE)

main_keys <- c(
  "CD4_NC", "CD4_ET", "CD4_SOX4", "CD8_ET", "CD8_NC", "CD8_S100B",
  "NK", "NK_R", "Plasma", "B_Mem", "B_IN", "Mono_C", "Mono_NC", "DC"
)
main_labels <- unname(cell_type_lookup[main_keys])

if ("dataset" %in% names(gene_prop_files)) {
  gene_prop_files <- gene_prop_files |> filter(dataset == "onek1k")
}

n_genes <- gene_prop_files |>
  filter(cell_type %in% main_keys) |>
  mutate(
    n_genes = map_int(
      properties_file,
      \(f) sum(read_tsv(f, show_col_types = FALSE)$pb_non_zero_frac_pre_count > 0.1)
    ),
    cluster = unname(cell_type_lookup[cell_type])
  ) |>
  select(cluster, n_genes)

summary <- cluster_sizes |>
  filter(cell_label %in% main_labels) |>
  transmute(
    cluster = cell_label,
    n_cells,
    n_individuals = n_indiv
  ) |>
  left_join(n_genes, by = "cluster") |>
  arrange(desc(n_cells))

write_tsv(summary, "cluster-expression-summary.tsv")
