#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
  library(scales)
  library(patchwork)
})

source("/home/jp2045/quasar-sc-paper/code/plot-utils.R")

args <- commandArgs(trailingOnly = TRUE)

pb_data_files <- read_tsv(args[1], show_col_types = FALSE)
sc_data_files <- read_tsv(args[2], show_col_types = FALSE)

cell_types <- c("Plasma", "B_IN", "CD4_NC")
method_levels <- c("lm", "p_glmm_sc_no_spa", "p_glmm_sc")

cell_frac_series <- function(df) {
  df |>
    filter(
      dataset == "onek1k",
      as.numeric(indiv_frac) == 1,
      as.numeric(count_frac) == 1,
      as.numeric(min_n_cells) < 0,
      cell_type %in% cell_types
          )
}

manifest <- bind_rows(
  pb_data_files |>
    cell_frac_series() |>
    filter(model == "lm", pb_type == "logcounts", int_cov == "none") |>
    mutate(method = "lm"),
  sc_data_files |>
    cell_frac_series() |>
    filter(
      model == "p_glmm_sc",
      data_type == "counts",
      cov_spec == "bulk_pca",
      as.character(k) == "none",
      int_cov == "none",
      ablate %in% c("none", "spa")
    ) |>
    mutate(method = if_else(ablate == "spa", "p_glmm_sc_no_spa", "p_glmm_sc"))
)

tests <- manifest |>
  rowwise() |>
  mutate(test = list(read_tsv(region_file, show_col_types = FALSE))) |>
  unnest(test) |>
  ungroup()

keep_genes <- manifest |>
  distinct(cell_type, cell_frac, gene_prop_file) |>
  rowwise() |>
  mutate(feature_id = list(
    read_tsv(gene_prop_file, show_col_types = FALSE) |>
      filter(pb_non_zero_frac > 0.1) |>
      pull(feature_id)
  )) |>
  ungroup() |>
  select(cell_type, cell_frac, feature_id) |>
  unnest(feature_id) |>
  distinct()

count_egenes <- function(df) {
  df |>
    summarise(
      n_egene = sum(p.adjust(pvalue, method = "BH") < 0.05, na.rm = TRUE),
      .by = c(cell_type, cell_frac, method)
    ) |>
    mutate(
      cell_frac = as.numeric(cell_frac),
      method_label = factor(unname(method_lookup[method]), levels = unname(method_lookup[method_levels])),
      cell_type_label = factor(
        cell_type_lookup[cell_type],
        levels = unname(cell_type_lookup[cell_types])
      )
    )
}

plot_egenes <- function(egenes) {
  cell_frac_breaks <- sort(unique(egenes$cell_frac))
  cell_frac_labels <- percent(cell_frac_breaks, accuracy = NULL, drop0trailing = TRUE)

  egenes |>
    ggplot(aes(cell_frac, n_egene, colour = method_label, group = method_label)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    scale_x_log10(
      breaks = cell_frac_breaks,
      labels = cell_frac_labels,
      guide = guide_axis(angle = 45)
    ) +
    scale_colour_manual(values = method_col_lookup[unname(method_lookup[method_levels])]) +
    facet_wrap(~cell_type_label, scales = "free_y") +
    labs(
      x = "Cell fraction",
      y = "Number of eGenes",
      colour = NULL
    ) +
    theme_jp()
}

figure <- plot_egenes(count_egenes(tests)) /
  plot_egenes(count_egenes(semi_join(tests, keep_genes, by = c("cell_type", "cell_frac", "feature_id")))) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a", tag_suffix = ")") &
  theme(legend.position = "top")

ggsave("power-cell-frac-plot.pdf", figure, width = 12, height = 10)
