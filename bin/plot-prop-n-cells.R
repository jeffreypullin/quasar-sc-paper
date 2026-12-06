#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(purrr)
  library(tidyr)
  library(data.table)
})

source("/home/jp2045/quasar-sc-paper/code/plot-utils.R")

args <- commandArgs(trailingOnly = TRUE)
perm_pb_data_files <- read_tsv(args[1], show_col_types = FALSE)
cells_per_indiv <- read_tsv(args[2], show_col_types = FALSE)

main_types <- c("Plasma", "B_IN", "CD4_NC")

p_threshold <- 1e-4

tail_counts <- function(pvalue) {
  tibble(n_below = sum(pvalue < p_threshold), n_tests = length(pvalue))
}

tail_summary <- function(files, prop_file) {
  tests <- rbindlist(map(files, \(x) fread(x, select = c("feature_id", "pvalue"))))
  tests <- tests[!is.na(pvalue)]
  keep <- fread(prop_file, select = c("feature_id", "pb_non_zero_frac"))
  keep <- unique(keep[pb_non_zero_frac > 0.1, feature_id])
  all <- tail_counts(tests$pvalue)
  nz <- tail_counts(tests[feature_id %in% keep, pvalue])
  bind_cols(all, rename(nz, n_below_nz = n_below, n_tests_nz = n_tests))
}

tails <- perm_pb_data_files |>
  filter(
    model == "lm",
    pb_type == "logcounts",
    int_cov == "none",
    indiv_frac == 1,
    count_frac == 1,
    as.numeric(min_n_cells) < 0,
    cell_type %in% main_types
      ) |>
  summarise(
    file_list = list(variant_file),
    prop_file = first(prop_file),
    .by = c(cell_type, cell_frac)
  ) |>
  mutate(summary = map2(file_list, prop_file, tail_summary)) |>
  unnest(summary) |>
  select(-file_list, -prop_file)

tail_data <- tails |>
  mutate(obs_exp = n_below / (n_tests * p_threshold)) |>
  select(cell_type, cell_frac, n_below, n_tests, obs_exp)

tail_data_nz <- tails |>
  transmute(
    cell_type,
    cell_frac,
    n_below = n_below_nz,
    n_tests = n_tests_nz,
    obs_exp = n_below / (n_tests * p_threshold)
  )

# Mirrors subsample_cells_within_individuals: floor(frac * n), at least 1 cell.
cells_data <- cells_per_indiv |>
  filter(n_cells > 0) |>
  inner_join(
    tibble(cell_type = main_types, cell_label = unname(cell_type_lookup[main_types])),
    by = "cell_label"
  ) |>
  inner_join(distinct(tail_data, cell_type, cell_frac), by = "cell_type", relationship = "many-to-many") |>
  mutate(n_cells_ds = pmax(1, floor(cell_frac * n_cells))) |>
  summarise(
    mean_cells_per_donor = mean(n_cells_ds),
    median_cells_per_donor = median(n_cells_ds),
    .by = c(cell_type, cell_frac)
  )

join_cells <- function(tails) {
  inner_join(tails, cells_data, by = c("cell_type", "cell_frac")) |>
    arrange(cell_type, cell_frac)
}

plot_data <- join_cells(tail_data)
plot_data_nz <- join_cells(tail_data_nz)

write_tsv(plot_data, "prop-n-cells.tsv")
write_tsv(plot_data_nz, "prop-n-cells-nz10.tsv")

ct_levels <- unname(cell_type_lookup[main_types[main_types %in% plot_data$cell_type]])

make_plot <- function(data, title) {
  data |>
    mutate(cell_type = factor(unname(cell_type_lookup[cell_type]), levels = ct_levels)) |>
    ggplot(aes(mean_cells_per_donor, obs_exp, colour = cell_type)) +
    geom_vline(xintercept = c(5, 10), colour = "red", linetype = "dashed") +
    geom_hline(yintercept = 1, linetype = "dashed") +
    geom_path() +
    geom_point(size = 2) +
    scale_x_log10(breaks = c(1, 2, 5, 10, 100, 1000)) +
    scale_colour_manual(
      values = setNames(cell_type_cols, cell_type_lookup[names(cell_type_cols)]),
      drop = TRUE
    ) +
    labs(
      title = title,
      x = "Mean cells per donor",
      y = "Observed / expected permutation p < 1e-4",
      colour = "Cell type"
    ) +
    theme_jp_vgrid()
}

p <- make_plot(plot_data, method_lookup[["lm"]])
p_nz <- make_plot(
  plot_data_nz,
  paste0(method_lookup[["lm"]], ", genes with non-zero counts in >10% of donors")
)

ggsave("prop-n-cells-plot.pdf", p, width = 10, height = 7)
saveRDS(p, "prop-n-cells-plot.rds")
ggsave("prop-n-cells-nz10-plot.pdf", p_nz, width = 10, height = 7)
saveRDS(p_nz, "prop-n-cells-nz10-plot.rds")
