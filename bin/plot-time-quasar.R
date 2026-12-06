#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(forcats)
  library(ggplot2)
  library(readr)
  library(scales)
  library(stringr)
})

source("/home/jp2045/quasar-sc-paper/code/plot-utils.R")

read_time <- function(path) {
  data <- read.delim(path)
  raw_str <- colnames(data)
  str <- str_extract(raw_str, "(?<=real\\.).*")
  as.numeric(str)
}

write_time_tsv <- function(data, path) {
  per_cell <- data |>
    mutate(multiple = time / min(time), .by = cell_type) |>
    arrange(cell_type, time) |>
    select(cell_type, method = type, time_h = hours, multiple)

  overall <- per_cell |>
    summarise(time_h = sum(time_h), .by = method) |>
    mutate(
      cell_type = "Overall",
      multiple = time_h / min(time_h)
    ) |>
    arrange(time_h) |>
    select(cell_type, method, time_h, multiple)

  bind_rows(per_cell, overall) |>
    write_tsv(path)
}

args <- commandArgs(trailingOnly = TRUE)
pb_data_files <- read_tsv(args[1], show_col_types = FALSE)
sc_data_files <- read_tsv(args[2], show_col_types = FALSE)

method_levels <- c(
  "Pseudobulk LM",
  "Pseudobulk P-GLMM",
  "Single-cell P-GLMM",
  "Single-cell P-GLMM (no donor totals)"
)
method_cols <- c(
  "Pseudobulk LM" = method_col_lookup[["Pseudobulk LM"]],
  "Pseudobulk P-GLMM" = "#882255",
  "Single-cell P-GLMM" = method_col_lookup[["Single-cell P-GLMM"]],
  "Single-cell P-GLMM (no donor totals)" =
    method_col_lookup[["Single-cell P-GLMM (no donor totals)"]]
)
method_keys <- c(
  "pb-lm" = "Pseudobulk LM",
  "pb-p_glmm_id" = "Pseudobulk P-GLMM",
  "sc-p_glmm_sc" = "Single-cell P-GLMM",
  "sc-p_glmm_sc_ablate" = "Single-cell P-GLMM (no donor totals)"
)

is_full_data <- function(data) {
  data |>
    filter(
      dataset == "onek1k",
      !cell_type %in% c("B_all", "T_all"),
      as.numeric(cell_frac) == 1,
      as.numeric(indiv_frac) == 1,
      as.numeric(min_n_cells) < 0,
      as.numeric(count_frac) == 1,
      int_cov == "none"
    )
}

sum_time <- function(manifest) {
  manifest |>
    rowwise() |>
    mutate(time = read_time(time_file)) |>
    ungroup() |>
    summarise(time = sum(time), .by = c(cell_type, model))
}

sc_time_data <- sc_data_files |>
  is_full_data() |>
  filter(
    model == "p_glmm_sc",
    cov_spec == "bulk_pca",
    as.character(k) == "none",
    coalesce(as.character(ablate), "none") %in% c("none", "donor-totals")
  ) |>
  mutate(model = if_else(ablate == "donor-totals", paste0(model, "_ablate"), model)) |>
  sum_time()

pb_time_data <- pb_data_files |>
  is_full_data() |>
  filter(
    model %in% c("lm", "p_glmm_id")
  ) |>
  sum_time()

plot_data <- bind_rows(
  sc_time_data |> mutate(type = paste0("sc-", model)),
  pb_time_data |> mutate(type = paste0("pb-", model))
) |>
  filter(type %in% names(method_keys)) |>
  mutate(
    cell_type = coalesce(unname(cell_type_lookup[cell_type]), cell_type),
    type = factor(unname(method_keys[type]), levels = method_levels),
    hours = time / 3600
  )

write_time_tsv(plot_data, "p_glmm-speed-all-celltypes-plot.tsv")

p <- plot_data |>
  mutate(cell_type = fct_reorder(cell_type, hours, .fun = max)) |>
  ggplot(aes(cell_type, hours, fill = type)) +
  geom_col(position = "dodge2") +
  coord_flip() +
  scale_y_continuous(breaks = breaks_width(1)) +
  scale_fill_manual(values = method_cols, drop = FALSE) +
  labs(
    x = "Cell type",
    y = "Time (h)",
    fill = "Method"
  ) +
  theme_jp_vgrid() +
  theme(legend.position = "right")

ggsave("p_glmm-speed-all-celltypes-plot.pdf", p, width = 14, height = 12)
