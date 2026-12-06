#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
  library(scales)
})

source("/home/jp2045/quasar-sc-paper/code/plot-utils.R")

args <- commandArgs(trailingOnly = TRUE)

pb_data_files <- read_tsv(args[1], show_col_types = FALSE)
sc_data_files <- read_tsv(args[2], show_col_types = FALSE)

cell_types <- "CD4_NC"
method_levels <- c("lm", "p_glmm_sc_no_spa", "p_glmm_sc")

donor_frac_series <- function(df) {
  df |>
    filter(
      dataset == "onek1k",
      cell_type %in% cell_types,
      as.numeric(cell_frac) == 1,
      as.numeric(count_frac) == 1,
      as.numeric(min_n_cells) < 0
          )
}

manifest <- bind_rows(
  pb_data_files |>
    donor_frac_series() |>
    filter(model == "lm", pb_type == "logcounts", int_cov == "none") |>
    mutate(method = "lm"),
  sc_data_files |>
    donor_frac_series() |>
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

egenes <- tests |>
  summarise(
    n_egene = sum(p.adjust(pvalue, method = "BH") < 0.05, na.rm = TRUE),
    .by = c(indiv_frac, method)
  ) |>
  mutate(
    indiv_frac = as.numeric(indiv_frac),
    method_label = factor(
      unname(method_lookup[method]),
      levels = unname(method_lookup[method_levels])
    )
  )

frac_breaks <- sort(unique(egenes$indiv_frac))

figure <- egenes |>
  ggplot(aes(indiv_frac, n_egene, colour = method_label, group = method_label)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  scale_x_continuous(
    breaks = frac_breaks,
    labels = percent(frac_breaks, accuracy = NULL, drop0trailing = TRUE)
  ) +
  scale_colour_manual(
    values = method_col_lookup[unname(method_lookup[method_levels])],
    drop = FALSE
  ) +
  labs(
    x = "Donor fraction",
    y = "Number of eGenes",
    colour = NULL
  ) +
  theme_jp() +
  theme(legend.position = "top")

ggsave("power-donor-frac-plot.pdf", figure, width = 8, height = 5)
saveRDS(figure, "power-donor-frac-plot.rds")
