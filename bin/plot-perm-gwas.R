#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(purrr)
  library(tidyr)
})

source("/home/jp2045/quasar-sc-paper/code/plot-utils.R")

args <- commandArgs(trailingOnly = TRUE)

sc_gwas_data_files <- read_tsv(args[1], col_types = cols(.default = "c"))
pb_gwas_data_files <- read_tsv(args[2], col_types = cols(.default = "c"))

method_keys <- c(
  "lm" = "Pseudobulk LM",
  "p_glmm_id" = "Pseudobulk P-GLMM",
  "p_glmm_sc_ablate" = unname(method_lookup[["p_glmm_sc_ablate"]])
)
method_levels <- unname(method_keys)

gwas_data <- bind_rows(
  sc_gwas_data_files |>
    mutate(model = "p_glmm_sc_ablate"),
  pb_gwas_data_files
) |>
  mutate(
    n_total = map_dbl(n_variants, \(f) as.numeric(read_lines(f, n_max = 1))),
    pvals = map(sig_variant_file, \(f) read_tsv(f, show_col_types = FALSE)$pvalue)
  ) |>
  expand_grid(threshold = c(5e-8, 5e-11)) |>
  mutate(
    expected = n_total * threshold,
    observed = map2_dbl(pvals, threshold, \(p, t) sum(p < t, na.rm = TRUE))
  )

all_counts <- gwas_data |>
  summarise(
    expected = sum(expected),
    observed = sum(observed),
    .by = c(model, cell_type, threshold)
  ) |>
  pivot_longer(
    cols = c(expected, observed),
    names_to = "type",
    values_to = "count"
  ) |>
  mutate(
    method = factor(unname(method_keys[model]), levels = method_levels),
    type = factor(
      type,
      levels = c("observed", "expected"),
      labels = c("Observed", "Expected")
    ),
    threshold = factor(
      formatC(threshold, format = "e", digits = 0),
      levels = c("5e-08", "5e-11")
    )
  )

write_tsv(all_counts, "perm-gwas-overall-plot.tsv")

p <- all_counts |>
  ggplot(aes(threshold, count, fill = type)) +
  geom_col(position = "dodge2") +
  facet_wrap(~method, nrow = 1) +
  scale_fill_manual(values = c(Observed = "grey20", Expected = "grey70")) +
  labs(
    x = "P-value threshold",
    y = "Significant variants",
    fill = NULL
  ) +
  theme_jp() +
  theme(legend.position = "top")

ggsave("perm-gwas-overall-plot.pdf", p, width = 10, height = 4)
saveRDS(p, "perm-gwas-overall-plot.rds")
