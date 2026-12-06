#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(purrr)
  library(tidyr)
  library(ggh4x)
  library(scales)
  library(data.table)
})

source("/home/jp2045/quasar-sc-paper/code/plot-utils.R")

args <- commandArgs(trailingOnly = TRUE)
cells_per_indiv <- read_tsv(args[1], show_col_types = FALSE)
pb_manifest <- read_tsv(args[2], show_col_types = FALSE)
sc_manifest <- read_tsv(args[3], show_col_types = FALSE)
spa_manifest <- read_tsv(args[4], show_col_types = FALSE)

n_cells_at_frac <- function(fracs) {
  cells_per_indiv |>
    filter(n_cells > 0, cell_label == cell_type_lookup[["B_IN"]]) |>
    cross_join(tibble(cell_frac = fracs)) |>
    mutate(n_keep = pmax(1, floor(cell_frac * n_cells))) |>
    summarise(n_cells = sum(n_keep), .by = cell_frac)
}

add_frac_label <- function(df) {
  ordered <- df |>
    distinct(cell_frac, n_cells) |>
    arrange(desc(cell_frac)) |>
    mutate(
      frac_label = paste0(
        percent(cell_frac, accuracy = 0.1, drop0trailing = TRUE),
        " (",
        comma(n_cells),
        ")"
      )
    )
  df |>
    left_join(ordered |> select(cell_frac, frac_label), by = "cell_frac") |>
    mutate(frac_label = factor(frac_label, levels = ordered$frac_label))
}

compute_qq_data <- function(variant_files, prop_file) {
  keep <- fread(prop_file, select = c("feature_id", "pb_non_zero_frac"))
  keep <- keep[pb_non_zero_frac > 0.1, unique(feature_id)]
  pvalue <- unlist(map(variant_files, function(x) {
    fread(x, select = c("feature_id", "pvalue"))[feature_id %in% keep, pvalue]
  }))
  pvalue <- pvalue[!is.na(pvalue)]
  n <- length(pvalue)
  if (n == 0) {
    return(tibble(
      log_x_bin_mid = numeric(),
      log_y_pvalue = numeric(),
      log_lower_ci = numeric(),
      log_upper_ci = numeric()
    ))
  }

  m <- (1:n) / (n + 1)
  c <- abs(qnorm(0.05 / 2))
  v <- (1:n) * (n - (1:n) + 1) / (n + 1)^2 / (n + 2)
  s <- sqrt(v)
  lower_ci <- m - c * s
  upper_ci <- m + c * s
  x_bin <- cut(-log10(m), breaks = seq(0, 6, by = 0.1), include.lowest = TRUE)

  tibble(x_bin, y_pvalue = sort(pvalue), lower_ci, upper_ci) |>
    summarise(
      log_y_pvalue = -log10(mean(y_pvalue)),
      log_lower_ci = -log10(mean(lower_ci)),
      log_upper_ci = -log10(mean(upper_ci)),
      .by = x_bin
    ) |>
    mutate(log_x_bin_mid = seq(0.05, 5.95, by = 0.1)[as.numeric(x_bin)])
}

sc_rows <- function(files, method) {
  files |>
    filter(
      model == "p_glmm_sc",
      cov_spec == "bulk_pca",
      as.character(k) == "none",
      as.numeric(indiv_frac) == 1,
      as.numeric(count_frac) == 1,
      as.numeric(min_n_cells) < 0,
      cell_type == "B_IN"
          ) |>
    mutate(method = method)
}

manifest <- bind_rows(
  pb_manifest |>
    filter(
      model == "lm",
      pb_type == "logcounts",
      int_cov == "none",
      as.numeric(indiv_frac) == 1,
      as.numeric(count_frac) == 1,
      as.numeric(min_n_cells) < 0,
      cell_type == "B_IN"
          ) |>
    mutate(method = "lm"),
  sc_rows(sc_manifest, "p_glmm_sc"),
  sc_rows(spa_manifest, "p_glmm_sc_no_spa")
) |>
  summarise(
    file_list = list(variant_file),
    prop_file = first(prop_file),
    .by = c(method, cell_frac)
  )

plot_data <- manifest |>
  mutate(
    cell_frac = as.numeric(cell_frac),
    qq_data = map2(file_list, prop_file, compute_qq_data)
  ) |>
  select(-file_list, -prop_file) |>
  unnest(qq_data) |>
  left_join(n_cells_at_frac(sort(unique(manifest$cell_frac))), by = "cell_frac")

method_levels <- c("lm", "p_glmm_sc_no_spa", "p_glmm_sc")
method_labels <- unname(method_lookup[method_levels])

p <- add_frac_label(plot_data) |>
  mutate(method = factor(unname(method_lookup[method]), levels = method_labels)) |>
  ggplot(aes(
    log_x_bin_mid, log_y_pvalue,
    ymin = log_lower_ci, ymax = log_upper_ci,
    colour = method, fill = method
  )) +
  geom_point(alpha = 0.8, size = 0.8) +
  geom_abline(linetype = "dashed") +
  geom_ribbon(linetype = 2, alpha = 0.1) +
  scale_colour_manual(values = method_col_lookup[method_labels], drop = FALSE) +
  scale_fill_manual(values = method_col_lookup[method_labels], drop = FALSE) +
  facet_grid2(
    vars(method), vars(frac_label),
    scales = "free_y",
    independent = "y"
  ) +
  labs(
    title = "Genes with non-zero counts in >10% of donors",
    x = "Expected -log10(p-value)",
    y = "Observed -log10(p-value)"
  ) +
  theme_jp() +
  theme(legend.position = "none")

ggsave(
  "perm-cell-frac-B_IN-nz10-plot.pdf",
  p,
  width = max(16, 2.6 * n_distinct(plot_data$cell_frac)),
  height = 5 * n_distinct(plot_data$method),
  limitsize = FALSE
)
saveRDS(p, "perm-cell-frac-B_IN-nz10-plot.rds")
