#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(purrr)
  library(tidyr)
  library(scales)
})

source("/home/jp2045/quasar-sc-paper/code/plot-utils.R")

args <- commandArgs(trailingOnly = TRUE)

pb_data_files <- read_tsv(args[1], show_col_types = FALSE)
perm_pb_data_files <- read_tsv(args[2], show_col_types = FALSE)

example_cell_types <- c("Plasma", "B_IN", "CD4_NC")
model_keys <- c("nb_glm", "nb_glm_no_quant")
model_levels <- unname(method_lookup[model_keys])
# High-contrast pair: blue (with quantile residuals) vs vermillion (without)
model_cols <- c(
  "Pseudobulk NB-GLM" = "#0072B2",
  "Pseudobulk NB-GLM (no quantile residuals)" = "#D55E00"
)
ct_levels <- unname(cell_type_lookup[example_cell_types])

# Genes at or below the median pseudobulk CV (drop the top 0.5)
keep_genes_by_pb_cv <- function(manifest) {
  prop_col <- if ("gene_prop_file" %in% names(manifest)) {
    "gene_prop_file"
  } else if ("prop_file" %in% names(manifest)) {
    "prop_file"
  } else {
    stop("Manifest is missing gene_prop_file / prop_file")
  }

  manifest |>
    select(cell_type, prop_path = all_of(prop_col)) |>
    distinct() |>
    mutate(props = map(prop_path, \(f) read_tsv(f, show_col_types = FALSE))) |>
    select(cell_type, props) |>
    unnest(props) |>
    filter(is.finite(pb_cv)) |>
    mutate(cv_cut = quantile(pb_cv, 0.5), .by = cell_type) |>
    filter(pb_cv <= cv_cut) |>
    distinct(cell_type, feature_id)
}

compute_qq_data <- function(files, keep_features) {
  # Read only the columns needed, one file at a time, so peak memory stays
  # near one variant file plus the accumulated p-value vector.
  pvalue <- map(
    files,
    \(x) {
      read_tsv(x, col_select = c(feature_id, pvalue), show_col_types = FALSE) |>
        filter(feature_id %in% keep_features) |>
        pull(pvalue)
    }
  ) |>
    list_c()
  pvalue <- pvalue[is.finite(pvalue)]
  n <- length(pvalue)
  idx <- seq_len(n)
  m <- idx / (n + 1)
  c <- abs(qnorm(0.05 / 2))
  s <- sqrt(idx * (n - idx + 1) / (n + 1)^2 / (n + 2))
  lower_ci <- m - c * s
  upper_ci <- m + c * s
  rm(idx, s)

  log_x_pvalue <- -log10(m)
  rm(m)
  y_pvalue <- sort(pvalue)
  rm(pvalue)
  # Integer bin ids avoid a 30M-row tibble before aggregation.
  bin_id <- findInterval(log_x_pvalue, seq(0, 6, by = 0.1), rightmost.closed = TRUE)
  rm(log_x_pvalue)
  bin_id[bin_id < 1L] <- 1L
  bin_id[bin_id > 60L] <- 60L

  tibble(
    x_bin = factor(seq_len(60L)),
    log_y_pvalue = -log10(as.numeric(tapply(y_pvalue, bin_id, mean))),
    log_lower_ci = -log10(as.numeric(tapply(lower_ci, bin_id, mean))),
    log_upper_ci = -log10(as.numeric(tapply(upper_ci, bin_id, mean))),
    log_x_bin_mid = seq(0.05, 5.95, by = 0.1)
  ) |>
    filter(is.finite(log_y_pvalue))
}

# Panel a: genotype-permutation QQ calibration
qq_manifest <- perm_pb_data_files |>
  filter(
    dataset == "onek1k",
    cell_type %in% example_cell_types,
    model %in% model_keys,
    cell_frac == 1,
    indiv_frac == 1,
    count_frac == 1,
    int_cov == "none"
  )

qq_keep_genes <- keep_genes_by_pb_cv(qq_manifest)

qq_data <- qq_manifest |>
  summarise(
    file_list = list(variant_file),
    .by = c(cell_type, model)
  ) |>
  rowwise() |>
  mutate(
    keep_features = list(qq_keep_genes$feature_id[qq_keep_genes$cell_type == cell_type]),
    qq = list(compute_qq_data(file_list, keep_features))
  ) |>
  ungroup() |>
  select(-file_list, -keep_features) |>
  unnest(qq) |>
  mutate(
    cell_type = factor(unname(cell_type_lookup[cell_type]), levels = ct_levels),
    model = factor(unname(method_lookup[model]), levels = model_levels)
  )

p_qq <- qq_data |>
  ggplot(aes(
    log_x_bin_mid, log_y_pvalue,
    ymin = log_lower_ci, ymax = log_upper_ci,
    colour = model
  )) +
  geom_abline(linetype = "dashed") +
  geom_ribbon(aes(fill = model), linetype = 2, alpha = 0.1, colour = NA) +
  geom_point(alpha = 0.8, size = 1.2) +
  scale_colour_manual(values = model_cols, drop = FALSE) +
  scale_fill_manual(values = model_cols, drop = FALSE) +
  facet_wrap(vars(cell_type), nrow = 1) +
  labs(
    x = "Expected -log10(p-value)",
    y = "Observed -log10(p-value)",
    colour = "Method",
    fill = "Method"
  ) +
  theme_jp() +
  theme(legend.position = "top")

# Panel b: discovery power
power_manifest <- pb_data_files |>
  filter(
    dataset == "onek1k",
    cell_type %in% example_cell_types,
    model %in% model_keys,
    pb_type == "counts",
    cell_frac == 1,
    indiv_frac == 1,
    min_n_cells < 0,
    count_frac == 1,
    int_cov == "none"
  )

if (nrow(power_manifest) == 0L) {
  power_variants <- tibble(
    cell_type = character(),
    model = character(),
    n_sig_variant = integer()
  )
  power_genes <- tibble(
    cell_type = character(),
    model = character(),
    n_sig_gene = integer()
  )
} else {
  power_variants <- power_manifest |>
    rowwise() |>
    mutate(n_sig_variant = list(read_tsv(power_file, show_col_types = FALSE))) |>
    unnest(n_sig_variant) |>
    summarise(n_sig_variant = sum(n_sig_variant), .by = c(cell_type, model))

  power_genes <- power_manifest |>
    summarise(region_files = list(region_file), .by = c(cell_type, model)) |>
    mutate(
      n_sig_gene = map_int(region_files, \(files) {
        map(files, \(f) {
          read_tsv(f, col_select = c(feature_id, pvalue), show_col_types = FALSE)
        }) |>
          list_rbind() |>
          filter(is.finite(pvalue)) |>
          summarise(n = sum(p.adjust(pvalue, method = "BH") < 0.05)) |>
          pull(n)
      })
    ) |>
    select(cell_type, model, n_sig_gene)
}

label_power <- function(data, value) {
  data |>
    mutate(
      cell_type = factor(unname(cell_type_lookup[cell_type]), levels = ct_levels),
      model = factor(unname(method_lookup[model]), levels = model_levels),
      value = .data[[value]]
    )
}

p_var <- label_power(power_variants, "n_sig_variant") |>
  ggplot(aes(cell_type, value, fill = model)) +
  geom_col(position = "dodge2") +
  scale_fill_manual(values = model_cols, drop = FALSE) +
  scale_y_continuous(labels = label_number(scale_cut = cut_short_scale())) +
  labs(y = "Significant variants", x = "Cell type", fill = "Method") +
  coord_flip() +
  theme_jp_vgrid()

p_gene <- label_power(power_genes, "n_sig_gene") |>
  ggplot(aes(cell_type, value, fill = model)) +
  geom_col(position = "dodge2") +
  scale_fill_manual(values = model_cols, drop = FALSE) +
  labs(y = "Significant genes", x = NULL, fill = "Method") +
  coord_flip() +
  theme_jp_vgrid() +
  guides(fill = "none")

p_power <- p_var + p_gene +
  plot_layout(guides = "collect") &
  theme(legend.position = "top")

figure <- p_qq / p_power +
  plot_layout(heights = c(1, 1.1)) +
  plot_annotation(tag_levels = "a")

ggsave("nb-quant-res-plot.pdf", figure, width = 10, height = 8)
saveRDS(figure, "nb-quant-res-plot.rds")
