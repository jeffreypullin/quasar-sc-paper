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
  library(patchwork)
})

source("/home/jp2045/quasar-sc-paper/code/plot-utils.R")

args <- commandArgs(trailingOnly = TRUE)

cell_types <- c("Plasma", "B_IN", "CD4_NC")

# Same within-donor rule as subsample_cells_within_individuals.
n_cells_at_frac <- function(fracs) {
  cells_per_indiv |>
    filter(n_cells > 0) |>
    inner_join(
      tibble(
        cell_type = cell_types,
        cell_label = unname(cell_type_lookup[cell_types])
      ),
      by = "cell_label"
    ) |>
    select(cell_type, n_donor = n_cells) |>
    cross_join(tibble(cell_frac = fracs)) |>
    mutate(n_keep = pmax(1, floor(cell_frac * n_donor))) |>
    summarise(n_cells = sum(n_keep), .by = c(cell_type, cell_frac))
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

compute_qq_data <- function(files) {
  pvalue <- unlist(map(files, function(x) fread(x, select = "pvalue")$pvalue))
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

  log_x_pvalue <- -log10(m)
  y_pvalue <- sort(pvalue)
  x_bin <- cut(
    log_x_pvalue,
    breaks = seq(0, 6, by = 0.1),
    include.lowest = TRUE
  )

  tibble(x_bin, y_pvalue, lower_ci, upper_ci) |>
    summarise(
      log_y_pvalue = -log10(mean(y_pvalue)),
      log_lower_ci = -log10(mean(lower_ci)),
      log_upper_ci = -log10(mean(upper_ci)),
      .by = x_bin
    ) |>
    mutate(log_x_bin_mid = seq(0.05, 5.95, by = 0.1)[as.numeric(x_bin)])
}

qq_by_group <- function(grouped) {
  grouped |>
    mutate(qq_data = map(file_list, compute_qq_data)) |>
    select(-file_list) |>
    unnest(qq_data)
}

plot_perm_cell_frac <- function(plot_data, model_label, out_file) {
  type_levels <- c("CD4_NC", "B_IN", "Plasma")
  type_levels <- type_levels[type_levels %in% plot_data$cell_type]
  colours <- setNames(cell_type_cols, cell_type_lookup[names(cell_type_cols)])

  panels <- imap(type_levels, function(ct, i) {
    panel <- add_frac_label(filter(plot_data, cell_type == ct)) |>
      mutate(cell_type = factor(cell_type_lookup[[ct]], levels = cell_type_lookup[[ct]])) |>
      ggplot(aes(
        log_x_bin_mid, log_y_pvalue,
        ymin = log_lower_ci, ymax = log_upper_ci,
        colour = cell_type
      )) +
      geom_point(alpha = 0.8, size = 0.8) +
      geom_abline(linetype = "dashed") +
      geom_ribbon(linetype = 2, alpha = 0.1) +
      scale_colour_manual(values = colours) +
      facet_grid2(
        vars(cell_type), vars(frac_label),
        scales = "free_y",
        independent = "y"
      ) +
      labs(
        title = if (i == 1) model_label else NULL,
        x = if (i == length(type_levels)) "Expected -log10(p-value)" else NULL,
        y = "Observed -log10(p-value)"
      ) +
      theme_jp() +
      theme(legend.position = "none")
    if (i != length(type_levels)) {
      panel <- panel + theme(axis.text.x = element_blank())
    }
    panel
  })

  p <- wrap_plots(panels, ncol = 1)
  n_frac <- n_distinct(plot_data$cell_frac)
  ggsave(
    out_file,
    p,
    width = max(16, 2.6 * n_frac),
    height = 5 * length(type_levels),
    limitsize = FALSE
  )
  saveRDS(p, sub("\\.pdf$", ".rds", out_file))
}

build_sc_plot_data <- function(files, model_name, min_n_cells_val, types = cell_types) {
  files |>
    filter(
      model == model_name,
      cov_spec == "bulk_pca",
      as.character(k) == "none",
      as.numeric(indiv_frac) == 1,
      as.numeric(count_frac) == 1,
      cell_type %in% types,
      as.numeric(min_n_cells) == min_n_cells_val
          ) |>
    summarise(file_list = list(variant_file), .by = c(cell_type, cell_frac)) |>
    qq_by_group()
}

build_pb_plot_data <- function(files) {
  files |>
    filter(
      model == "lm",
      pb_type == "logcounts",
      int_cov == "none",
      as.numeric(indiv_frac) == 1,
      as.numeric(count_frac) == 1,
      cell_type %in% cell_types,
      as.numeric(min_n_cells) < 0
          ) |>
    summarise(file_list = list(variant_file), .by = c(cell_type, cell_frac)) |>
    qq_by_group()
}

if (args[1] == "bin") {
  bin_plot_data <- map_dfr(args[-1], read_tsv, show_col_types = FALSE) |>
    filter(cell_type == "B_IN")
} else {
  model <- args[1]
  manifest <- read_tsv(args[2], show_col_types = FALSE)
  cells_per_indiv <- read_tsv(args[3], show_col_types = FALSE)
  plot_data <- if (model == "lm") {
    build_pb_plot_data(manifest)
  } else {
    build_sc_plot_data(manifest, "p_glmm_sc", -1)
  }
  n_cells_lookup <- n_cells_at_frac(sort(unique(as.numeric(plot_data$cell_frac))))
  plot_data <- plot_data |>
    mutate(cell_frac = as.numeric(cell_frac), method = model) |>
    left_join(n_cells_lookup, by = c("cell_type", "cell_frac"))
  write_tsv(plot_data, paste0("perm-cell-frac-", model, "-qq.tsv"))
  plot_perm_cell_frac(
    plot_data,
    method_lookup[[model]],
    paste0("perm-cell-frac-", model, "-plot.pdf")
  )
}

method_levels <- c("lm", "p_glmm_sc_no_spa", "p_glmm_sc")
if (args[1] == "bin") {

method_labels <- unname(method_lookup[method_levels])
bin_p <- add_frac_label(bin_plot_data) |>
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
    x = "Expected -log10(p-value)",
    y = "Observed -log10(p-value)"
  ) +
  theme_jp() +
  theme(legend.position = "none")

ggsave(
  "perm-cell-frac-B_IN-plot.pdf",
  bin_p,
  width = max(16, 2.6 * n_distinct(bin_plot_data$cell_frac)),
  height = 5 * n_distinct(bin_plot_data$method),
  limitsize = FALSE
)
saveRDS(bin_p, "perm-cell-frac-B_IN-plot.rds")
}
