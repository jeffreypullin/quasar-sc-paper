#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(ggplot2)
})

source("/home/jp2045/quasar-sc-paper/code/plot-utils.R")

qq_data <- map(commandArgs(trailingOnly = TRUE), \(f) {
  x <- readRDS(f)
  if (!"analysis" %in% names(x$int)) {
    x$int$analysis <- "GxC"
  }
  if (!"analysis" %in% names(x$main)) {
    x$main$analysis <- "GxC"
  }
  x
})

plot_qq <- function(data) {
  data |>
    mutate(
      perm = recode(perm, Global = "Genotype", `Within-sample` = "Within-donor"),
      perm = factor(perm, levels = c("Genotype", "Interaction", "Within-donor"))
    ) |>
    ggplot(aes(log_x_bin_mid, log_y_pvalue,
               ymin = log_lower_ci, ymax = log_upper_ci)) +
    geom_point(alpha = 0.8, colour = "#0072B2") +
    geom_abline(linetype = "dashed") +
    geom_ribbon(linetype = 2, alpha = 0.1, colour = NA, fill = "#0072B2") +
    facet_wrap(
      vars(perm),
      nrow = 1,
      labeller = labeller(perm = \(x) paste(x, "permutation"))
    ) +
    labs(
      x = "Expected -log10(p-value)",
      y = "Observed -log10(p-value)"
    ) +
    theme_jp() +
    theme(legend.position = "none")
}

save_qq <- function(data, pdf, rds = NULL) {
  p <- plot_qq(data)
  ggsave(pdf, p, width = 12, height = 4.5)
  if (!is.null(rds)) {
    saveRDS(p, rds)
  }
}

int_data <- map_dfr(qq_data, "int") |>
  mutate(analysis = as.character(analysis))
main_data <- map_dfr(qq_data, "main") |>
  mutate(analysis = as.character(analysis))

save_qq(
  filter(int_data, analysis == "GxC"),
  "perm-sc-all-int-plot.pdf",
  "perm-sc-all-int-plot.rds"
)
save_qq(
  filter(main_data, analysis == "GxC"),
  "perm-sc-all-main-plot.pdf"
)
