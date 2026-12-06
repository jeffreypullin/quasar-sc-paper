#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)

perm <- readRDS(args[1])
power <- readRDS(args[2])

n_frac <- nlevels(perm$data$n_label)
n_methods <- nlevels(perm$data$method_label)

figure <- wrap_plots(
  perm,
  power,
  ncol = 1,
  heights = c(2.2 * n_methods, 2.2)
) +
  plot_annotation(tag_levels = "a")

ggsave(
  "donor-figure.pdf",
  figure,
  width = max(8, 2.2 * n_frac),
  height = 2.2 * n_methods + 3,
  limitsize = FALSE
)
