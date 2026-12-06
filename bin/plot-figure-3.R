#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)

power <- readRDS(args[1])
concordance <- readRDS(args[2])
irf5 <- readRDS(args[3])
locus <- readRDS(args[4])

figure <- wrap_plots(
  concordance,
  wrap_elements(full = power),
  wrap_elements(full = irf5),
  wrap_elements(full = locus),
  design = "AA\nBB\nCD",
  heights = c(4.5, 8, 9)
) +
  plot_annotation(tag_levels = "a")

ggsave(
  "figure-3.pdf",
  figure,
  width = 16,
  height = 22.5,
  limitsize = FALSE
)
