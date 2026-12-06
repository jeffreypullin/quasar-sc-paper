#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)

discovery <- readRDS(args[1])
perm <- readRDS(args[2])
forest <- readRDS(args[3])

figure <- wrap_plots(
  perm,
  discovery,
  forest,
  ncol = 1,
  heights = c(1, 1, 1.3)
) +
  plot_annotation(tag_levels = "a")

ggsave("trans-overall-plot.pdf", figure, width = 10, height = 12)
