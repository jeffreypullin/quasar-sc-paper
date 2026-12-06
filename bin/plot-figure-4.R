#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)

bin <- readRDS(args[1]) +
  labs(title = NULL) +
  theme(
    axis.title = element_text(size = 22),
    axis.text = element_text(size = 18),
    strip.text = element_text(size = 18)
  )

n_frac <- nlevels(bin$data$frac_label)
n_method <- nlevels(bin$data$method)

ggsave(
  "figure-4.pdf",
  bin,
  width = max(12, 2.0 * n_frac),
  height = 3.8 * n_method,
  limitsize = FALSE
)
