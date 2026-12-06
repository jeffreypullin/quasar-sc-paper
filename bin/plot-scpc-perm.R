#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(purrr)
  library(tidyr)
  library(ggplot2)
  library(data.table)
})

source("/home/jp2045/quasar-sc-paper/code/plot-utils.R")

args <- commandArgs(trailingOnly = TRUE)
manifest <- read_tsv(args[[1]], show_col_types = FALSE)

term_label <- function(term) {
  if (term == "all") {
    return("Any scPC (ACAT)")
  }
  if (grepl("^scpc_([0-9]+)$", term)) {
    return(paste0("scPC ", sub("^scpc_", "", term)))
  }
  term
}

qq_bins <- function(pvalue) {
  pvalue <- pvalue[is.finite(pvalue) & pvalue > 0 & pvalue <= 1]
  n <- length(pvalue)
  if (n == 0L) {
    return(tibble(
      log_x_bin_mid = double(),
      log_y_pvalue = double(),
      log_lower_ci = double(),
      log_upper_ci = double()
    ))
  }
  m <- (1:n) / (n + 1)
  c <- abs(qnorm(0.05 / 2))
  v <- (1:n) * (n - (1:n) + 1) / (n + 1)^2 / (n + 2)
  s <- sqrt(v)
  log_x_pvalue <- -log10(m)
  x_bin <- cut(
    log_x_pvalue,
    breaks = seq(0, 6, by = 0.1),
    include.lowest = TRUE
  )
  log10_pos <- function(x) {
    ifelse(x > 0, -log10(x), NA_real_)
  }
  tibble(
    x_bin = x_bin,
    y_pvalue = sort(pvalue),
    lower_ci = m - c * s,
    upper_ci = m + c * s
  ) |>
    summarise(
      log_y_pvalue = log10_pos(mean(y_pvalue)),
      log_lower_ci = log10_pos(mean(lower_ci)),
      log_upper_ci = log10_pos(mean(upper_ci)),
      .by = x_bin
    ) |>
    mutate(log_x_bin_mid = seq(0.05, 5.95, by = 0.1)[as.numeric(x_bin)])
}

read_perm_pvalues <- function(path, null) {
  hdr <- names(fread(path, nrows = 0L))
  pat <- if (null == "genotype") {
    "^snp_x_(scpc_[1-5]|all_acat)_pvalue$"
  } else {
    "^snp_x_(scpc_[1-5]_perm|all_acat)_pvalue$"
  }
  cols <- grep(pat, hdr, value = TRUE)
  if (length(cols) == 0L) {
    return(tibble(term = character(), pvalue = double()))
  }
  fread(path, select = cols) |>
    pivot_longer(everything(), names_to = "column", values_to = "pvalue") |>
    mutate(
      term = sub(
        "_acat$", "",
        sub("_perm$", "", sub("_pvalue$", "", sub("^snp_x_", "", column)))
      )
    ) |>
    select(term, pvalue)
}

term_levels <- c(paste0("scpc_", 1:5), "all")
label_levels <- vapply(term_levels, term_label, character(1))
null_levels <- c("genotype", "covariate")
null_labels <- c(genotype = "Permuted genotypes", covariate = "Permuted scPCs")

plot_data <- if (nrow(manifest) == 0L) {
  tibble(
    null = factor(character(), levels = null_levels, labels = null_labels),
    term_label = factor(character(), levels = label_levels),
    log_x_bin_mid = double(),
    log_y_pvalue = double(),
    log_lower_ci = double(),
    log_upper_ci = double()
  )
} else {
  manifest |>
    mutate(pvalues = map2(variant_file, null, read_perm_pvalues)) |>
    select(null, pvalues) |>
    unnest(pvalues) |>
    summarise(qq = list(qq_bins(pvalue)), .by = c(null, term)) |>
    unnest(qq) |>
    mutate(
      term_label = factor(vapply(term, term_label, character(1)), levels = label_levels),
      null = factor(null, levels = null_levels, labels = null_labels)
    ) |>
    arrange(null, term_label, log_x_bin_mid)
}

p <- plot_data |>
  ggplot(aes(
    log_x_bin_mid, log_y_pvalue,
    ymin = log_lower_ci, ymax = log_upper_ci
  )) +
  geom_ribbon(fill = "#4477AA", alpha = 0.15) +
  geom_point(colour = "#4477AA", size = 1.2) +
  geom_abline(linetype = "dashed") +
  facet_grid(null ~ term_label, drop = FALSE) +
  labs(
    x = "Expected -log10(p-value)",
    y = "Observed -log10(p-value)"
  ) +
  theme_jp()

ggsave("scpc-perm-qq.pdf", p, width = 14, height = 6)
