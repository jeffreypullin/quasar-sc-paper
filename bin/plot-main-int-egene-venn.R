#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)

full_data <- function(data) {
  data |>
    filter(
      dataset == "onek1k",
      cell_type == "B_all",
      model == "p_glmm_sc",
      data_type == "counts",
      as.character(k) == "none",
      cell_frac == 1,
      indiv_frac == 1,
      count_frac == 1,
      min_n_cells < 0,
      ablate %in% c("none", "")
    )
}

gene_bh <- function(files, pvalue_col) {
  genes <- files |>
    distinct(region_file) |>
    pull(region_file) |>
    lapply(function(path) {
      read_tsv(path, show_col_types = FALSE) |>
        select(feature_id, pvalue = all_of(pvalue_col))
    }) |>
    bind_rows() |>
    filter(!is.na(feature_id), is.finite(pvalue), pvalue > 0, pvalue <= 1) |>
    slice_min(pvalue, n = 1, with_ties = FALSE, by = feature_id) |>
    mutate(bh = p.adjust(pvalue, method = "BH")) |>
    filter(bh < 0.05)
  genes$feature_id
}

circle <- function(x0, y0, r, n = 240) {
  theta <- seq(0, 2 * pi, length.out = n)
  tibble(x = x0 + r * cos(theta), y = y0 + r * sin(theta))
}

manifest <- read_tsv(args[1], show_col_types = FALSE)
if (!"ablate" %in% names(manifest)) {
  manifest$ablate <- "none"
}

main_files <- manifest |>
  full_data() |>
  filter(int_cov == "none", cov_spec == "bulk_pca")
int_files <- manifest |>
  full_data() |>
  filter(int_cov == "pseudotime")

if (nrow(main_files) == 0L) {
  stop("No B cell single-cell P-GLMM main-effect region files.")
}
if (nrow(int_files) == 0L) {
  stop("No B cell single-cell P-GLMM pseudotime interaction region files.")
}

main_genes <- gene_bh(main_files, "pvalue")
int_genes <- gene_bh(int_files, "int_pseudotime_acat_pvalue")

n_main_only <- length(setdiff(main_genes, int_genes))
n_both <- length(intersect(main_genes, int_genes))
n_int_only <- length(setdiff(int_genes, main_genes))

main_col <- "#4477AA"
int_col <- "#EE6677"
r <- 1.15

p <- ggplot() +
  geom_polygon(
    data = circle(-0.62, 0, r),
    aes(x, y),
    fill = main_col,
    colour = NA,
    alpha = 0.55
  ) +
  geom_polygon(
    data = circle(0.62, 0, r),
    aes(x, y),
    fill = int_col,
    colour = NA,
    alpha = 0.55
  ) +
  annotate("text", x = -1.25, y = 0, label = n_main_only, size = 6, family = "Helvetica") +
  annotate("text", x = 0, y = 0, label = n_both, size = 6, family = "Helvetica") +
  annotate("text", x = 1.25, y = 0, label = n_int_only, size = 6, family = "Helvetica") +
  annotate("text", x = -0.85, y = 1.55, label = "Main effect", size = 5, family = "Helvetica") +
  annotate("text", x = 0.85, y = 1.55, label = "Context-dependent", size = 5, family = "Helvetica") +
  coord_fixed(xlim = c(-2.2, 2.2), ylim = c(-1.6, 1.9), clip = "off") +
  theme_void() +
  theme(plot.margin = margin(8, 8, 8, 8))

ggsave("main-int-egene-venn.pdf", p, width = 6, height = 5)
saveRDS(p, "main-int-egene-venn.rds")
