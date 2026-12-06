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

gene_map <- read_tsv(args[[2]], show_col_types = FALSE) |>
  distinct(feature_id, gene_symbol)

sc_data_files <- read_tsv(args[[1]], show_col_types = FALSE) |>
  filter(
    int_cov == "scpc_all",
    model == "p_glmm_sc",
    data_type == "counts",
    k == "none",
    cell_frac == 1,
    indiv_frac == 1,
    count_frac == 1,
    min_n_cells < 0
  )

if ("ablate" %in% names(sc_data_files)) {
  sc_data_files <- filter(sc_data_files, ablate == "none")
}

term_label <- function(term) {
  if (term == "all") {
    return("Any scPC (ACAT)")
  }
  if (grepl("^scpc_([0-9]+)$", term)) {
    return(paste0("scPC ", sub("^scpc_", "", term)))
  }
  term
}

empty_egenes <- tibble(
  cell_type = character(),
  term = character(),
  term_label = character(),
  feature_id = character(),
  gene_symbol = character(),
  int_acat_pvalue = double(),
  int_acat_bh = double()
)

region_genes <- if (nrow(sc_data_files) == 0L) {
  empty_egenes
} else {
  sc_data_files |>
    mutate(
      gene_tbl = map(region_file, function(path) {
        dt <- fread(path, showProgress = FALSE)
        acat_cols <- grep("^int_.*_acat_pvalue$", names(dt), value = TRUE)
        if (length(acat_cols) == 0L) {
          return(tibble(term = character(), feature_id = character(),
                        int_acat_pvalue = double()))
        }
        map_dfr(acat_cols, function(col) {
          term <- sub("_acat_pvalue$", "", sub("^int_", "", col)) |>
            to_snake()
          tibble(
            term = term,
            feature_id = as.character(dt$feature_id),
            int_acat_pvalue = as.numeric(dt[[col]])
          )
        })
      })
    ) |>
    select(cell_type, gene_tbl) |>
    unnest(gene_tbl) |>
    filter(!is.na(feature_id), feature_id != "", !is.na(int_acat_pvalue))
}

egenes <- if (nrow(region_genes) == 0L) {
  empty_egenes
} else {
  region_genes |>
    group_by(cell_type, term, feature_id) |>
    slice_min(int_acat_pvalue, n = 1, with_ties = FALSE) |>
    ungroup() |>
    mutate(
      int_acat_bh = p.adjust(int_acat_pvalue, method = "BH"),
      .by = c(cell_type, term)
    ) |>
    filter(int_acat_bh < 0.05) |>
    left_join(gene_map, by = "feature_id") |>
    mutate(term_label = vapply(term, term_label, character(1))) |>
    arrange(cell_type, term, int_acat_bh) |>
    select(cell_type, term, term_label, feature_id, gene_symbol, int_acat_pvalue, int_acat_bh)
}

write_tsv(egenes, "scpc-int-egenes.tsv")

term_levels <- c(paste0("scpc_", 1:5), "all")
label_levels <- vapply(term_levels, term_label, character(1))

counts <- tibble(term = term_levels, term_label = label_levels) |>
  left_join(
    egenes |>
      count(term, term_label, name = "n_egenes"),
    by = c("term", "term_label")
  ) |>
  mutate(
    n_egenes = replace_na(n_egenes, 0L),
    term_label = factor(term_label, levels = label_levels)
  )

p <- counts |>
  ggplot(aes(x = term_label, y = n_egenes)) +
  geom_col(fill = "#4477AA", width = 0.7) +
  geom_text(aes(label = n_egenes), vjust = -0.3, size = 5) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(
    title = "B_all scPC interaction eGenes",
    subtitle = "BH < 0.05 on cis ACAT p-values; Single-cell P-GLMM",
    x = NULL,
    y = "Number of eGenes"
  ) +
  theme_jp()

ggsave("scpc-int-egenes-plot.pdf", p, width = 8, height = 5)
