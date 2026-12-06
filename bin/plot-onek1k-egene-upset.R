#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
  library(tidyr)
  library(ggplot2)
  library(ggupset)
})

source("/home/jp2045/quasar-sc-paper/code/plot-utils.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("Usage: plot-onek1k-egene-upset.R <pb_quasar_file> <sc_quasar_file>")
}

pb_data_files <- read_tsv(args[1], show_col_types = FALSE)
sc_data_files <- read_tsv(args[2], show_col_types = FALSE)

onek1k_cell_types <- c(
  "CD4_NC", "CD4_ET", "CD4_SOX4", "CD8_ET", "CD8_NC", "CD8_S100B",
  "NK", "NK_R", "Plasma", "B_Mem", "B_IN", "Mono_C", "Mono_NC", "DC"
)
cell_type_levels <- unname(cell_type_lookup[onek1k_cell_types])

method_keys <- c("lm", "nb_glm", "p_glmm_sc")
method_levels <- unname(method_lookup[method_keys])

is_full_onek1k <- function(data) {
  data |>
    filter(
      dataset == "onek1k",
      cell_type %in% onek1k_cell_types,
      as.numeric(cell_frac) == 1,
      as.numeric(indiv_frac) == 1,
      as.numeric(min_n_cells) < 0,
      as.numeric(count_frac) == 1,
      int_cov == "none"
    )
}

pb_manifest <- pb_data_files |>
  is_full_onek1k() |>
  filter(
    (model == "lm" & pb_type == "logcounts") |
      (model == "nb_glm" & pb_type == "counts")
  )

sc_manifest <- sc_data_files |>
  is_full_onek1k() |>
  filter(
    model == "p_glmm_sc",
    data_type == "counts",
    cov_spec == "bulk_pca",
    as.character(k) == "none",
    coalesce(as.character(ablate), "none") %in% c("none", "")
  )

for (model_name in c("lm", "nb_glm")) {
  missing <- setdiff(
    onek1k_cell_types,
    unique(pb_manifest$cell_type[pb_manifest$model == model_name])
  )
  if (length(missing) > 0L) {
    stop("Missing full-data ", model_name, " region files for: ", paste(missing, collapse = ", "))
  }
}
missing_sc <- setdiff(onek1k_cell_types, unique(sc_manifest$cell_type))
if (length(missing_sc) > 0L) {
  stop("Missing full-data p_glmm_sc region files for: ", paste(missing_sc, collapse = ", "))
}

read_sig_egenes <- function(manifest, method) {
  manifest |>
    distinct(cell_type, region_file) |>
    mutate(gene_tbl = map(region_file, \(path) {
      read_tsv(path, show_col_types = FALSE) |>
        select(feature_id, pvalue)
    })) |>
    select(-region_file) |>
    unnest(gene_tbl) |>
    filter(!is.na(feature_id), is.finite(pvalue), pvalue > 0, pvalue <= 1) |>
    mutate(
      bh = p.adjust(pvalue, method = "BH"),
      .by = cell_type
    ) |>
    filter(bh < 0.05) |>
    distinct(cell_type, feature_id) |>
    mutate(method = method)
}

lm_egenes <- read_sig_egenes(pb_manifest |> filter(model == "lm"), "lm")
nb_egenes <- read_sig_egenes(pb_manifest |> filter(model == "nb_glm"), "nb_glm")
sc_egenes <- read_sig_egenes(sc_manifest, "p_glmm_sc")

sig_egenes <- bind_rows(lm_egenes, nb_egenes, sc_egenes) |>
  mutate(
    method_label = factor(unname(method_lookup[method]), levels = method_levels),
    cell_type_label = factor(
      unname(cell_type_lookup[cell_type]),
      levels = cell_type_levels
    )
  )

upset_df <- sig_egenes |>
  distinct(cell_type_label, method_label, feature_id) |>
  summarise(
    methods = list(as.character(sort(unique(method_label)))),
    .by = c(cell_type_label, feature_id)
  )

upset_p <- upset_df |>
  ggplot(aes(x = methods)) +
  geom_bar(width = 0.7, fill = "#333333") +
  scale_x_upset(sets = method_levels) +
  facet_wrap(~cell_type_label, scales = "free_y", ncol = 4) +
  labs(x = NULL, y = "Number of eGenes") +
  theme_jp() +
  theme(strip.text = element_text(size = 11)) +
  theme_combmatrix(
    combmatrix.label.text = element_text(size = 8, color = "#222222"),
    combmatrix.panel.point.size = 2,
    combmatrix.panel.line.size = 0.7
  )

ggsave(
  "onek1k-egene-lm-nb_glm-p_glmm_sc-upset-plot.pdf",
  upset_p,
  width = 16,
  height = 14,
  limitsize = FALSE
)

recovery <- full_join(
  lm_egenes |> distinct(cell_type, feature_id) |> mutate(lm = TRUE),
  sc_egenes |> distinct(cell_type, feature_id) |> mutate(p_glmm_sc = TRUE),
  by = c("cell_type", "feature_id")
) |>
  mutate(
    lm = coalesce(lm, FALSE),
    p_glmm_sc = coalesce(p_glmm_sc, FALSE)
  )

per_cell <- recovery |>
  summarise(
    n_lm = sum(lm),
    n_p_glmm_sc = sum(p_glmm_sc),
    n_lm_recovered_by_p_glmm_sc = sum(lm & p_glmm_sc),
    .by = cell_type
  ) |>
  mutate(
    prop_lm_recovered_by_p_glmm_sc = if_else(
      n_lm > 0,
      n_lm_recovered_by_p_glmm_sc / n_lm,
      NA_real_
    ),
    cell_type_label = factor(
      unname(cell_type_lookup[cell_type]),
      levels = cell_type_levels
    )
  ) |>
  arrange(cell_type_label) |>
  select(
    cell_type,
    cell_type_label,
    n_lm,
    n_p_glmm_sc,
    n_lm_recovered_by_p_glmm_sc,
    prop_lm_recovered_by_p_glmm_sc
  )

overall <- per_cell |>
  summarise(
    cell_type = "Overall",
    cell_type_label = "Overall",
    across(
      c(n_lm, n_p_glmm_sc, n_lm_recovered_by_p_glmm_sc),
      \(x) sum(x, na.rm = TRUE)
    )
  ) |>
  mutate(
    prop_lm_recovered_by_p_glmm_sc = if_else(
      n_lm > 0,
      n_lm_recovered_by_p_glmm_sc / n_lm,
      NA_real_
    )
  )

bind_rows(per_cell, overall) |>
  write_tsv("onek1k-lm-egenes-recovered-by-p_glmm_sc.tsv")
