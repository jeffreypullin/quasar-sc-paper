#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(purrr)
  library(ggplot2)
  library(ggupset)
  library(patchwork)
})

source("/home/jp2045/quasar-sc-paper/code/plot-utils.R")

pp4_thresh <- 0.8
method_sets <- c("lm", "p_glmm_sc")
method_labels <- c(
  lm = unname(method_lookup[["lm"]]),
  p_glmm_sc = unname(method_lookup[["p_glmm_sc"]])
)
cat_levels <- c("both", "p_glmm_sc only", "lm only")
cat_labels <- c(
  "both" = "Both methods",
  "p_glmm_sc only" = paste(method_labels[["p_glmm_sc"]], "only"),
  "lm only" = paste(method_labels[["lm"]], "only")
)
cat_cols <- c(
  "both" = "#5E4FA2",
  "p_glmm_sc only" = unname(method_col_lookup[["Single-cell P-GLMM"]]),
  "lm only" = unname(method_col_lookup[["Pseudobulk LM"]])
)
args <- commandArgs(trailingOnly = TRUE)
results <- map(args, \(p) {
  read_tsv(p, col_types = cols(.default = col_character()), show_col_types = FALSE)
}) |>
  bind_rows() |>
  mutate(PP.H4.abf = as.double(PP.H4.abf)) |>
  filter(!is.na(PP.H4.abf))

if (nrow(results) > 0L) {
  results <- results |>
    slice_max(PP.H4.abf, n = 1, with_ties = FALSE,
              by = c(phenocode, cell_type, feature_id, method))
}
write_tsv(results, "coloc-results.tsv")

wide <- results |>
  mutate(
    coloc = PP.H4.abf >= pp4_thresh,
    method = factor(method, levels = method_sets)
  ) |>
  select(phenocode, cell_type, feature_id, method, coloc) |>
  pivot_wider(names_from = method, values_from = coloc,
              values_fill = FALSE, names_expand = TRUE)
if (!"lm" %in% names(wide)) wide$lm <- FALSE
if (!"p_glmm_sc" %in% names(wide)) wide$p_glmm_sc <- FALSE
wide <- wide |>
  mutate(category = case_when(
    lm & p_glmm_sc ~ "both",
    p_glmm_sc & !lm ~ "p_glmm_sc only",
    lm & !p_glmm_sc ~ "lm only",
    TRUE ~ "neither"
  ))

sig <- wide |> filter(category != "neither")

summary_tbl <- bind_rows(
  sig |> count(category, name = "n_loci") |>
    complete(category = cat_levels, fill = list(n_loci = 0L)) |>
    mutate(level = "overall", phenocode = NA_character_, cell_type = NA_character_),
  sig |> count(phenocode, category, name = "n_loci") |>
    complete(phenocode, category = cat_levels, fill = list(n_loci = 0L)) |>
    mutate(level = "phenocode", cell_type = NA_character_),
  sig |> count(cell_type, category, name = "n_loci") |>
    complete(cell_type, category = cat_levels, fill = list(n_loci = 0L)) |>
    mutate(level = "cell_type", phenocode = NA_character_)
) |>
  select(level, phenocode, cell_type, category, n_loci)

write_tsv(summary_tbl, "coloc-summary.tsv")

overall <- summary_tbl |>
  filter(level == "overall") |>
  mutate(
    cat_key = factor(category, levels = cat_levels),
    category = factor(
      unname(cat_labels[category]),
      levels = unname(cat_labels[cat_levels])
    )
  )

ggplot(overall, aes(category, n_loci, fill = cat_key)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = n_loci), vjust = -0.3, size = 5) +
  scale_fill_manual(values = cat_cols, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  theme_jp() +
  theme(axis.text.x = element_text(size = 13)) +
  labs(
    title = "FinnGen × OneK1K eQTL coloc",
    subtitle = sprintf("PP4 >= %.1f", pp4_thresh),
    x = NULL,
    y = "Number of loci"
  )
ggsave("coloc-summary.pdf", width = 10, height = 6)

upset_df <- sig |>
  mutate(
    methods = map2(lm, p_glmm_sc, \(has_lm, has_sc) {
      unname(method_labels[c(has_lm, has_sc)])
    })
  )

upset_p <- upset_df |>
  ggplot(aes(x = methods)) +
  geom_bar(width = 0.6, fill = "#9E9E9E") +
  geom_text(stat = "count", aes(label = after_stat(count)), vjust = -0.3, size = 4) +
  scale_x_upset(sets = unname(method_labels[method_sets])) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  theme_jp() +
  theme_combmatrix(
    combmatrix.label.text = element_text(size = 11, color = "#222222"),
    combmatrix.panel.point.size = 3.5,
    combmatrix.panel.line.size = 1.2
  ) +
  labs(x = NULL, y = "Number of loci")

ggsave("coloc-upset-plot.pdf", upset_p, width = 8, height = 5)
# Grob, not the ggplot. Figure 3 is drawn with an older ggplot2 that cannot
# read the S7 plot objects this environment produces.
saveRDS(ggplotGrob(upset_p), "coloc-upset-plot.rds")

trait_labels <- c(
  "E4_GRAVES_STRICT" = "Graves disease",
  "G6_MS" = "Multiple sclerosis",
  "K11_COELIAC" = "Coeliac disease",
  "K11_IBD_STRICT" = "Inflammatory bowel disease",
  "K11_UC_STRICT2" = "Ulcerative colitis",
  "L12_PSORIASIS" = "Psoriasis",
  "M13_ANKYLOSPON" = "Ankylosing spondylitis",
  "M13_RHEUMA" = "Rheumatoid arthritis",
  "M13_SJOGREN" = "Sjogren syndrome",
  "T1D_WIDE" = "Type 1 diabetes"
)
onek1k_cell_types <- c(
  "CD4_NC", "CD4_ET", "CD4_SOX4", "CD8_ET", "CD8_NC", "CD8_S100B",
  "NK", "NK_R", "Plasma", "B_Mem", "B_IN", "Mono_C", "Mono_NC", "DC"
)

parse_coloc_name <- function(path) {
  bits <- strsplit(sub("-coloc\\.tsv$", "", basename(path)), "-", fixed = TRUE)[[1]]
  if (length(bits) < 3L || !bits[[1]] %in% method_sets) {
    return(tibble(
      method = character(), cell_type = character(), phenocode = character()
    ))
  }
  tibble(
    method = bits[[1]],
    cell_type = paste(bits[-c(1L, length(bits))], collapse = "-"),
    phenocode = bits[[length(bits)]]
  )
}

counts <- results |>
  filter(method %in% method_sets) |>
  mutate(coloc = PP.H4.abf >= pp4_thresh) |>
  summarise(n_coloc = sum(coloc), .by = c(phenocode, cell_type, method))

heatmap_df <- bind_rows(
  bind_rows(map(args, parse_coloc_name)),
  counts |> select(phenocode, cell_type, method)
) |>
  distinct() |>
  left_join(counts, by = c("phenocode", "cell_type", "method")) |>
  mutate(n_coloc = replace_na(n_coloc, 0L))

trait_keys <- c(
  intersect(names(trait_labels), unique(heatmap_df$phenocode)),
  setdiff(unique(heatmap_df$phenocode), names(trait_labels))
)
trait_levels <- rev(if_else(
  trait_keys %in% names(trait_labels),
  unname(trait_labels[trait_keys]),
  trait_keys
))
ct_keys <- c(
  intersect(onek1k_cell_types, unique(heatmap_df$cell_type)),
  setdiff(unique(heatmap_df$cell_type), onek1k_cell_types)
)
ct_levels <- if_else(
  ct_keys %in% names(cell_type_lookup),
  unname(cell_type_lookup[ct_keys]),
  ct_keys
)

heatmap_df <- heatmap_df |>
  mutate(
    trait = if_else(
      phenocode %in% names(trait_labels),
      unname(trait_labels[phenocode]),
      phenocode
    ),
    trait = factor(trait, levels = trait_levels),
    cell_type = if_else(
      cell_type %in% names(cell_type_lookup),
      unname(cell_type_lookup[cell_type]),
      cell_type
    ),
    cell_type = factor(cell_type, levels = ct_levels),
    method = factor(
      unname(method_labels[method]),
      levels = unname(method_labels[method_sets])
    )
  )

heatmap_p <- ggplot(heatmap_df, aes(cell_type, trait, fill = n_coloc)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = n_coloc), size = 3.2, colour = "#222222") +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  scale_fill_gradient(low = "#F1F5F9", high = "#0B6E4F") +
  facet_wrap(~method, nrow = 1) +
  labs(
    title = "Colocalisations by cell type and trait",
    subtitle = sprintf("PP4 >= %.1f", pp4_thresh),
    x = NULL,
    y = NULL,
    fill = "Colocs"
  ) +
  theme_jp() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
    axis.text.y = element_text(size = 12),
    strip.text = element_text(size = 14),
    legend.position = "right",
    legend.title = element_text(family = "Helvetica", size = 14, colour = "#222222")
  )

ggsave("coloc-celltype-trait-heatmap.pdf", heatmap_p, width = 16, height = 7)

coloc_overall <- wrap_elements(full = upset_p) /
  wrap_elements(full = heatmap_p + labs(title = NULL, subtitle = NULL)) +
  plot_layout(heights = c(1, 1.4)) +
  plot_annotation(tag_levels = "a")

ggsave("coloc-overall.pdf", coloc_overall, width = 16, height = 12)
