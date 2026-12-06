#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(ggupset)
  library(patchwork)
  library(purrr)
})

source("/home/jp2045/quasar-sc-paper/code/plot-utils.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("Usage: plot-quasar-vs-grouped.R <sc_quasar_file>")
}

neg_log10_p <- function(p) {
  p <- pmin(pmax(p, 1e-300), 1 - 1e-300)
  -log10(p)
}

read_region_pvalues <- function(manifest, pval_col) {
  rows <- list()
  for (i in seq_len(nrow(manifest))) {
    info <- manifest[i, ]
    region <- read_tsv(info$region_file, show_col_types = FALSE)
    col <- gsub("{int_cov}", info$int_cov, pval_col, fixed = TRUE)
    if (!col %in% names(region)) {
      next
    }
    rows[[i]] <- region |>
      select(feature_id, pvalue = all_of(col)) |>
      filter(!is.na(feature_id), is.finite(pvalue), pvalue > 0, pvalue <= 1) |>
      mutate(
        cell_type = info$cell_type,
        int_cov = info$int_cov,
        data_type = if ("data_type" %in% names(info)) as.character(info$data_type) else NA_character_
      )
  }
  bind_rows(rows)
}

collapse_genes <- function(data) {
  data |>
    slice_min(pvalue, n = 1, with_ties = FALSE, by = c(cell_type, int_cov, data_type, feature_id))
}

add_bh <- function(data) {
  data |>
    mutate(
      bh = p.adjust(pvalue, method = "BH"),
      .by = c(cell_type, int_cov, data_type)
    )
}

panel_label <- function(cell_type, int_cov, data_type = NA_character_) {
  ct <- coalesce(unname(cell_type_lookup[cell_type]), cell_type)
  dt <- ifelse(is.na(data_type) | data_type == "", "counts", data_type)
  paste(ct, int_cov, dt, sep = " / ")
}

sc_data_files <- read_tsv(args[1], show_col_types = FALSE) |>
  filter(
    model == "p_glmm_sc",
    cell_frac == 1,
    indiv_frac == 1,
    int_cov != "none"
  )

if ("data_type" %in% names(sc_data_files)) {
  sc_data_files <- filter(sc_data_files, data_type %in% c("counts", "sct_counts"))
} else {
  sc_data_files$data_type <- "counts"
}
sc_data_files <- mutate(
  sc_data_files,
  data_type = ifelse(is.na(data_type) | data_type == "", "counts", data_type)
)
if ("sc_type" %in% names(sc_data_files)) {
  sc_data_files <- filter(sc_data_files, sc_type == "counts")
}
if ("count_frac" %in% names(sc_data_files)) {
  sc_data_files <- filter(sc_data_files, count_frac == 1)
}
if ("min_n_cells" %in% names(sc_data_files)) {
  sc_data_files <- filter(sc_data_files, min_n_cells < 0)
}

int_manifest <- filter(sc_data_files, k == "none")
grouped_manifest <- filter(sc_data_files, k != "none", k != "seacells")

if (nrow(int_manifest) == 0L || nrow(grouped_manifest) == 0L) {
  stop("Need both P-GLMM interaction (k == none) and grouped (k != none) runs.")
}

quasar_genes <- read_region_pvalues(int_manifest, "int_{int_cov}_acat_pvalue") |>
  mutate(data_type = ifelse(is.na(data_type) | data_type == "", "counts", data_type)) |>
  collapse_genes() |>
  add_bh()
grouped_genes <- read_region_pvalues(grouped_manifest, "group_linear_acat_pvalue") |>
  mutate(data_type = ifelse(is.na(data_type) | data_type == "", "counts", data_type)) |>
  collapse_genes() |>
  add_bh()

if (nrow(quasar_genes) == 0L) {
  stop("No int_<int_cov>_acat_pvalue values found in P-GLMM interaction region files.")
}
if (nrow(grouped_genes) == 0L) {
  stop("No group_linear_acat_pvalue values found in grouped region files.")
}

plot_data <- inner_join(
  quasar_genes |>
    select(cell_type, int_cov, data_type, feature_id, quasar_pvalue = pvalue, quasar_bh = bh),
  grouped_genes |>
    select(cell_type, int_cov, data_type, feature_id, grouped_pvalue = pvalue, grouped_bh = bh),
  by = c("cell_type", "int_cov", "data_type", "feature_id")
) |>
  mutate(
    panel = panel_label(cell_type, int_cov, data_type),
    neg_log10_quasar = neg_log10_p(quasar_pvalue),
    neg_log10_grouped = neg_log10_p(grouped_pvalue),
    call = case_when(
      quasar_bh < 0.05 & grouped_bh < 0.05 ~ "both",
      quasar_bh < 0.05 ~ "quasar",
      grouped_bh < 0.05 ~ "grouped",
      TRUE ~ "neither"
    )
  )

if (nrow(plot_data) == 0L) {
  stop("No overlapping genes between quasar and grouped analyses.")
}

model_summary <- plot_data |>
  summarise(
    n_genes = n(),
    spearman = cor(quasar_pvalue, grouped_pvalue, method = "spearman"),
    .by = panel
  ) |>
  arrange(panel) |>
  mutate(
    label = paste0(
      panel, "\n",
      format(n_genes, big.mark = ","), " genes; ",
      "Spearman rho = ", sprintf("%.3f", spearman)
    )
  )

print(model_summary |> select(panel, n_genes, spearman))

scatter_p <- plot_data |>
  left_join(select(model_summary, panel, label), by = "panel") |>
  mutate(label = factor(label, levels = model_summary$label)) |>
  ggplot(aes(x = neg_log10_quasar, y = neg_log10_grouped)) +
  geom_point(
    colour = method_col_lookup[["Single-cell P-GLMM"]],
    alpha = 0.35, size = 0.7
  ) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.3) +
  facet_wrap(vars(label)) +
  labs(
    x = expression(-log[10](quasar~eGene~pvalue)),
    y = expression(-log[10](grouped~eGene~pvalue))
  ) +
  theme_jp()

n_panels <- n_distinct(plot_data$panel)
ggsave(
  "quasar-vs-grouped-scatter-plot.pdf",
  scatter_p,
  width = max(6, 5.5 * min(n_panels, 2)),
  height = 6 * ceiling(n_panels / min(n_panels, 2)),
  limitsize = FALSE
)

b_all <- plot_data |>
  filter(cell_type == "B_all", int_cov == "pseudotime", data_type == "counts")

if (nrow(b_all) == 0L) {
  stop("No overlapping B_all / pseudotime / counts genes between quasar and grouped.")
}

write_tsv(
  b_all |>
    select(
      cell_type, int_cov, data_type, feature_id,
      quasar_pvalue, quasar_bh, grouped_pvalue, grouped_bh, call
    ),
  "quasar-vs-grouped-egenes.tsv"
)

sets <- c("quasar", "grouped")
calls <- b_all |>
  filter(call != "neither") |>
  mutate(
    methods = pmap(
      list(quasar_bh < 0.05, grouped_bh < 0.05),
      function(quasar, grouped) sets[c(quasar, grouped)]
    )
  )

if (nrow(calls) == 0L) {
  stop("No BH-significant B_all / pseudotime / counts eGenes in quasar or grouped.")
}

sizes <- tibble(
  method = factor(sets, levels = rev(sets)),
  n = c(sum(b_all$quasar_bh < 0.05), sum(b_all$grouped_bh < 0.05))
)

upset_p <- calls |>
  ggplot(aes(x = methods)) +
  geom_bar() +
  scale_x_upset(sets = sets) +
  labs(x = NULL, y = "Number of significant eGenes") +
  theme_jp()

size_p <- sizes |>
  ggplot(aes(x = n, y = method)) +
  geom_col(fill = "grey35", width = 0.6) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = "number of eGenes", y = NULL) +
  theme_jp() +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank()
  )

ggsave(
  "quasar-vs-grouped-upset-plot.pdf",
  size_p + upset_p + plot_layout(widths = c(1.2, 3)),
  width = 8,
  height = 5
)
