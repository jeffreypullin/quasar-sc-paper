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
if (length(args) < 2L) {
  stop("Usage: plot-quasar-vs-castie.R <sc_quasar_file> <castie_file>")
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

read_castie_pvalues <- function(manifest) {
  rows <- list()
  for (i in seq_len(nrow(manifest))) {
    info <- manifest[i, ]
    if (is.na(info$region_file) || identical(as.character(info$region_file), "NA")) {
      next
    }
    region <- read_tsv(info$region_file, show_col_types = FALSE)
    if ("int_acat_pvalue" %in% names(region) && "feature_id" %in% names(region)) {
      out <- region |>
        transmute(
          feature_id = as.character(feature_id),
          pvalue = as.numeric(int_acat_pvalue)
        )
    } else if (all(c("Gene", "pval_column", "ACAT_p") %in% names(region))) {
      out <- region |>
        filter(as.character(pval_column) == as.character(info$int_cov)) |>
        transmute(
          feature_id = as.character(Gene),
          pvalue = as.numeric(ACAT_p)
        )
    } else {
      next
    }
    rows[[i]] <- out |>
      filter(!is.na(feature_id), feature_id != "", is.finite(pvalue), pvalue > 0, pvalue <= 1) |>
      mutate(
        cell_type = info$cell_type,
        int_cov = info$int_cov,
        data_type = if ("data_type" %in% names(info)) as.character(info$data_type) else "counts"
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

sc_data_files <- read_tsv(args[1], show_col_types = FALSE) |>
  filter(
    model == "p_glmm_sc",
    k == "none",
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

castie_manifest <- read_tsv(args[2], show_col_types = FALSE)
if (!"data_type" %in% names(castie_manifest)) {
  castie_manifest$data_type <- "counts"
}
castie_manifest <- mutate(
  castie_manifest,
  data_type = ifelse(is.na(data_type) | data_type == "", "counts", data_type)
)

if (nrow(sc_data_files) == 0L) {
  stop("No P-GLMM interaction (k == none) runs found.")
}

quasar_genes <- read_region_pvalues(sc_data_files, "int_{int_cov}_acat_pvalue") |>
  mutate(data_type = ifelse(is.na(data_type) | data_type == "", "counts", data_type)) |>
  collapse_genes() |>
  add_bh()
castie_genes <- read_castie_pvalues(castie_manifest) |>
  mutate(data_type = ifelse(is.na(data_type) | data_type == "", "counts", data_type)) |>
  collapse_genes() |>
  add_bh()

if (nrow(quasar_genes) == 0L) {
  stop("No int_<int_cov>_acat_pvalue values found in P-GLMM interaction region files.")
}
if (nrow(castie_genes) == 0L) {
  stop("No CASTIE interaction eGene p-values found.")
}

quasar_castie <- inner_join(
  quasar_genes |>
    filter(cell_type == "B_all", int_cov == "pseudotime", data_type == "counts") |>
    select(feature_id, quasar_pvalue = pvalue, quasar_bh = bh),
  castie_genes |>
    filter(cell_type == "B_all", int_cov == "pseudotime", data_type == "counts") |>
    select(feature_id, castie_pvalue = pvalue, castie_bh = bh),
  by = "feature_id"
) |>
  mutate(
    cell_type = "B_all",
    int_cov = "pseudotime",
    data_type = "counts",
    neg_log10_quasar = neg_log10_p(quasar_pvalue),
    neg_log10_castie = neg_log10_p(castie_pvalue),
    call = case_when(
      quasar_bh < 0.05 & castie_bh < 0.05 ~ "both",
      quasar_bh < 0.05 ~ "quasar",
      castie_bh < 0.05 ~ "CASTIE",
      TRUE ~ "neither"
    )
  )

if (nrow(quasar_castie) == 0L) {
  stop("No overlapping B_all / pseudotime / counts genes between quasar and CASTIE.")
}

write_tsv(quasar_castie, "quasar-vs-castie-egenes.tsv")

summary <- quasar_castie |>
  summarise(
    n_genes = n(),
    spearman = cor(quasar_pvalue, castie_pvalue, method = "spearman"),
    n_quasar = sum(quasar_bh < 0.05),
    n_castie = sum(castie_bh < 0.05),
    n_both = sum(call == "both")
  )
print(summary)

call_cols <- c(
  "neither" = "#BFBFBF",
  "quasar" = unname(method_col_lookup[["Single-cell P-GLMM"]]),
  "CASTIE" = unname(method_col_lookup[["CASTIE"]]),
  "both" = "#222222"
)

scatter_p <- quasar_castie |>
  mutate(call = factor(call, levels = names(call_cols))) |>
  arrange(call) |>
  ggplot(aes(neg_log10_quasar, neg_log10_castie, colour = call)) +
  geom_point(alpha = 0.5, size = 0.8) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.3) +
  scale_colour_manual(values = call_cols, breaks = c("quasar", "CASTIE", "both")) +
  labs(
    title = "B cell pseudotime eGenes",
    subtitle = sprintf(
      "%s genes; Spearman rho = %.3f; %d quasar, %d CASTIE, %d both (BH < 0.05)",
      format(summary$n_genes, big.mark = ","),
      summary$spearman,
      summary$n_quasar,
      summary$n_castie,
      summary$n_both
    ),
    x = expression(-log[10](quasar~eGene~pvalue)),
    y = expression(-log[10](CASTIE~eGene~pvalue))
  ) +
  theme_jp()

ggsave(
  "quasar-vs-castie-scatter-plot.pdf",
  scatter_p,
  width = 7,
  height = 6
)

sets <- c("quasar", "CASTIE")
calls <- quasar_castie |>
  filter(call != "neither") |>
  mutate(
    methods = pmap(
      list(quasar_bh < 0.05, castie_bh < 0.05),
      function(quasar, castie) sets[c(quasar, castie)]
    )
  )

if (nrow(calls) == 0L) {
  stop("No BH-significant B_all / pseudotime / counts eGenes in quasar or CASTIE.")
}

sizes <- tibble(
  method = factor(sets, levels = rev(sets)),
  n = c(summary$n_quasar, summary$n_castie)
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

combined_p <- size_p + upset_p + plot_layout(widths = c(1.2, 3))

ggsave(
  "quasar-vs-castie-upset-plot.pdf",
  combined_p,
  width = 8,
  height = 5
)
saveRDS(combined_p, "quasar-vs-castie-upset-plot.rds")
