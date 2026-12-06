#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(forcats)
  library(stringr)
  library(patchwork)
})

source("/home/jp2045/quasar-sc-paper/code/plot-utils.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("Usage: plot-quasar-vs-coarsen.R <sc_quasar_file>")
}

neg_log10_p <- function(p) {
  p <- pmin(pmax(p, 1e-300), 1 - 1e-300)
  -log10(p)
}

read_time <- function(path) {
  data <- read.delim(path)
  raw_str <- colnames(data)
  str <- str_extract(raw_str, "(?<=real\\.).*")
  as.numeric(str)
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
        coarsen_cells = as.character(info$coarsen_cells)
      )
  }
  bind_rows(rows)
}

# Per-gene lead SNP (min interaction p), plus coarsened p at the full-cell lead.
read_lead_concordance <- function(full_manifest, coarsen_manifest, snp_pval_col) {
  full_leads <- list()
  for (i in seq_len(nrow(full_manifest))) {
    info <- full_manifest[i, ]
    col <- gsub("{int_cov}", info$int_cov, snp_pval_col, fixed = TRUE)
    variant <- read_tsv(info$variant_file, show_col_types = FALSE)
    if (!all(c("feature_id", "snp_id", col) %in% names(variant))) {
      next
    }
    full_leads[[i]] <- variant |>
      select(feature_id, snp_id, pvalue = all_of(col)) |>
      filter(!is.na(feature_id), !is.na(snp_id), is.finite(pvalue), pvalue > 0, pvalue <= 1) |>
      slice_min(pvalue, n = 1, with_ties = FALSE, by = feature_id) |>
      transmute(
        feature_id,
        full_lead_snp = snp_id,
        full_lead_pvalue = pvalue,
        chr = info$chr
      )
  }
  full_leads <- bind_rows(full_leads)
  if (nrow(full_leads) == 0L) {
    stop("No lead SNPs found in full-cell variant files.")
  }

  rows <- list()
  for (i in seq_len(nrow(coarsen_manifest))) {
    info <- coarsen_manifest[i, ]
    col <- gsub("{int_cov}", info$int_cov, snp_pval_col, fixed = TRUE)
    variant <- read_tsv(info$variant_file, show_col_types = FALSE)
    if (!all(c("feature_id", "snp_id", col) %in% names(variant))) {
      next
    }
    v <- variant |>
      select(feature_id, snp_id, pvalue = all_of(col)) |>
      filter(!is.na(feature_id), !is.na(snp_id), is.finite(pvalue), pvalue > 0, pvalue <= 1)

    chr_full <- filter(full_leads, chr == info$chr)
    coarsen_leads <- v |>
      slice_min(pvalue, n = 1, with_ties = FALSE, by = feature_id) |>
      transmute(feature_id, coarsen_lead_snp = snp_id, coarsen_lead_pvalue = pvalue)

    at_full_lead <- v |>
      inner_join(
        chr_full |> select(feature_id, full_lead_snp),
        by = c("feature_id", "snp_id" = "full_lead_snp")
      ) |>
      transmute(feature_id, coarsen_at_full_lead_pvalue = pvalue)

    rows[[i]] <- chr_full |>
      inner_join(coarsen_leads, by = "feature_id") |>
      inner_join(at_full_lead, by = "feature_id") |>
      mutate(
        coarsen_cells = as.character(info$coarsen_cells),
        same_lead = full_lead_snp == coarsen_lead_snp
      )
  }
  bind_rows(rows)
}

coarsen_levels <- c("5", "10", "20")
analysis_levels <- c(
  "Full cell",
  "Coarsened (m=5)",
  "Coarsened (m=10)",
  "Coarsened (m=20)"
)
analysis_cols <- c(
  "Full cell" = method_col_lookup[["Single-cell P-GLMM"]],
  "Coarsened (m=5)" = "#E69F00",
  "Coarsened (m=10)" = "#009E73",
  "Coarsened (m=20)" = "#56B4E9"
)

sc_data_files <- read_tsv(args[1], show_col_types = FALSE) |>
  filter(
    model == "p_glmm_sc",
    data_type == "counts",
    cell_type == "B_all",
    int_cov == "pseudotime",
    k == "none",
    cell_frac == 1,
    indiv_frac == 1,
    count_frac == 1,
    min_n_cells < 0,
    is.na(ablate) | ablate == "none"
  )

if (!"coarsen_cells" %in% names(sc_data_files)) {
  stop("sc_quasar_file is missing coarsen_cells column.")
}

sc_data_files <- mutate(
  sc_data_files,
  coarsen_cells = ifelse(
    is.na(coarsen_cells) | coarsen_cells == "",
    "none",
    as.character(coarsen_cells)
  )
)

full_manifest <- filter(sc_data_files, coarsen_cells == "none")
coarsen_manifest <- filter(sc_data_files, coarsen_cells %in% coarsen_levels)

missing_g <- setdiff(coarsen_levels, unique(coarsen_manifest$coarsen_cells))
if (nrow(full_manifest) == 0L) {
  stop("Need full-cell (coarsen_cells=none) B_all runs.")
}
if (length(missing_g) > 0L) {
  stop("Missing coarsened runs for m in {", paste(missing_g, collapse = ", "), "}.")
}

time_data <- bind_rows(
  full_manifest |> mutate(analysis = "Full cell"),
  coarsen_manifest |>
    mutate(analysis = paste0("Coarsened (m=", coarsen_cells, ")"))
) |>
  rowwise() |>
  mutate(time = read_time(time_file)) |>
  ungroup() |>
  summarise(time = sum(time), .by = analysis) |>
  mutate(
    hours = time / (60 * 60),
    analysis = factor(analysis, levels = analysis_levels)
  )

time_p <- time_data |>
  ggplot(aes(analysis, hours, fill = analysis)) +
  geom_col(show.legend = FALSE) +
  scale_fill_manual(values = analysis_cols) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  coord_flip() +
  labs(x = NULL, y = "Time (h)") +
  theme_jp_vgrid()

full_genes <- read_region_pvalues(full_manifest, "int_{int_cov}_acat_pvalue") |>
  slice_min(pvalue, n = 1, with_ties = FALSE, by = feature_id) |>
  mutate(bh = p.adjust(pvalue, method = "BH"))

if (nrow(full_genes) == 0L) {
  stop("No int_pseudotime_acat_pvalue values found for full-cell runs.")
}

coarsen_genes <- read_region_pvalues(coarsen_manifest, "int_{int_cov}_acat_pvalue") |>
  slice_min(pvalue, n = 1, with_ties = FALSE, by = c(coarsen_cells, feature_id)) |>
  mutate(bh = p.adjust(pvalue, method = "BH"), .by = coarsen_cells)

if (nrow(coarsen_genes) == 0L) {
  stop("No int_pseudotime_acat_pvalue values found for coarsened runs.")
}

plot_data <- coarsen_genes |>
  select(feature_id, coarsen_cells, coarsen_pvalue = pvalue, coarsen_bh = bh) |>
  inner_join(
    full_genes |> select(feature_id, full_pvalue = pvalue, full_bh = bh),
    by = "feature_id"
  ) |>
  mutate(
    neg_log10_full = neg_log10_p(full_pvalue),
    neg_log10_coarsen = neg_log10_p(coarsen_pvalue),
    call = case_when(
      full_bh < 0.05 & coarsen_bh < 0.05 ~ "both",
      full_bh < 0.05 ~ "full only",
      coarsen_bh < 0.05 ~ "coarsen only",
      TRUE ~ "neither"
    ),
    panel = paste0("m=", coarsen_cells)
  )

if (nrow(plot_data) == 0L) {
  stop("No overlapping genes between full-cell and coarsened analyses.")
}

panel_summary <- plot_data |>
  summarise(
    n_genes = n(),
    spearman = cor(full_pvalue, coarsen_pvalue, method = "spearman"),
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

print(panel_summary |> select(panel, n_genes, spearman))

call_cols <- c(
  "both" = method_col_lookup[["Single-cell P-GLMM"]],
  "full only" = "#56B4E9",
  "coarsen only" = "#E69F00",
  "neither" = "grey70"
)

scatter_p <- plot_data |>
  left_join(select(panel_summary, panel, label), by = "panel") |>
  mutate(
    label = factor(label, levels = panel_summary$label),
    call = factor(call, levels = names(call_cols))
  ) |>
  ggplot(aes(x = neg_log10_full, y = neg_log10_coarsen, colour = call)) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.3) +
  scale_colour_manual(values = call_cols) +
  facet_wrap(vars(label)) +
  labs(
    title = "Gene ACAT",
    x = expression(-log[10](full~cell~pvalue)),
    y = expression(-log[10](coarsened~pvalue)),
    colour = NULL
  ) +
  theme_jp()

lead_data <- read_lead_concordance(
  full_manifest,
  coarsen_manifest,
  "snp_x_{int_cov}_pvalue"
) |>
  inner_join(
    plot_data |> select(feature_id, coarsen_cells, call, full_bh, coarsen_bh),
    by = c("feature_id", "coarsen_cells")
  ) |>
  mutate(
    neg_log10_full_lead = neg_log10_p(full_lead_pvalue),
    neg_log10_coarsen_at_lead = neg_log10_p(coarsen_at_full_lead_pvalue),
    panel = paste0("m=", coarsen_cells),
    lead_match = if_else(same_lead, "same lead", "different lead")
  )

lead_summary <- lead_data |>
  summarise(
    n_genes = n(),
    spearman = cor(full_lead_pvalue, coarsen_at_full_lead_pvalue, method = "spearman"),
    frac_same_lead = mean(same_lead),
    n_egene = sum(call != "neither"),
    frac_same_lead_egene = if_else(
      n_egene > 0,
      mean(same_lead[call != "neither"]),
      NA_real_
    ),
    .by = panel
  ) |>
  arrange(panel) |>
  mutate(
    label = paste0(
      panel, "\n",
      format(n_genes, big.mark = ","), " genes; ",
      "Spearman rho = ", sprintf("%.3f", spearman), "\n",
      "same lead ", sprintf("%.0f%%", 100 * frac_same_lead),
      if_else(
        is.na(frac_same_lead_egene),
        "",
        paste0(" (", sprintf("%.0f%%", 100 * frac_same_lead_egene), " in eGenes)")
      )
    )
  )

print(lead_summary |> select(panel, n_genes, spearman, frac_same_lead, frac_same_lead_egene))

lead_cols <- c(
  "same lead" = method_col_lookup[["Single-cell P-GLMM"]],
  "different lead" = "#E69F00"
)

lead_p <- lead_data |>
  left_join(select(lead_summary, panel, label), by = "panel") |>
  mutate(
    label = factor(label, levels = lead_summary$label),
    lead_match = factor(lead_match, levels = names(lead_cols))
  ) |>
  ggplot(aes(x = neg_log10_full_lead, y = neg_log10_coarsen_at_lead, colour = lead_match)) +
  geom_point(alpha = 0.35, size = 0.8) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.3) +
  scale_colour_manual(values = lead_cols) +
  facet_wrap(vars(label)) +
  labs(
    title = "Lead SNP (full-cell lead, matched)",
    x = expression(-log[10](full~cell~lead~pvalue)),
    y = expression(-log[10](coarsened~pvalue~at~same~SNP)),
    colour = NULL
  ) +
  theme_jp()

combined <- time_p / scatter_p / lead_p + plot_layout(heights = c(1, 2.2, 2.2))

ggsave(
  "quasar-vs-coarsen.pdf",
  combined,
  width = 10,
  height = 12
)

write_tsv(
  plot_data |>
    select(
      feature_id, coarsen_cells,
      full_pvalue, full_bh, coarsen_pvalue, coarsen_bh, call
    ),
  "quasar-vs-coarsen-egenes.tsv"
)

write_tsv(
  lead_data |>
    select(
      feature_id, coarsen_cells, chr,
      full_lead_snp, full_lead_pvalue,
      coarsen_lead_snp, coarsen_lead_pvalue,
      coarsen_at_full_lead_pvalue, same_lead, call
    ),
  "quasar-vs-coarsen-lead-snps.tsv"
)

time_data |>
  transmute(analysis = as.character(analysis), seconds = time, hours) |>
  write_tsv("quasar-vs-coarsen-walltime.tsv")
