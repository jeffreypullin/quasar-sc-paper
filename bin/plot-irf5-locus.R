#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(ggplot2)
  library(patchwork)
})

source("/home/jp2045/quasar-sc-paper/code/plot-utils.R")

args <- commandArgs(trailingOnly = TRUE)
pb_manifest <- read_tsv(args[1], show_col_types = FALSE)
sc_manifest <- read_tsv(args[2], show_col_types = FALSE)
gtf_file <- args[3]
gwas_file <- args[4]
bim_file <- args[5]
region <- args[6]
lead_snp <- args[7]
ld_file <- args[8]

gene_id <- "ENSG00000128604"
locus_chr <- str_extract(region, "^\\d+")
win <- as.numeric(str_extract_all(region, "(?<=[:-])\\d+")[[1]])
xlim <- win / 1e6
lead_bp <- as.numeric(str_extract(lead_snp, "(?<=:)\\d+"))
lead_mb <- lead_bp / 1e6

mono_c <- function(data) {
  data |>
    filter(
      dataset == "onek1k",
      cell_type == "Mono_C",
      int_cov == "none",
      cell_frac == 1,
      indiv_frac == 1,
      min_n_cells < 0,
      count_frac == 1
    )
}

# Same rule as an eGene call: BH on the region p-value, across every gene
# tested in this cell type.
region_bh <- function(rows) {
  rows |>
    distinct(region_file) |>
    mutate(genes = map(region_file, \(f) {
      read_tsv(
        f,
        show_col_types = FALSE,
        col_types = cols(
          feature_id = col_character(),
          pvalue = col_double(),
          .default = col_skip()
        )
      )
    })) |>
    unnest(genes) |>
    summarise(bh = p.adjust(pvalue, method = "BH")[feature_id == gene_id]) |>
    pull(bh)
}

variant_cols <- cols(
  feature_id = col_character(),
  snp_id = col_character(),
  pos = col_double(),
  pvalue = col_double(),
  .default = col_guess()
)

sc_rows <- sc_manifest |>
  mono_c() |>
  filter(
    model == "p_glmm_sc",
    data_type == "counts",
    cov_spec == "bulk_pca",
    as.character(k) == "none",
    ablate %in% c("none", "")
  )

pb_rows <- pb_manifest |>
  mono_c() |>
  filter(model == "lm", pb_type == "logcounts")

bh <- bind_rows(
  tibble(track = paste0(cell_type_lookup["Mono_C"], ", single-cell"), bh = region_bh(sc_rows)),
  tibble(track = paste0(cell_type_lookup["Mono_C"], ", linear model"), bh = region_bh(pb_rows))
)

eqtl <- bind_rows(
  sc_rows |>
    filter(str_remove(as.character(chr), "^chr") == locus_chr) |>
    mutate(track = paste0(cell_type_lookup[cell_type], ", single-cell")),
  pb_rows |>
    filter(str_remove(as.character(chr), "^chr") == locus_chr) |>
    mutate(track = paste0(cell_type_lookup[cell_type], ", linear model"))
) |>
  mutate(data = map(variant_file, \(f) {
    read_tsv(f, show_col_types = FALSE, col_types = variant_cols) |>
      filter(feature_id == gene_id, pos >= win[1], pos <= win[2])
  })) |>
  select(track, data) |>
  unnest(data)

bim <- read_tsv(
  bim_file,
  col_names = c("chr", "rsid", "cm", "pos", "a1", "a2"),
  col_types = cols(
    chr = col_character(),
    rsid = col_character(),
    pos = col_double(),
    .default = col_skip()
  )
) |>
  filter(chr == locus_chr, pos >= win[1], pos <= win[2], str_starts(rsid, "rs"))

gwas <- read_tsv(gwas_file, show_col_types = FALSE) |>
  transmute(rsid = str_replace(rsids, ";.*$", ""), pvalue = pval) |>
  inner_join(bim, by = "rsid") |>
  transmute(track = "Inflammatory bowel disease", snp_id = rsid, pos, pvalue)

ld_bins <- c("< 0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "> 0.8")
ld_cols <- c("#2C3E91", "#6BAED6", "#41AB5D", "#FD8D3C", "#D7301F")
track_levels <- c(
  "Mono C, single-cell",
  "Mono C, linear model",
  "Inflammatory bowel disease"
)

ld <- read_tsv(ld_file, show_col_types = FALSE) |>
  transmute(pos = POS_B, r2 = UNPHASED_R2) |>
  bind_rows(tibble(pos = lead_bp, r2 = 1)) |>
  summarise(r2 = max(r2), .by = pos)

lead_label <- bim |>
  filter(pos == lead_bp) |>
  slice(1) |>
  pull(rsid)

tracks <- bind_rows(
  eqtl |> select(track, snp_id, pos, pvalue),
  gwas
) |>
  left_join(ld, by = "pos") |>
  left_join(bh, by = "track") |>
  mutate(
    track = factor(track, levels = track_levels),
    ld = cut(replace_na(r2, 0), c(-Inf, 0.2, 0.4, 0.6, 0.8, Inf), labels = ld_bins),
    mb = pos / 1e6
  ) |>
  arrange(r2)

write_tsv(
  tracks |> select(track, snp_id, pos, pvalue, r2, bh) |> arrange(track, pvalue),
  "irf5-locus-zoom-plot.tsv"
)

locus_panel <- function(data) {
  data |>
    ggplot(aes(mb, -log10(pvalue))) +
    geom_vline(xintercept = lead_mb, colour = "#D7301F", linetype = 2, linewidth = 0.4) +
    geom_point(aes(fill = ld), shape = 21, size = 1.8, stroke = 0.15, colour = "grey20") +
    facet_wrap(~track, ncol = 1, scales = "fixed", strip.position = "right") +
    scale_fill_manual(values = setNames(ld_cols, ld_bins), drop = FALSE) +
    coord_cartesian(xlim = xlim) +
    labs(x = NULL, y = expression(-log[10] ~ P), fill = expression(r^2)) +
    theme_jp() +
    theme(
      axis.text.x = element_blank(),
      strip.text.y.right = element_text(angle = 0, hjust = 0),
      legend.title = element_text(size = 16)
    )
}

p_eqtl <- tracks |>
  filter(track != "Inflammatory bowel disease") |>
  locus_panel()

p_gwas <- tracks |>
  filter(track == "Inflammatory bowel disease") |>
  locus_panel() +
  theme(legend.position = "none")

gene_track <- read_tsv(
  gtf_file,
  comment = "#",
  col_names = c("chr", "source", "feature", "start", "end", "score", "strand", "frame", "attr"),
  col_types = cols(.default = col_character(), start = col_double(), end = col_double())
) |>
  filter(
    feature == "gene", chr == locus_chr,
    end / 1e6 >= xlim[1], start / 1e6 <= xlim[2],
    str_detect(attr, 'gene_type "protein_coding"')
  ) |>
  transmute(
    gene = str_extract(attr, '(?<=gene_name ")[^"]+'),
    start = pmax(start / 1e6, xlim[1]),
    end = pmin(end / 1e6, xlim[2])
  ) |>
  arrange(start) |>
  mutate(row = rep(1:2, length.out = n())) |>
  arrange(desc(end - start))

other_genes <- gene_track |> filter(!gene %in% c("IRF5", "FLNC"))
focal_gene <- gene_track |> filter(gene == "IRF5")
labelled_genes <- other_genes |>
  filter(gene %in% c("METTL2B", "CALU", "AHCYL2", "SMKR1"))

p_genes <- ggplot() +
  geom_vline(xintercept = lead_mb, colour = "#D7301F", linetype = 2, linewidth = 0.4) +
  geom_segment(
    data = other_genes,
    aes(x = start, xend = end, y = row, yend = row),
    linewidth = 3, colour = "grey40"
  ) +
  geom_text(
    data = labelled_genes,
    aes(x = (start + end) / 2, y = row + 0.5, label = gene),
    size = 4.5, fontface = "italic"
  ) +
  geom_segment(
    data = focal_gene,
    aes(x = start, xend = end, y = row, yend = row),
    linewidth = 4, colour = "#D7301F"
  ) +
  geom_point(
    data = focal_gene,
    aes(x = (start + end) / 2, y = row),
    colour = "#D7301F", size = 2.5
  ) +
  geom_text(
    data = focal_gene,
    aes(x = (start + end) / 2, y = row + 0.5, label = gene),
    size = 4.5, fontface = "italic", colour = "#D7301F"
  ) +
  annotate("text", x = lead_mb, y = -0.1, label = lead_label, colour = "#D7301F", size = 4.5, hjust = 0) +
  coord_cartesian(xlim = xlim, ylim = c(-0.5, 2.8)) +
  labs(x = paste0("chr", locus_chr, " position (Mb, GRCh37)"), y = NULL) +
  theme_jp() +
  theme(
    axis.text.y = element_blank(),
    panel.grid = element_blank()
  )

p_locus <- p_eqtl / p_gwas / p_genes + plot_layout(heights = c(2, 1, 0.6))

ggsave("irf5-locus-zoom-plot.pdf", p_locus, width = 10, height = 10)
saveRDS(p_locus, "irf5-locus-zoom-plot.rds")
