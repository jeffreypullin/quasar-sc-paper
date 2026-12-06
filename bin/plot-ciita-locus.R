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
genes <- read_tsv(args[1], show_col_types = FALSE)
gtf_file <- args[2]
region <- args[3]
lead_snp <- args[4]
ld_file <- args[5]
region_files <- args[-(1:5)]

locus_chr <- str_extract(region, "^\\d+")
xlim <- as.numeric(str_extract_all(region, "(?<=[:-])\\d+")[[1]]) / 1e6
lead_mb <- as.numeric(str_extract(lead_snp, "(?<=:)\\d+")) / 1e6

res <- tibble(file = region_files) |>
  mutate(
    cell_type = str_extract(basename(file), "B_IN|Plasma|CD4_NC"),
    data = map(file, \(f) read_tsv(f, show_col_types = FALSE, col_types = cols(chrom = col_character())))
  ) |>
  select(-file) |>
  unnest(data) |>
  inner_join(genes, by = "feature_id")

cell_types <- c("B_IN", "Plasma", "CD4_NC")

# Effect of the lead SNP on MHC class II pathway genes with p < 5e-6.
forest <- res |>
  filter(snp_id == lead_snp, gene_symbol != "CIITA") |>
  mutate(z = beta / se) |>
  filter(any(pvalue < 5e-6), .by = gene_symbol)

sig_genes <- intersect(genes$gene_symbol, forest$gene_symbol)
forest <- forest |>
  mutate(
    gene_symbol = factor(gene_symbol, levels = rev(sig_genes)),
    cell_type = factor(cell_type, levels = cell_types)
  )

write_tsv(
  forest |> select(cell_type, gene_symbol, beta, se, z, pvalue) |> arrange(cell_type, gene_symbol),
  "ciita-trans-forest-plot.tsv"
)

gws_z <- qnorm(5e-8 / 2, lower.tail = FALSE)
z_range <- range(forest$z + c(-1.96, 1.96))

p_forest <- forest |>
  ggplot(aes(z, gene_symbol, colour = cell_type)) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_vline(xintercept = c(-1, 1) * gws_z, linetype = 3, colour = "grey50") +
  geom_pointrange(
    aes(xmin = z - 1.96, xmax = z + 1.96),
    position = position_dodge(width = 0.6)
  ) +
  scale_x_continuous(breaks = pretty(z_range)) +
  coord_cartesian(xlim = c(z_range[1] - 0.5, z_range[2] + 0.5)) +
  scale_colour_manual(
    values = cell_type_cols[cell_types],
    labels = cell_type_lookup[cell_types]
  ) +
  labs(x = paste("Effect of", lead_snp, "(Z score)"), y = NULL) +
  theme_jp_vgrid()

ggsave("ciita-trans-forest-plot.pdf", p_forest, width = 10, height = 6)
saveRDS(p_forest, "ciita-trans-forest-plot.rds")

# Locus zoom: naive B trans effects on HLA genes and the CIITA cis signal.
ld_bins <- c("< 0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "> 0.8")
ld_cols <- c("#2C3E91", "#6BAED6", "#41AB5D", "#FD8D3C", "#D7301F")
track_levels <- c("HLA-DRA trans", "HLA-DPB1 trans", "HLA-DMA trans", "CIITA cis")

ld <- read_tsv(ld_file, show_col_types = FALSE) |>
  transmute(snp_id = ID_B, r2 = UNPHASED_R2) |>
  bind_rows(tibble(snp_id = lead_snp, r2 = 1))

tracks <- res |>
  filter(cell_type == "B_IN", gene_symbol %in% c("HLA-DRA", "HLA-DPB1", "HLA-DMA", "CIITA")) |>
  mutate(
    track = if_else(gene_symbol == "CIITA", "CIITA cis", paste(gene_symbol, "trans")),
    track = factor(track, levels = track_levels)
  ) |>
  left_join(ld, by = "snp_id") |>
  mutate(
    ld = cut(replace_na(r2, 0), c(-Inf, 0.2, 0.4, 0.6, 0.8, Inf), labels = ld_bins),
    mb = pos / 1e6
  ) |>
  arrange(r2)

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

p_trans <- tracks |>
  filter(track != "CIITA cis") |>
  locus_panel()

p_cis <- tracks |>
  filter(track == "CIITA cis") |>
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

other_genes <- gene_track |> filter(gene != "CIITA")
focal_gene <- gene_track |> filter(gene == "CIITA")

p_genes <- ggplot() +
  geom_vline(xintercept = lead_mb, colour = "#D7301F", linetype = 2, linewidth = 0.4) +
  geom_segment(
    data = other_genes,
    aes(x = start, xend = end, y = row, yend = row),
    linewidth = 3, colour = "grey40"
  ) +
  geom_text(
    data = other_genes,
    aes(x = (start + end) / 2, y = row + 0.5, label = gene),
    size = 4.5, fontface = "italic", check_overlap = TRUE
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
  annotate("text", x = lead_mb, y = -0.1, label = lead_snp, colour = "#D7301F", size = 4.5, hjust = 0) +
  coord_cartesian(xlim = xlim, ylim = c(-0.5, 2.8)) +
  labs(x = paste0("chr", locus_chr, " position (Mb, GRCh37)"), y = NULL) +
  theme_jp() +
  theme(
    axis.text.y = element_blank(),
    panel.grid = element_blank()
  )

p_locus <- p_trans / p_cis / p_genes + plot_layout(heights = c(3, 1, 0.6))

ggsave("ciita-locus-zoom-plot.pdf", p_locus, width = 10, height = 10)
saveRDS(p_locus, "ciita-locus-zoom-plot.rds")
