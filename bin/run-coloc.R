#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(readr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(coloc)
})

args <- commandArgs(trailingOnly = TRUE)
pb_quasar_file <- args[[1]]
sc_quasar_file <- args[[2]]
annot_bed <- args[[3]]
windows_file <- args[[4]]
lifted_bed <- args[[5]]
gwas_file <- args[[6]]
cell_type <- args[[7]]
method <- args[[8]]
phenocode <- args[[9]]
out_file <- args[[10]]

min_shared_snps <- 10L
n_eqtl <- 981L
eur_bim_path <- "/home/jp2045/quasar-sc-paper/data/reference/EUR.bim"

fread_gz <- function(path) {
  if (endsWith(path, ".gz")) {
    fread(cmd = paste("gzip -dc", shQuote(path)), showProgress = FALSE)
  } else {
    fread(path, showProgress = FALSE)
  }
}

empty_results <- function() {
  tibble(
    phenocode = character(), phenotype = character(),
    cell_type = character(), feature_id = character(), method = character(),
    window_chr = character(), window_start = integer(), window_end = integer(),
    lead_gwas_pos_hg38 = integer(), lead_gwas_rsid = character(),
    lead_gwas_pval = double(), nsnps = integer(),
    PP.H0.abf = double(), PP.H1.abf = double(), PP.H2.abf = double(),
    PP.H3.abf = double(), PP.H4.abf = double()
  )
}

annot <- read_tsv(annot_bed, show_col_types = FALSE) |>
  transmute(feature_id = phenotype_id, gene_chr = as.character(`#chr`), tss = as.integer(start))

manifest <- if (method == "lm") {
  read_tsv(pb_quasar_file, show_col_types = FALSE) |>
    filter(dataset == "onek1k", model == "lm", pb_type == "logcounts",
           int_cov == "none", cell_frac == 1, indiv_frac == 1,
           min_n_cells < 0, count_frac == 1, cell_type == .env$cell_type)
} else {
  read_tsv(sc_quasar_file, show_col_types = FALSE) |>
    filter(dataset == "onek1k", model == "p_glmm_sc", data_type == "counts",
           cov_spec == "bulk_pca", k == "none", int_cov == "none",
           cell_frac == 1, indiv_frac == 1, min_n_cells < 0, count_frac == 1,
           ablate %in% c("none", ""), cell_type == .env$cell_type)
}

read_egenes <- function(manifest, method) {
  manifest |>
    distinct(cell_type, region_file) |>
    mutate(genes = map(region_file, \(p) read_tsv(p, show_col_types = FALSE) |>
                         select(feature_id, pvalue))) |>
    select(-region_file) |>
    unnest(genes) |>
    mutate(region_bh = p.adjust(pvalue, method = "BH"), .by = cell_type) |>
    filter(region_bh < 0.05) |>
    transmute(cell_type, method, feature_id)
}

egenes <- read_egenes(manifest, method) |>
  left_join(annot, by = "feature_id")

var_index <- manifest |>
  transmute(cell_type, chr = str_remove(chr, "^chr"), variant_file)

# Windows are hg38. Lifted coordinates are hg19, for TSS overlap only.
windows <- read_tsv(windows_file, show_col_types = FALSE) |>
  filter(phenocode == .env$phenocode) |>
  mutate(name = as.character(name))
lifted <- read_tsv(lifted_bed, col_names = c("chrom", "start0", "end1", "name"),
                   col_types = "ciic", show_col_types = FALSE) |>
  transmute(
    name = as.character(name),
    chr_hg19 = str_remove(chrom, "^chr"),
    start_hg19 = start0 + 1L,
    end_hg19 = end1
  )
windows <- inner_join(windows, lifted, by = "name")

candidates <- egenes |>
  inner_join(windows, by = c("gene_chr" = "chr_hg19"), relationship = "many-to-many") |>
  filter(tss >= start_hg19, tss <= end_hg19)

if (nrow(candidates) == 0L) {
  write_tsv(empty_results(), out_file)
  quit(save = "no")
}

bim <- fread(eur_bim_path, header = FALSE,
             col.names = c("chr", "rsid", "cm", "pos", "a1", "a2"))
bim <- bim[grepl("^rs", rsid)]
rsid_map <- unique(rbind(
  bim[, .(key = paste(chr, pos, a2, a1, sep = ":"), rsid)],
  bim[, .(key = paste(chr, pos, a1, a2, sep = ":"), rsid)]
), by = "key")

gwas_tbl <- read_tsv(gwas_file, show_col_types = FALSE) |>
  transmute(
    name = as.character(name),
    rsid = str_replace(rsids, ";.*$", ""),
    beta, varbeta = sebeta^2, ref, alt, af_alt
  ) |>
  filter(str_starts(rsid, "rs")) |>
  distinct(name, rsid, .keep_all = TRUE)
gwas_by_name <- split(gwas_tbl, gwas_tbl$name)

eqtl_cache <- new.env(parent = emptyenv())

get_eqtl <- function(chrom, feature_id) {
  if (!exists(chrom, envir = eqtl_cache, inherits = FALSE)) {
    path <- var_index |>
      filter(chr == .env$chrom) |>
      pull(variant_file)
    tbl <- fread_gz(path[[1]]) |>
      as_tibble() |>
      mutate(key = paste(as.character(chrom), pos, ref, alt, sep = ":")) |>
      inner_join(as_tibble(rsid_map), by = "key")
    assign(chrom, tbl, envir = eqtl_cache)
  }
  get(chrom, envir = eqtl_cache) |> filter(feature_id == .env$feature_id)
}

get_gwas <- function(name) {
  tbl <- gwas_by_name[[as.character(name)]]
  if (is.null(tbl)) tibble() else tbl
}

run_coloc <- function(eqtl, gwas, trait_s) {
  shared <- eqtl |>
    transmute(rsid, beta_eqtl = beta, varbeta_eqtl = se^2, maf,
              ref_eqtl = ref, alt_eqtl = alt) |>
    inner_join(
      gwas |> transmute(rsid, beta_gwas = beta, varbeta_gwas = varbeta, af_alt,
                        ref_gwas = ref, alt_gwas = alt),
      by = "rsid"
    ) |>
    mutate(
      flip = ref_eqtl == alt_gwas & alt_eqtl == ref_gwas,
      keep = flip | (ref_eqtl == ref_gwas & alt_eqtl == alt_gwas),
      beta_gwas = if_else(flip, -beta_gwas, beta_gwas)
    ) |>
    filter(keep) |>
    distinct(rsid, .keep_all = TRUE)

  if (nrow(shared) < min_shared_snps) {
    return(NULL)
  }

  fit <- NULL
  capture.output(fit <- suppressMessages(coloc.abf(
    list(snp = shared$rsid, beta = shared$beta_eqtl, varbeta = shared$varbeta_eqtl,
         MAF = pmin(shared$maf, 1 - shared$maf), N = n_eqtl, type = "quant"),
    list(snp = shared$rsid, beta = shared$beta_gwas, varbeta = shared$varbeta_gwas,
         MAF = pmin(shared$af_alt, 1 - shared$af_alt), type = "cc", s = trait_s)
  )))
  as_tibble(as.list(fit$summary))
}

results <- map(seq_len(nrow(candidates)), function(i) {
  row <- candidates[i, ]
  gwas <- get_gwas(row$name)
  eqtl <- get_eqtl(row$gene_chr, row$feature_id)
  if (nrow(gwas) == 0L || nrow(eqtl) == 0L) {
    return(NULL)
  }
  fit <- run_coloc(eqtl, gwas, row$trait_s)
  if (is.null(fit)) {
    return(NULL)
  }
  bind_cols(
    tibble(
      phenocode = row$phenocode, phenotype = row$phenotype,
      cell_type = row$cell_type, feature_id = row$feature_id, method = row$method,
      window_chr = row$chr, window_start = row$start, window_end = row$end,
      lead_gwas_pos_hg38 = row$lead_pos, lead_gwas_rsid = row$lead_rsid,
      lead_gwas_pval = row$lead_pval
    ),
    fit
  )
}) |>
  bind_rows()

if (nrow(results) == 0L) {
  write_tsv(empty_results(), out_file)
} else {
  results |>
    slice_max(PP.H4.abf, n = 1, with_ties = FALSE, by = "feature_id") |>
    write_tsv(out_file)
}
