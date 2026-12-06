#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(readr)
})

args <- commandArgs(trailingOnly = TRUE)
finngen_dir <- args[[1]]
hits_file <- args[[2]]

window_bp <- 1e6L

fg <- read_tsv(file.path(finngen_dir, "selected_manifest.tsv"), show_col_types = FALSE)
hits_all <- as.data.table(read_tsv(hits_file, show_col_types = FALSE))

per_trait <- lapply(fg$phenocode, function(pheno) {
  hits <- hits_all[phenocode == pheno]
  if (nrow(hits) == 0L) {
    return(NULL)
  }
  hits[, `:=`(
    chr = as.character(chr),
    start = pmax(as.integer(pos) - window_bp, 1L),
    end = as.integer(pos) + window_bp
  )]
  setorder(hits, chr, start, end)
  hits[, grp := cumsum(c(TRUE, start[-1] > cummax(end)[-.N])), by = chr]
  hits[, .(
    start = min(start), end = max(end),
    lead_pos = pos[which.min(pval)],
    lead_rsid = rsid[which.min(pval)],
    lead_pval = min(pval)
  ), by = .(phenocode, chr, grp)][, grp := NULL]
})

windows <- rbindlist(Filter(Negate(is.null), per_trait)) |>
  as_tibble() |>
  left_join(
    fg |> transmute(
      phenocode,
      phenotype,
      trait_s = num_cases / (num_cases + num_controls)
    ),
    by = "phenocode"
  ) |>
  mutate(name = as.character(row_number()))

windows |>
  select(name, phenocode, phenotype, trait_s, chr, start, end,
         lead_pos, lead_rsid, lead_pval) |>
  write_tsv("finngen-windows-hg38.tsv")

windows |>
  transmute(chrom = paste0("chr", chr), start0 = start - 1L, end, name) |>
  write_tsv("finngen-windows-hg38.bed", col_names = FALSE)
