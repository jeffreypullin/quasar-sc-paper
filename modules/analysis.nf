
process PLOT_POWER {
    publishDir "output", pattern: "*.pdf"
    publishDir "output", pattern: "*.tsv"
    publishDir "output/rds", pattern: "*.rds"

    input: 
        val pb_quasar_file
        val sc_quasar_file
        val saigeqtl_file
    output: tuple path("power-method-comparison-plot.pdf"),
        path("power-frac-plot.pdf"),
        path("power-sc-non-zero-frac-plot.pdf"),
        path("power-saigeqtl-vs-quasar-example-celltypes-plot.pdf"),
        path("power-p_glmm_sc-vs-lmm_sc-all-celltypes-plot.pdf"),
        path("power-b-all-expression-comparison-plot.pdf"),
        path("power-lm-nb_glm-p_glmm_sc-lmm_sc-onek1k-plot.pdf"),
        path("power-lm-lm_cw-p_glmm_sc-onek1k-plot.pdf"),
        path("power-p_glmm_sc-spa-vs-no-spa-onek1k-plot.pdf"),
        path("power-lm-nb-vs-sc-pglmm-improvement.tsv")
    path "power-saigeqtl-vs-quasar-example-celltypes-plot.rds", emit: figure2
    path "power-p_glmm_sc-vs-lmm_sc-all-celltypes-plot.rds", emit: pglmm_lmm
    path "power-lm-nb_glm-p_glmm_sc-lmm_sc-onek1k-plot.rds", emit: figure3

    script:
    """
    plot-power.R "$pb_quasar_file" "$sc_quasar_file" "$saigeqtl_file"
    """
}

process PLOT_NB_QUANT_RES {
    publishDir "output", pattern: "*.pdf"
    publishDir "output/rds", pattern: "*.rds"
    label "high_mem"

    input:
        val pb_quasar_file
        val perm_pb_quasar_file
    output:
        path("nb-quant-res-plot.pdf")
        path("nb-quant-res-plot.rds"), emit: figure

    script:
    """
    plot-nb-quant-res.R "$pb_quasar_file" "$perm_pb_quasar_file"
    """
}

process PLOT_POWER_QUASAR {
    publishDir "output"

    input:
        val pb_quasar_file
        val sc_quasar_file
    output:
        tuple path("power-quasar-comparison-plot.pdf"),
              path("power-quasar-egene-pct-diff.csv")

    script:
    """
    plot-power-quasar.R $pb_quasar_file $sc_quasar_file
    """
}

process PLOT_POWER_OFFSET {
    publishDir "output"
    label "high_mem"

    input: val sc_offset_quasar_file
    output: path "power-offset-plot.pdf"

    script:
    """
    plot-power-offset.R $sc_offset_quasar_file
    """
}

process PLOT_CELLS_PER_INDIV {
    publishDir "output"

    input:
        path cells_per_indiv_file
    output:
        tuple path("cells-per-indiv-plot.pdf"),
              path("cells-per-indiv-cv-plot.pdf"),
              path("cells-per-indiv-cv.tsv")

    script:
    """
    plot-cells-per-indiv.R $cells_per_indiv_file
    """
}

process PLOT_POWER_COVS {
    publishDir "output"

    input:
        val sc_quasar_file
    output:
        path("power-cov-spec-plot.pdf")
        path("power-sc-pca-plot.pdf")
        path("power-int-cov-plot.pdf"), optional: true

    script:
    """
    plot-power-covs.R $sc_quasar_file
    """
}

process COMPUTE_CONVERGENCE {
    conda "$projectDir/envs/r-tidy.yaml"
    label "nano"
    
    input: tuple val(info), val(region_file), val(variant_file), val(time_file), val(gene_properties_files), val(power_file)
    output: tuple val(info), val(region_file), val(variant_file), val(time_file), val(gene_properties_files), val(power_file),
        path("${info.dataset}-${info.chr}-${info.cell_type}-problem-variants.tsv")

    script:
    """
    compute-convergence.R "${info.dataset}" "${info.chr}" "${info.cell_type}" "${info.int_cov}" "$variant_file" "$gene_properties_files"
    """    
}

process CLUMP_VARIANTS {
    label "long_nano"

    input:
        tuple val(info), val(region_file), val(variant_file), val(time_file), val(gene_prop_file), val(power_file), val(conv_file), val(all_bed)
    output: tuple val(info), val(region_file), val(variant_file), val(time_file), val(gene_prop_file), val(power_file), val(conv_file), 
        path("${info.dataset}-${info.chr}-${info.cell_type}-${info.int_cov}-harmonised-clumps.tsv")

    script:
    def prefix = all_bed.getParent().toString() + '/' + all_bed.getSimpleName()
    """
    prepare-clump-inputs.R "$variant_file"

    for assoc in assoc-*.tsv; do
      fid="\${assoc#assoc-}"
      fid="\${fid%.tsv}"
      plink2 \
        --bfile "${prefix}" \
        --clump "\$assoc" \
        --clump-p1 5e-6 \
        --clump-p2 5e-2 \
        --clump-r2 0.5 \
        --out "${info.chr}-${info.cell_type}-${info.int_cov}-clump-\${fid}"
    done

    harmonise-clump-files.R "${info.chr}" "${info.cell_type}" "${info.int_cov}"
    mv "${info.chr}-${info.cell_type}-${info.int_cov}-harmonised-clumps.tsv" "${info.dataset}-${info.chr}-${info.cell_type}-${info.int_cov}-harmonised-clumps.tsv"
    """
}

process PLOT_CONVERGENCE {
    publishDir "output"
    label "high_mem"

    input: 
        val pb_quasar_file
        val sc_quasar_file
        val saigeqtl_file
    output: path("convergence-saigeqtl-vs-quasar-example-celltypes-plot.pdf")

    script:
    """
    plot-convergence.R $pb_quasar_file $sc_quasar_file $saigeqtl_file
    """
}

process PLOT_PERM_SC {
    label "high_mem"
    publishDir "output", pattern: "*.pdf"
    publishDir "output/rds", pattern: "*.rds"

    input: val perm_sc_quasar_file
    output:
        path("perm-sc-p_glmm_sc-example-celltypes-plot.pdf")
        path("perm-sc-p_glmm_sc-all-celltypes-plot.pdf")
        path "perm-sc-p_glmm_sc-example-celltypes-plot.rds", emit: figure2

    script:
    """
    plot-perm.R $perm_sc_quasar_file
    """
}

process PLOT_PERM_CELL_FRAC {
    label "high_mem"
    publishDir "output", pattern: "*.pdf"
    publishDir "output/rds", pattern: "*.rds"

    input:
        tuple val(model), val(manifest), path(cells_per_indiv_file)
    output:
        tuple val(model), path("perm-cell-frac-${model}-qq.tsv"), emit: qq
        path "perm-cell-frac-${model}-plot.pdf"
        path "perm-cell-frac-${model}-plot.rds"

    script:
    """
    plot-perm-cell-frac.R ${model} ${manifest} ${cells_per_indiv_file}
    """
}

process PLOT_PERM_CELL_FRAC_BIN {
    label "nano"
    publishDir "output", pattern: "*.pdf"
    publishDir "output/rds", pattern: "*.rds"

    input:
        path qq_tsvs
    output:
        path "perm-cell-frac-B_IN-plot.pdf"
        path "perm-cell-frac-B_IN-plot.rds", emit: figure4

    script:
    """
    plot-perm-cell-frac.R bin ${qq_tsvs}
    """
}

process PLOT_PERM_CELL_FRAC_BIN_NZ {
    label "high_mem"
    publishDir "output", pattern: "*.pdf"
    publishDir "output/rds", pattern: "*.rds"

    input:
        path cells_per_indiv_file
        val pb_manifest
        val sc_manifest
        val spa_manifest
    output:
        path "perm-cell-frac-B_IN-nz10-plot.pdf"
        path "perm-cell-frac-B_IN-nz10-plot.rds", emit: figure4

    script:
    """
    plot-perm-cell-frac-bin-nz.R \
        $cells_per_indiv_file \
        $pb_manifest \
        $sc_manifest \
        $spa_manifest
    """
}

process PLOT_PERM_CELL_FRAC_MIN_CELLS {
    label "high_mem"
    publishDir "output"

    input:
        val perm_sc_quasar_file
        path skipped_combos_file
    output:
        path("perm-cell-frac-p_glmm_sc-min5-plot.pdf")
        path("perm-cell-frac-p_glmm_sc-min10-plot.pdf")

    script:
    """
    plot-perm-cell-frac-min-cells.R $perm_sc_quasar_file $skipped_combos_file
    """
}

process PLOT_PERM_CELL_FRAC_DONOR_SPARSITY {
    label "high_mem"
    publishDir "output"

    input: val perm_sc_quasar_file
    output:
        path("perm-cell-frac-p_glmm_sc-donor-sparsity-plot.pdf")
        path("perm-cell-frac-p_glmm_sc-donor-nz10-plot.pdf")

    script:
    """
    plot-perm-cell-frac-donor-sparsity.R $perm_sc_quasar_file
    """
}

process PLOT_PERM_COUNT_FRAC {
    label "high_mem"
    publishDir "output"

    input:
        val perm_sc_quasar_file
        val perm_pb_quasar_file
    output:
        tuple path("perm-count-frac-lm-plot.pdf"),
              path("perm-count-frac-p_glmm_sc-plot.pdf")

    script:
    """
    plot-perm-count-frac.R $perm_sc_quasar_file $perm_pb_quasar_file
    """
}

process PLOT_PERM_DONOR_SUBSAMPLE {
    label "high_mem"
    publishDir "output", pattern: "*.pdf"
    publishDir "output/rds", pattern: "*.rds"

    input:
        val perm_sc_quasar_file
        val perm_pb_quasar_file
        path cells_per_indiv_file
        val perm_sc_quasar_spa_file
    output:
        path("perm-donor-subsample-plot.pdf")
        path("perm-donor-subsample-plot.rds"), emit: figure

    script:
    """
    plot-perm-donor-subsample.R $perm_sc_quasar_file $perm_pb_quasar_file $cells_per_indiv_file $perm_sc_quasar_spa_file
    """
}

process PLOT_PERM_PB {
    publishDir "output"
    label "high_mem"

    input: val perm_pb_quasar_file
    output: path("perm-pb-*-plot.pdf")

     script:
    """
    plot-perm-pb.R $perm_pb_quasar_file
    """
}

process PLOT_PROP_N_CELLS {
    publishDir "output", pattern: "*.pdf"
    publishDir "output", pattern: "*.tsv"
    publishDir "output/rds", pattern: "*.rds"
    label "high_mem"

    input:
        val perm_pb_quasar_file
        path cells_per_indiv_file
    output:
        tuple path("prop-n-cells-plot.pdf"), path("prop-n-cells.tsv")
        path "prop-n-cells-plot.rds", emit: figure4
        tuple path("prop-n-cells-nz10-plot.pdf"), path("prop-n-cells-nz10.tsv")
        path "prop-n-cells-nz10-plot.rds"

    script:
    """
    plot-prop-n-cells.R $perm_pb_quasar_file $cells_per_indiv_file
    """
}

process PLOT_PERM_GLOBAL {
    publishDir "output"
    label "high_mem"

    input: val perm_pb_quasar_file
    output: tuple path("perm-global-pb-overall-int-plot.pdf"), path("perm-global-pb-overall-int-main-plot.pdf")

    script:
    """
    plot-perm-global.R $perm_pb_quasar_file
    """
}

process PLOT_PERM_INT {
    publishDir "output"
    label "high_mem"

    input: val perm_pb_quasar_file
    output: tuple path("perm-int-pb-overall-int-plot.pdf"), path("perm-int-pb-overall-int-main-plot.pdf")

    script:
    """
    plot-perm-int.R $perm_pb_quasar_file
    """
}

process PLOT_PERM_GWAS {
    publishDir "output"
    label "high_mem"

    input: 
      val perm_gwas_sc_quasar_file
      val perm_gwas_pb_quasar_file
    output:
      tuple path("perm-gwas-overall-plot.pdf"), path("perm-gwas-overall-plot.tsv")
      path "perm-gwas-overall-plot.rds", emit: trans_figure
    
    script:
    """
    plot-perm-gwas.R $perm_gwas_sc_quasar_file $perm_gwas_pb_quasar_file
    """

}

process PLOT_INT_OUTPUT {
    publishDir "output"
    label "high_mem"

    input: val perm_pb_quasar_file
    output: path("int-res-egenes.tsv")

    script:
    """
    plot-int-output.R $perm_pb_quasar_file
    """
}

process PLOT_PERM_SC_INT_GLOBAL {
    publishDir "output", pattern: "*.pdf"
    publishDir "output/rds", pattern: "*.rds"
    label "high_mem"

    input: val perm_sc_quasar_file
    output:
    tuple path("perm-sc-int-global-plot.pdf"), path("perm-sc-int-global-main-plot.pdf")
    path "perm-sc-int-global-qq.rds", emit: qq

    script:
    """
    plot-perm-sc-int-global.R $perm_sc_quasar_file
    """
}

process PLOT_PERM_SC_INT {
    publishDir "output", pattern: "*.pdf"
    publishDir "output/rds", pattern: "*.rds"
    label "high_mem"

    input: val perm_sc_quasar_file
    output:
    tuple path("perm-sc-int-plot.pdf"), path("perm-sc-int-main-plot.pdf")
    path "perm-sc-int-qq.rds", emit: qq

    script:
    """
    plot-perm-sc-int.R $perm_sc_quasar_file
    """
}

process PLOT_PERM_SC_INT_WITHIN {
    publishDir "output", pattern: "*.pdf"
    publishDir "output/rds", pattern: "*.rds"
    label "high_mem"

    input: val perm_sc_quasar_file
    output:
    tuple path("perm-sc-int-within-plot.pdf"), path("perm-sc-int-within-main-plot.pdf")
    path "perm-sc-int-within-qq.rds", emit: qq

    script:
    """
    plot-perm-sc-int-within.R $perm_sc_quasar_file
    """
}

process PLOT_PERM_SC_INT_LOGCOUNT_BINS {
    publishDir "output"
    label "high_mem"

    input: val perm_sc_quasar_file
    output: tuple path("perm-sc-int-logcount-bins-plot.pdf"),
                 path("perm-sc-int-logcount-bins-main-plot.pdf")

    script:
    """
    plot-perm-sc-int-logcount-bins.R $perm_sc_quasar_file
    """
}

process PLOT_PERM_SC_ALL {
    publishDir "output", pattern: "*.pdf"
    publishDir "output/rds", pattern: "*.rds"
    label "high_mem"

    input: path qq_rds_files
    output:
        tuple path("perm-sc-all-int-plot.pdf"),
              path("perm-sc-all-main-plot.pdf")
        path "perm-sc-all-int-plot.rds", emit: figure5

    script:
    """
    plot-perm-sc-all.R $qq_rds_files
    """
}

process PLOT_PERM_SC_GROUPED {
    publishDir "output", pattern: "*.pdf"
    publishDir "output/rds", pattern: "*.rds"
    label "high_mem"

    input:
    val perm_sc_quasar_file
    val prefix
    output:
    path("${prefix}-*-plot.pdf")
    path("${prefix}-qq.rds", emit: qq)

    script:
    """
    plot-perm-sc-grouped.R $perm_sc_quasar_file $prefix
    """
}

process PLOT_GROUPED_SC_OUTPUT {
    label "high_mem"
    publishDir "output"

    input: val sc_quasar_file
    output: tuple path("grouped-sc-output-*-linear-egenes-plot.pdf"),
                 path("grouped-sc-output-*-acat-egenes-plot.pdf"),
                 path("grouped-sc-output-het-vs-linear-plot.pdf"),
                 path("grouped-sc-output-gws-leads.tsv")

    script:
    """
    plot-grouped-sc-output.R $sc_quasar_file
    """
}

process PLOT_QUASAR_VS_CASTIE {
    label "high_mem"
    publishDir "output", pattern: "*.{pdf,tsv}"
    publishDir "output/rds", pattern: "*.rds"

    input:
        val sc_quasar_file
        val castie_file
    output:
        tuple path("quasar-vs-castie-scatter-plot.pdf"),
              path("quasar-vs-castie-upset-plot.pdf"),
              path("quasar-vs-castie-egenes.tsv")
        path "quasar-vs-castie-upset-plot.rds", emit: figure5

    script:
    """
    plot-quasar-vs-castie.R $sc_quasar_file $castie_file
    """
}

process PLOT_QUASAR_VS_GROUPED {
    label "high_mem"
    publishDir "output", pattern: "*.{pdf,tsv}"

    input: val sc_quasar_file
    output:
        tuple path("quasar-vs-grouped-scatter-plot.pdf"),
              path("quasar-vs-grouped-upset-plot.pdf"),
              path("quasar-vs-grouped-egenes.tsv")

    script:
    """
    plot-quasar-vs-grouped.R $sc_quasar_file
    """
}

process PLOT_QUASAR_VS_COARSEN {
    label "high_mem"
    publishDir "output", pattern: "*.{pdf,tsv}"

    input: val sc_quasar_file
    output:
        tuple path("quasar-vs-coarsen.pdf"),
              path("quasar-vs-coarsen-egenes.tsv"),
              path("quasar-vs-coarsen-lead-snps.tsv"),
              path("quasar-vs-coarsen-walltime.tsv")

    script:
    """
    plot-quasar-vs-coarsen.R $sc_quasar_file
    """
}

process PLOT_GROUPED_INT_TIME {
    publishDir "output"

    input: val sc_quasar_file
    output: path("grouped-int-time-plot.pdf")

    script:
    """
    plot-grouped-int-time.R $sc_quasar_file
    """
}

process PLOT_SC_PGLMM_VS_LMM {
    label "high_mem"
    publishDir "output", pattern: "*.pdf"
    publishDir "output/rds", pattern: "*.rds"

    input: val sc_quasar_file
    output:
        path "sc-pglmm-vs-lmm-plot.pdf"
        path "sc-pglmm-vs-lmm-plot.rds", emit: pglmm_lmm

    script:
    """
    plot-sc-pglmm-vs-lmm.R $sc_quasar_file
    """
}

process PLOT_PB_LM_VS_SC_PGLMM_EGENES {
    label "high_mem"
    publishDir "output"

    input:
        val pb_quasar_file
        val sc_quasar_file
        path annot_bed
    output:
        tuple path("pb-lm-vs-sc-pglmm-tss-distance-plot.pdf"),
              path("pb-lm-vs-sc-pglmm-pb-mean-plot.pdf"),
              path("pb-lm-vs-sc-pglmm-egenes.tsv")

    script:
    """
    plot-pb-lm-vs-sc-pglmm-egenes.R $pb_quasar_file $sc_quasar_file $annot_bed
    """
}

process PLOT_ABLATE_DONOR_TOTALS {
    label "high_mem"
    publishDir "output"

    input: val sc_quasar_file
    output: tuple path("ablate-donor-totals-plot.pdf"),
                  path("ablate-donor-totals-time-plot.pdf"),
                  path("ablate-donor-totals-na-plot.pdf")

    script:
    """
    plot-ablate-donor-totals.R $sc_quasar_file
    """
}

process PLOT_SC_INT_FIGURES {
    publishDir "output"

    input: tuple val(info), val(example), path(sc_covs), path(sc_logcounts), path(genotype_dosages)
    output: path("sc-int-figure-${example.gene_symbol}.pdf")

    script:
    """
    plot-sc-int-figures.R "$sc_covs" "$sc_logcounts" "$genotype_dosages" \\
        "${example.feature_id}" "${example.snp_id}" "${example.gene_symbol}" "${example.int_cov}"
    """
}

process PLOT_METACELL_OUTPUT {
    label "high_mem"
    publishDir "output"

    input:
        val sc_quasar_file
        val seacells_file
    output: path("metacell-output-sizes-plot.pdf")

    script:
    """
    plot-metacell-output.R $sc_quasar_file $seacells_file
    """
}

process PLOT_SC_INT_OUTPUT {
    label "high_mem"
    publishDir "output"

    input:
        val sc_quasar_file
        val castie_file
        path gene_map
    output: path("sc-int-eqtl-hits.tsv")

    script:
    """
    plot-sc-int-output.R $gene_map $sc_quasar_file $castie_file
    """
}

process PLOT_SCT_COUNTS_EGENE_UPSET {
    publishDir "output"

    input: path hits
    output: path("sct-counts-egene-upset.pdf")

    script:
    """
    plot-sct-counts-egene-upset.R $hits
    """
}

process PLOT_QUASAR_SC_INT_OUTPUT {
    label "high_mem"
    publishDir "output"

    input:
      val sc_quasar_file
      path gene_map
    output: path("quasar-sc-int-eqtl-hits.tsv")

    script:
    """
    plot-sc-int-output.R $gene_map $sc_quasar_file
    mv sc-int-eqtl-hits.tsv quasar-sc-int-eqtl-hits.tsv
    """
}

process PLOT_GWAS_OUTPUT {
    publishDir "output"

    input: 
      val sc_quasar_gwas_file
      val pb_quasar_gwas_file
    output: path("gwas-sig-counts-plot.pdf")

    script:
    """
    plot-gwas-output.R $sc_quasar_gwas_file $pb_quasar_gwas_file
    """
}

process PLOT_TRANS_QTL {
    publishDir "output"
    label "high_mem"

    input:
        val pb_quasar_gwas_file
        val sc_quasar_gwas_file
        path annot_bed
        path gene_map
    output:
        tuple path("trans-discovery-counts-plot.pdf"),
              path("trans-discovery-counts-plot.tsv"),
              path("trans-time-p_glmm_id-vs-sc-plot.pdf"),
              path("trans-time-p_glmm_id-vs-sc-plot.tsv"),
              path("trans-p_glmm_id-hits.tsv")
        path "trans-discovery-counts-plot.rds", emit: trans_figure

    script:
    """
    plot-trans-qtl.R $pb_quasar_gwas_file $sc_quasar_gwas_file $annot_bed $gene_map
    """
}

process PLOT_TRANS_FIGURE {
    publishDir "output"

    input:
        path discovery_plot
        path perm_plot
        path forest_plot
    output:
        path "trans-overall-plot.pdf"

    script:
    """
    plot-trans-figure.R "$discovery_plot" "$perm_plot" "$forest_plot"
    """
}

process PLOT_CIITA_LOCUS {
    publishDir "output"

    input:
        tuple path(region_files), path(ld_file)
        path genes
        path gtf
    output:
        tuple path("ciita-trans-forest-plot.pdf"),
              path("ciita-trans-forest-plot.tsv"),
              path("ciita-locus-zoom-plot.pdf")
        path "ciita-trans-forest-plot.rds", emit: forest_plot
        path "ciita-locus-zoom-plot.rds", emit: locus_plot

    script:
    """
    plot-ciita-locus.R $genes $gtf "${params.ciita_region}" "${params.ciita_lead_snp}" $ld_file $region_files
    """
}

process PLOT_IRF5_LOCUS {
    publishDir "output"

    input:
        path pb_quasar_file
        path sc_quasar_file
        path gtf
        path gwas_tsv
        path bim
        path ld_file
    output:
        tuple path("irf5-locus-zoom-plot.pdf"),
              path("irf5-locus-zoom-plot.tsv")
        path "irf5-locus-zoom-plot.rds", emit: locus_plot

    script:
    """
    plot-irf5-locus.R $pb_quasar_file $sc_quasar_file $gtf $gwas_tsv $bim "${params.irf5_region}" "${params.irf5_lead_snp}" $ld_file
    """
}

process PLOT_PC_GWAS_OUTPUT {
    label "high_mem"
    publishDir "output"

    input:
        val pc_gwas_file
        val pc_sc_gwas_file
    output:
        tuple path("pc-gwas-B_IN-plot.pdf"),
        path("pc-gwas-CD4_NC-plot.pdf"),
        path("pc-gwas-lmm_sc-B_IN-plot.pdf"),
        path("pc-gwas-lmm_sc-CD4_NC-plot.pdf"),
        path("pc-gwas-gws-leads.tsv")

    script:
    """
    plot-pc-gwas-output.R $pc_gwas_file $pc_sc_gwas_file
    """
}

process PLOT_PC_GWAS_COMPARISON {
    publishDir "output"

    input:
        val pc_gwas_file
        val pc_sc_gwas_file
    output:
        tuple path("time-pc-gwas-plot.pdf"),
              path("power-pc-gwas-plot.pdf")

    script:
    """
    plot-pc-gwas-comparison.R $pc_gwas_file $pc_sc_gwas_file
    """
}

process PLOT_PVALUE_SCATTER {
    publishDir "output"
    label "high_mem"

    input:
      val pb_quasar_file
      val sc_quasar_file

    output: path("pvalue-scatter.pdf")

    script:
    """
    plot-pvalue-scatter.R $pb_quasar_file $sc_quasar_file
    """
}

process PLOT_ZSCORE_SCATTER {
    publishDir "output"
    label "high_mem"

    input:
      val pb_quasar_file
      val sc_quasar_file
      val saigeqtl_file

    output:
      path("zscore-scatter-B_IN.pdf")
      path("zscore-scatter-saigeqtl-B_IN.pdf")

    script:
    """
    plot-zscore-scatter.R $pb_quasar_file $sc_quasar_file $saigeqtl_file
    """
}

process PLOT_CONCORDANCE_SCATTER {
    publishDir "output", pattern: "*.pdf"
    publishDir "output/rds", pattern: "*.rds"
    label "high_mem"

    input:
        val pb_quasar_file
        val sc_quasar_file
        val saigeqtl_file
    output:
        path("concordance-saigeqtl-p_glmm_sc-scatter.pdf")
        path("concordance-lm-p_glmm_sc-scatter.pdf"), optional: true
        path("concordance-p_glmm_id-p_glmm_sc-scatter.pdf"), optional: true
        path "concordance-saigeqtl-p_glmm_sc-scatter.rds", emit: figure2
        path("concordance-lm-p_glmm_sc-scatter.rds"), optional: true
        path("concordance-p_glmm_id-p_glmm_sc-scatter.rds"), optional: true, emit: figure3

    script:
    """
    plot-concordance-scatter.R $pb_quasar_file $sc_quasar_file $saigeqtl_file
    """
}

process PLOT_MAIN_VS_INT {
    publishDir "output"
    label "high_mem"

    input: val sc_quasar_file

    output: path("main-vs-int-*-plot.pdf")

    script:
    """
    plot-main-vs-int.R $sc_quasar_file
    """
}

process PLOT_SCPC_PERM {
    publishDir "output"
    label "high_mem"

    input: val scpc_perm_file
    output: path("scpc-perm-qq.pdf")

    script:
    """
    plot-scpc-perm.R $scpc_perm_file
    """
}

process PLOT_SCPC_INT_OUTPUT {
    publishDir "output"
    label "high_mem"

    input:
        val sc_quasar_file
        path gene_map
    output:
        path("scpc-int-egenes.tsv")
        path("scpc-int-egenes-plot.pdf")

    script:
    """
    plot-scpc-int-output.R $sc_quasar_file $gene_map
    """
}

process PLOT_CONTEXT_TIME {
    publishDir "output", pattern: "*.pdf"
    publishDir "output", pattern: "*.tsv"
    publishDir "output/rds", pattern: "*.rds"
    label "high_mem"

    input:
        val sc_quasar_file
        val castie_file
    output:
        path("time-context-plot.pdf")
        path "time-context-plot.rds", emit: figure5
        path("time-context-walltime.tsv")

    script:
    """
    plot-int-time.R $sc_quasar_file $castie_file
    """
}

process PLOT_QUASAR_INT_TIME {
    publishDir "output"
    label "high_mem"

    input: val sc_quasar_file
    output: path("quasar-time-int-plot.pdf")

    script:
    """
    plot-int-time.R $sc_quasar_file
    mv time-int-plot.pdf quasar-time-int-plot.pdf
    """
}

process PLOT_TIME {
    publishDir "output", pattern: "*.pdf"
    publishDir "output", pattern: "*.tsv"
    publishDir "output/rds", pattern: "*.rds"

    input:
        val pb_quasar_file
        val sc_quasar_file
        val saigeqtl_file
    output: tuple path("time-quasar-plot.pdf"),
        path("time-method-comparison-plot.pdf"),
        path("time-frac-plot.pdf"),
        path("time-saigeqtl-vs-quasar-example-celltypes-plot.pdf"),
        path("time-p_glmm_sc-vs-lmm_sc-all-celltypes-plot.pdf"),
        path("time-lm-p_glmm_id-p_glmm_sc-example-celltypes-plot.pdf"),
        path("time-quasar-plot.tsv"),
        path("time-method-comparison-plot.tsv"),
        path("time-frac-plot.tsv"),
        path("time-saigeqtl-vs-quasar-example-celltypes-plot.tsv"),
        path("time-p_glmm_sc-vs-lmm_sc-all-celltypes-plot.tsv"),
        path("time-lm-p_glmm_id-p_glmm_sc-example-celltypes-plot.tsv")
    path "time-saigeqtl-vs-quasar-example-celltypes-plot.rds", emit: figure2
    path "time-p_glmm_sc-vs-lmm_sc-all-celltypes-plot.rds", emit: pglmm_lmm

    script:
    """
    plot-time.R $pb_quasar_file $sc_quasar_file $saigeqtl_file
    """
}

process PLOT_FIGURE_2 {
    publishDir "output"

    input:
        path perm_plot
        path concordance_plot
        path power_plot
        path time_plot
    output:
        path "figure-2.pdf"

    script:
    """
    plot-figure-2.R $perm_plot $concordance_plot $power_plot $time_plot
    """
}

process PLOT_FIGURE_3 {
    publishDir "output"

    input:
        path power_plot
        path concordance_plot
        path irf5_plot
        path locus_plot
    output:
        path "figure-3.pdf"

    script:
    """
    plot-figure-3.R "$power_plot" "$concordance_plot" "$irf5_plot" "$locus_plot"
    """
}

process PLOT_FIGURE_4 {
    publishDir "output"

    input:
        path bin_plot
    output:
        path "figure-4.pdf"

    script:
    """
    plot-figure-4.R "$bin_plot"
    """
}

process PLOT_MAIN_INT_EGENE_VENN {
    publishDir "output", pattern: "*.pdf"
    publishDir "output/rds", pattern: "*.rds"
    label "high_mem"

    input: val sc_quasar_file
    output:
        path "main-int-egene-venn.pdf"
        path "main-int-egene-venn.rds", emit: figure5

    script:
    """
    plot-main-int-egene-venn.R $sc_quasar_file
    """
}

process PLOT_FIGURE_5 {
    publishDir "output"

    input:
        path interaction_plot
        path time_plot
        path venn_plot
    output:
        path "figure-5.pdf"

    script:
    """
    plot-figure-5.R "$interaction_plot" "$time_plot" "$venn_plot"
    """
}

process PLOT_SC_PGLMM_VS_LMM_FIGURE {
    publishDir "output"

    input:
        path scatter_plot
        path power_plot
        path time_plot
    output:
        path "sc-pglmm-vs-lmm-figure.pdf"

    script:
    """
    plot-sc-pglmm-vs-lmm-figure.R $scatter_plot $power_plot $time_plot
    """
}

process PLOT_TIME_QUASAR {
    publishDir "output"

    input:
        val pb_quasar_file
        val sc_quasar_file
    output:
        path "p_glmm-speed-all-celltypes-plot.pdf"
        path "p_glmm-speed-all-celltypes-plot.tsv"

    script:
    """
    plot-time-quasar.R $pb_quasar_file $sc_quasar_file
    """
}

process PLOT_CONCORDANCE_UPSET {
    publishDir "output"

    input:
        val pb_quasar_file
        val sc_quasar_file
    output: tuple path("concordance-upset-plot.pdf"),
        path("concordance-lm-p_glmm_sc-upset-plot.pdf")

    script:
    """
    plot-concordance-upset.R $pb_quasar_file $sc_quasar_file
    """
}

process PLOT_ONEK1K_EGENE_UPSET {
    label "high_mem"
    publishDir "output"

    input:
        val pb_quasar_file
        val sc_quasar_file
    output:
        path("onek1k-egene-lm-nb_glm-p_glmm_sc-upset-plot.pdf")
        path("onek1k-lm-egenes-recovered-by-p_glmm_sc.tsv")

    script:
    """
    plot-onek1k-egene-upset.R $pb_quasar_file $sc_quasar_file
    """
}

process PLOT_UNIQUE_SC_EGENES {
    publishDir "output"
    label "high_mem"

    input:
        val pb_quasar_file
        val sc_quasar_file
    output:
        path("unique-p-glmm-egenes.tsv")

    script:
    """
    plot-unique-sc-egenes.R $pb_quasar_file $sc_quasar_file
    """
}

process PLOT_UNIQUE_SC_EGENE_FIGURES {
    publishDir "output"
    label "high_mem"

    input:
        tuple val(info), path(leads_tsv), path(sc_logcounts), path(genotype_dosages)
    output:
        path("unique-sc-egene-figures-${info.cell_type}.pdf")

    script:
    """
    plot-unique-sc-egene-figures.R "$leads_tsv" "$sc_logcounts" "$genotype_dosages" "${info.cell_type}"
    """
}

process PLOT_UNIQUE_PB_EGENES {
    publishDir "output"
    label "high_mem"

    input:
        val pb_quasar_file
        val sc_quasar_file
    output:
        path("unique-lm-egenes.tsv")

    script:
    """
    plot-unique-pb-egenes.R $pb_quasar_file $sc_quasar_file
    """
}

process PLOT_UNIQUE_PB_EGENE_FIGURES {
    publishDir "output"
    label "high_mem"

    input:
        tuple val(info), path(leads_tsv), path(sc_logcounts), path(genotype_dosages)
    output:
        path("unique-pb-egene-figures-${info.cell_type}.pdf")

    script:
    """
    plot-unique-pb-egene-figures.R "$leads_tsv" "$sc_logcounts" "$genotype_dosages" "${info.cell_type}"
    """
}

process PLOT_EGENE_SIG_MODEL {
    publishDir "output"
    label "high_mem"

    input:
        val pb_quasar_file
        val sc_quasar_file
    output:
        tuple path("egene-sig-model-forest-plot.pdf"),
              path("egene-sig-model-logit.tsv")

    script:
    """
    plot-egene-sig-model.R $pb_quasar_file $sc_quasar_file
    """
}

process PLOT_POWER_CELL_FRAC {
    publishDir "output"
    label "high_mem"

    input:
        val pb_quasar_file
        val sc_quasar_file
    output:
        path("power-cell-frac-plot.pdf")

    script:
    """
    plot-power-cell-frac.R $pb_quasar_file $sc_quasar_file
    """
}

process PLOT_CELL_SUBSAMPLE_TIME {
    publishDir "output"

    input:
        val pb_quasar_file
        val sc_quasar_file
    output:
        path("time-cell-subsample-plot.pdf")

    script:
    """
    plot-cell-subsample-time.R $pb_quasar_file $sc_quasar_file
    """
}

process PLOT_DONOR_SUBSAMPLE_TIME {
    publishDir "output"

    input:
        val pb_quasar_file
        val sc_quasar_file
    output:
        path("time-donor-subsample-plot.pdf")

    script:
    """
    plot-donor-subsample-time.R $pb_quasar_file $sc_quasar_file
    """
}

process PLOT_TIME_NCELLS_SCATTER {
    publishDir "output"

    input:
        val pb_quasar_file
        val sc_quasar_file
        path cluster_sizes_file
    output:
        path("time-ncells-scatter-plot.pdf")

    script:
    """
    plot-time-ncells-scatter.R $pb_quasar_file $sc_quasar_file $cluster_sizes_file
    """
}

process PLOT_POWER_COUNT_FRAC {
    publishDir "output"
    label "high_mem"

    input:
        val pb_quasar_file
        val sc_quasar_file
    output:
        tuple path("power-count-frac-counts-plot.pdf"),
              path("power-count-frac-recall-plot.pdf")

    script:
    """
    plot-power-count-frac.R $pb_quasar_file $sc_quasar_file
    """
}

process PLOT_POWER_DONOR_FRAC {
    publishDir "output", pattern: "*.pdf"
    publishDir "output/rds", pattern: "*.rds"
    label "high_mem"

    input:
        val pb_quasar_file
        val sc_quasar_file
    output:
        path("power-donor-frac-plot.pdf")
        path("power-donor-frac-plot.rds"), emit: figure

    script:
    """
    plot-power-donor-frac.R $pb_quasar_file $sc_quasar_file
    """
}

process PLOT_DONOR_FIGURE {
    publishDir "output"

    input:
        path perm_plot
        path power_plot
    output:
        path "donor-figure.pdf"

    script:
    """
    plot-donor-figure.R $perm_plot $power_plot
    """
}

process PLOT_POWER_BOTH_FRAC {
    publishDir "output"
    label "high_mem"

    input:
        val pb_quasar_file
        val sc_quasar_file
    output:
        path "power-both-frac-heatmap.pdf"

    script:
    """
    plot-power-both-frac.R $pb_quasar_file $sc_quasar_file
    """
}

process PLOT_POWER_GENE_PROP {
    publishDir "output"
    label "high_mem"

    input:
        val pb_quasar_file
        val sc_quasar_file
    output:
        tuple path("power-gene-prop-sc-mean-plot.pdf"),
              path("power-gene-prop-sc-var-plot.pdf"),
              path("power-gene-prop-sc-cv-plot.pdf"),
              path("power-gene-prop-sc-non-zero-frac-plot.pdf"),
              path("power-gene-prop-pb-mean-plot.pdf"),
              path("power-gene-prop-pb-var-plot.pdf"),
              path("power-gene-prop-pb-cv-plot.pdf"),
              path("power-gene-prop-pb-non-zero-frac-plot.pdf")

    script:
    """
    plot-power-gene-prop.R $pb_quasar_file $sc_quasar_file
    """
}

process PLOT_CLUMPED {
    publishDir "output"

    input:
        val pb_clumped_file
        val sc_clumped_file
    output: tuple path("clumped-n-signals-plot.pdf"),
        path("clumped-multi-signal-plot.pdf"),
        path("clumped-n-independent-eqtls-plot.pdf")

    script:
    """
    plot-clumped.R $pb_clumped_file $sc_clumped_file
    """
}

process COMPUTE_GENE_PROPERTIES {
    label "high_mem"

    input: tuple val(info), val(adata), path(anno_file)
    output: tuple val(info), path("${info.dataset}-${info.cell_type}-gene-properties.tsv")

    script:
    """
    compute-gene-properties.py "${info.cell_type}" "${info.cell_frac}" "${info.indiv_frac}" "$adata" "$anno_file" "${info.min_n_cells}" "${info.count_frac}"
    mv "${info.cell_type}-gene-properties.tsv" "${info.dataset}-${info.cell_type}-gene-properties.tsv"
    """
}

process COMPUTE_GENE_FILTER_STATS {
    conda "$projectDir/envs/scanpy.yaml"
    label "high_mem"
    publishDir "output"

    input: tuple val(dataset), val(adata), path(anno_file)
    output:
        tuple val(dataset),
            path("${dataset}-gene-filter-stats.tsv"),
            path("${dataset}-gene-filter-donor-summary.tsv")

    script:
    """
    compute-gene-filter-stats.py "$adata" "$anno_file"
    mv gene-filter-stats.tsv "${dataset}-gene-filter-stats.tsv"
    mv gene-filter-donor-summary.tsv "${dataset}-gene-filter-donor-summary.tsv"
    """
}

process PLOT_GENE_PROPERTIES {
    publishDir "output"

    input: val gene_properties_file
    output: tuple path("sc-non-zero-frac-vs-pb-non-zero-frac-plot.pdf"), 
      path("sc-non-zero-frac-bin-gene-counts-plot.pdf"), 
      path("sc-non-zero-frac-vs-sc-mean-plot.pdf")

    script: 
    """
    plot-gene-properties.R "$gene_properties_file"
    """
}

process PLOT_GENE_FILTER_INTERSECTION {
    publishDir "output"

    input:
        path gene_filter_stats
        path gene_filter_donor_summary
    output:
        tuple path("gene-filter-n-genes-retained-plot.pdf"),
            path("gene-filter-donors-retained-plot.pdf")

    script:
    """
    plot-gene-filter-intersection.R "$gene_filter_stats" "$gene_filter_donor_summary"
    """
}

process SUMMARISE_CLUSTER_EXPRESSION {
    publishDir "output"

    input:
        path gene_properties_file
        path cluster_sizes
    output:
        path "cluster-expression-summary.tsv"

    script:
    """
    summarise-cluster-expression.R "$gene_properties_file" "$cluster_sizes"
    """
}

process CREATE_EXAMPLE_DATA {
    conda "$projectDir/envs/cli.yaml"
    publishDir "output"

    input: tuple val(info), val(pheno_bed), val(covs), val(anno), val(plink_bed)
    output: tuple path("sc-pheno-n100.tsv"), path("example-anno.tsv")

    script:
    def prefix = "${plink_bed.getParent().toString() + '/' + plink_bed.getSimpleName()}"
    """ 
    awk '{print \$2}' ${prefix}.fam | head -n 100 > first_100_ids.txt
    plink2 --bfile $prefix --keep first_100_ids.txt --make-bed --out chr22-n100
    make-example-data.R first_100_ids.txt "$pheno_bed" "$anno"
    """
}

process EXTRACT_FINNGEN_HITS {
    input:
        path finngen_dir
    output:
        path "finngen-gws-hits.tsv"

    script:
    """
    extract-finngen-hits.sh ${finngen_dir} finngen-gws-hits.tsv
    """
}

process BUILD_FINNGEN_WINDOWS {
    conda "$projectDir/envs/r-tidy.yaml"

    input:
        path finngen_dir
        path hits_tsv
    output:
        path("finngen-windows-hg38.tsv"), emit: tsv
        path("finngen-windows-hg38.bed"), emit: bed

    script:
    """
    finngen-gws-windows.R ${finngen_dir} ${hits_tsv}
    """
}

process TABIX_FINNGEN_WINDOWS {
    conda "$projectDir/envs/htslib.yaml"

    input:
        path finngen_dir
        path windows_tsv
    output:
        path "gwas-windows.tsv"

    script:
    """
    tabix-finngen-windows.sh ${finngen_dir} ${windows_tsv} gwas-windows.tsv
    """
}

process LIFT_OVER {
    conda "$projectDir/envs/liftover.yaml"

    input:
        path bed
        path chain
    output:
        path "lifted.bed"

    script:
    """
    liftOver ${bed} ${chain} lifted.bed unmapped.bed
    """
}

process SPLIT_GWAS_BY_PHENO {
    input:
        path gwas_tsv
        path windows_tsv
    output:
        path "gwas-by-pheno/*.tsv"

    script:
    """
    split-gwas-by-pheno.sh ${gwas_tsv} ${windows_tsv} gwas-by-pheno
    """
}

process RUN_COLOC {
    conda "$projectDir/envs/coloc.yaml"
    label "coloc"
    tag "${method} ${cell_type} ${phenocode}"

    input:
        tuple val(method), val(cell_type), val(phenocode), path(gwas_tsv),
              path(pb_quasar_file), path(sc_quasar_file),
              path(annot_bed), path(windows_tsv), path(lifted_bed)
    output:
        path "${method}-${cell_type}-${phenocode}-coloc.tsv"

    script:
    def out = "${method}-${cell_type}-${phenocode}-coloc.tsv"
    """
    run-coloc.R ${pb_quasar_file} ${sc_quasar_file} ${annot_bed} ${windows_tsv} ${lifted_bed} ${gwas_tsv} ${cell_type} ${method} ${phenocode} ${out}
    """
}

process SUMMARISE_COLOC {
    publishDir "output", pattern: "*.{pdf,tsv}"
    publishDir "output/rds", pattern: "*.rds"
    conda "$projectDir/envs/coloc.yaml"

    input:
        path results
    output:
        path "coloc-results.tsv"
        path "coloc-summary.tsv"
        path "coloc-summary.pdf"
        path "coloc-upset-plot.pdf"
        path "coloc-celltype-trait-heatmap.pdf"
        path "coloc-overall.pdf"
        path "coloc-upset-plot.rds", emit: figure3

    script:
    """
    summarise-coloc.R ${results}
    """
}

process PLOT_TREMOR_TENSORQTL {
    publishDir "output"
    label "high_mem"

    input:
        path samples
        path summaries
    output:
        path("tremor-lm-vs-tensorqtl.pdf")
        path("tremor-lm-vs-tensorqtl-summary.tsv")

    script:
    """
    plot-tremor-tensorqtl.R $samples $summaries
    """
}

process PLOT_TREMOR_POWER_QUASAR {
    publishDir "output"

    input:
        val pb_quasar_file
        val sc_quasar_file
    output:
        path "tremor-power-quasar-comparison-plot.pdf"

    script:
    """
    plot-tremor-power-quasar.R $pb_quasar_file $sc_quasar_file
    """
}

process PLOT_TREMOR_PERM_NZ_FRAC {
    label "high_mem"
    publishDir "output"

    input:
        val perm_sc_quasar_file
        val perm_pb_quasar_file
    output:
        path "tremor-perm-nz-frac-*-plot.pdf"

    script:
    """
    plot-tremor-perm-nz-frac.R $perm_sc_quasar_file $perm_pb_quasar_file
    """
}

process PLOT_DATASET_QC {
    publishDir "output"
    label "high_mem"

    input:
        path cell_counts
        path cells_per_indiv
        path zero_frac
    output:
        path("dataset-qc.pdf")

    script:
    """
    plot-dataset-qc.R $cell_counts $cells_per_indiv $zero_frac
    """
}

process PLOT_MAF {
    publishDir "output"
    label "mega_mem"

    input:
        val pb_quasar_file
        val sc_quasar_file
    output:
        tuple path("maf-plot.pdf"),
              path("maf-leads.tsv")

    script:
    """
    plot-maf.R $pb_quasar_file $sc_quasar_file
    """
}

process PLOT_SLINGSHOT {
    publishDir "output"

    input: tuple val(info), path(plot_data)
    output:
        tuple path("${info.dataset}-${info.cell_type}-slingshot.pdf"),
            path("${info.dataset}-${info.cell_type}-slingshot-celltype.pdf")

    script:
    """
    plot-slingshot.R "$plot_data" "${info.cell_type}"
    mv "${info.cell_type}-slingshot.pdf" "${info.dataset}-${info.cell_type}-slingshot.pdf"
    mv "${info.cell_type}-slingshot-celltype.pdf" "${info.dataset}-${info.cell_type}-slingshot-celltype.pdf"
    """
}

process PLOT_SLINGSHOT_SEED {
    publishDir "output"

    input: tuple val(info), val(seed), path(plot_data)
    output:
        tuple path("${info.dataset}-${info.cell_type}-seed${seed}-slingshot.pdf"),
            path("${info.dataset}-${info.cell_type}-seed${seed}-slingshot-celltype.pdf")

    script:
    """
    plot-slingshot.R "$plot_data" "${info.cell_type}"
    mv "${info.cell_type}-slingshot.pdf" "${info.dataset}-${info.cell_type}-seed${seed}-slingshot.pdf"
    mv "${info.cell_type}-slingshot-celltype.pdf" "${info.dataset}-${info.cell_type}-seed${seed}-slingshot-celltype.pdf"
    """
}

process TABULATE_PT_SEED_EGENES {
    label "nano"
    publishDir "output"

    input:
        path manifest
        path gene_map
    output:
        tuple path("pseudotime-seed-egenes.tsv"),
              path("pseudotime-seed-egenes.pdf")

    script:
    """
    tabulate-pt-seed-egenes.R $manifest $gene_map
    """
}
