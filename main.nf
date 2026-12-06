#!/usr/bin/env nextflow

include { 
    EXTRACT_INDIV_IDS ; FILTER_VCF ; CONVERT_VCF_TO_BED ; 
    PRUNE_SNPS ; CONCAT_BED_FILES ; EXTRACT_GENOTYPES ;
    EXTRACT_GENOTYPES as EXTRACT_GENOTYPES_PB_UNIQUE ;
    COMPUTE_SC_COUNTS ; COMPUTE_SC_SCT_COUNTS ; COMPUTE_SC_LOGCOUNTS ; EXTRACT_SC_LOGCOUNTS ;
    EXTRACT_SC_LOGCOUNTS as EXTRACT_SC_LOGCOUNTS_PB_UNIQUE ;
    COMPUTE_PB_COUNTS ; 
    COMPUTE_CLUSTER_SIZES ; SUMMARISE_DATASET_QC ;
    COMPUTE_PB_EXPR_COVS ; COMPUTE_SC_EXPR_COVS ; 
    COMPUTE_GENOTYPE_PCS ; CREATE_ANNOT_BED ; COMPUTE_PB_LOGCOUNTS ; COMPUTE_PB_TMM_INT ; 
    COMPUTE_PB_N_CELLS ;
    CREATE_GRM ; PREPARE_SLINGSHOT_ADATA ; PREPARE_SEACELLS_ADATA ; 
    RUN_SLINGSHOT ; JOIN_SC_INT_COVS ; JOIN_PB_INT_COVS ;
    DOWNLOAD_STARCAT_REF ; COMPUTE_STARCAT_COVS ;
    COMPUTE_SC_PC_PHENO ; COMPUTE_SC_PC_SC_PHENO ; COMPUTE_SC_OFFSETS ;
    EXTRACT_GENE_MAP
} from './modules/preprocess'
include { COLLATE_SAIGEQTL_INPUT ; SAIGE_SUBSET_BED ; EXTRACT_GENES ; 
          EXTRACT_GENES as EXTRACT_CASTIE_GENES ;
          RUN_SAIGEQTL ; CONCAT_SAIGEQTL_TSVS ; COMPUTE_SAIGEQTL_POWER } from './modules/saige-qtl'
include { COLLATE_CASTIE_INPUT ; RUN_CASTIE ; CONCAT_CASTIE_TSVS } from './modules/castie'
include { COMBINE_PB_COVS ; COMBINE_SC_COVS ; FILTER_COVS ;
          ANNOTATE_PHENO ; RUN_QUASAR_PB ; RUN_QUASAR_PB_NB_NO_QUANT ; RUN_QUASAR_PB_LM_CW ; RUN_QUASAR_SC ; 
          RUN_QUASAR_SC_GWAS ; RUN_QUASAR_PB_GWAS ;
          RUN_QUASAR_PB_REGION ; COMPUTE_REGION_LD ;
          RUN_QUASAR_SC_OFFSET ; 
          RUN_QUASAR_GWAS as RUN_PC_GWAS ;
          RUN_QUASAR_SC_PC_GWAS as RUN_PC_SC_GWAS } from './modules/quasar'
include { COMPUTE_CELL_GROUPS ; COMPUTE_SEACELLS } from './modules/cellgroups'
include { FILTER_VARIANTS ;
          FILTER_VARIANTS as FILTER_VARIANTS_SC ;
          FILTER_VARIANTS as FILTER_VARIANTS_PB } from './modules/postprocess'
include { COMPUTE_QUASAR_POWER as COMPUTE_QUASAR_POWER_SC } from './modules/quasar'
include { COMPUTE_QUASAR_POWER as COMPUTE_QUASAR_POWER_PB } from './modules/quasar'
include { COMPUTE_QUASAR_POWER as COMPUTE_QUASAR_POWER_SC_OFFSET } from './modules/quasar'
include { RUN_QUASAR_PB as RUN_QUASAR_PB_PERM } from './modules/quasar'
include { RUN_QUASAR_PB_NB_NO_QUANT as RUN_QUASAR_PB_NB_NO_QUANT_PERM } from './modules/quasar'
include { RUN_QUASAR_PB_LM_CW as RUN_QUASAR_PB_LM_CW_PERM } from './modules/quasar'
include { RUN_QUASAR_SC as RUN_QUASAR_SC_PERM } from './modules/quasar'
include { RUN_QUASAR_PB_GWAS as RUN_QUASAR_PB_GWAS_PERM } from './modules/quasar'
include { RUN_QUASAR_SC_GWAS as RUN_QUASAR_SC_GWAS_PERM } from './modules/quasar'
include { PERMUTE_BED as PERMUTE_BED_GWAS ;
          PERMUTE_BED as PERMUTE_BED_PB ;
          PERMUTE_BED as PERMUTE_BED_SC } from './modules/permute'
include { COMPUTE_GENE_PROPERTIES ; COMPUTE_GENE_FILTER_STATS ; PLOT_SLINGSHOT ;
          PLOT_POWER_QUASAR } from './modules/analysis'
include { COMPUTE_CONVERGENCE as COMPUTE_CONVERGENCE_PB } from './modules/analysis'
include { COMPUTE_CONVERGENCE as COMPUTE_CONVERGENCE_SC } from './modules/analysis'
include {
    BUILD_TREMOR_SAMPLE_MAP ; CONVERT_TREMOR_VCF_TO_BED ; HARMONISE_TREMOR_H5AD ;
    DOWNLOAD_TREMOR_TENSORQTL ; EXTRACT_TREMOR_GENE_MAP ; BUILD_TREMOR_VARIANT_MAP ;
    BUILD_TREMOR_TQTL_COVS ; EXPAND_TREMOR_SC_COVS ; PREPARE_TREMOR_TENSORQTL_COMPARISON
} from './modules/tremor'
include {
    CONVERT_RANDOLPH_SEURAT ; ASSEMBLE_RANDOLPH_H5AD ; CONVERT_RANDOLPH_GENOTYPES ;
    CONVERT_RANDOLPH_ANNOT ; BUILD_RANDOLPH_COVS ; EXPAND_RANDOLPH_SC_COVS
} from './modules/randolph'
include {
    HARMONISE_CYTOIMMGEN_H5AD ; SPLIT_CYTOIMMGEN_PLINK
} from './modules/cytoimmgen'
include { COLLECT_MANIFESTS } from './workflows/manifests'
include { RUN_PLOTS } from './workflows/plotting'
include { PT_SEEDS } from './workflows/pt_seeds'
include { CYTOIMMGEN_QTL } from './workflows/cytoimmgen'
include { PERM_INTERACTIONS } from './workflows/perm_interactions'
include { COARSEN_INTERACTION } from './workflows/coarsen_interaction'

workflow {

    def active_datasets = (params.datasets instanceof List)
        ? params.datasets.collect { it.toString() }
        : params.datasets.toString().split(',').collect { it.trim() }.findAll { it }

    active_datasets.each { name ->
        if (!params.dataset_configs.containsKey(name)) {
            error "Unknown dataset '${name}'. Available: ${params.dataset_configs.keySet().join(', ')}"
        }
        if (name != "randolph" && !params.dataset_configs[name].annot_bed_url) {
            error "dataset_configs.${name} is missing annot_bed_url"
        }
    }
    def active_configs = params.dataset_configs.findAll { name, dcfg -> name in active_datasets }
    def wants_randolph = "randolph" in active_datasets
    def is_randolph_dataset = { ds -> ds.toString().startsWith("randolph_") }
    def randolph_condition = { ds ->
        def s = ds.toString()
        s.endsWith("_flu") ? "flu" : "NI"
    }

    // Expand --datasets randolph into condition strata used as dataset keys.
    def stratum_configs = [:]
    active_configs.each { name, dcfg ->
        if (name == "randolph") {
            ["NI", "flu"].each { cond ->
                stratum_configs["randolph_${cond}"] = dcfg + [
                    condition: cond,
                    parent_dataset: "randolph",
                ]
            }
        } else {
            stratum_configs[name] = dcfg + [condition: null, parent_dataset: name]
        }
    }

    // Joint cell × individual fraction grid for CD4_NC power heatmap.
    def joint_fracs = [0.1d, 0.25d, 0.5d, 0.75d, 1.0d]
    def is_joint_both_frac = { info -> info.joint_both_frac == true }
    def is_starcat_int_cov = { int_cov -> int_cov != null && int_cov.toString().startsWith("starcat_") }
    def is_int_sc_cov = { int_cov ->
        int_cov == "none" || int_cov == "pseudotime" || int_cov == "scpc_all" || is_starcat_int_cov(int_cov)
    }

    // Per-dataset h5ad sources tagged with the dataset name: tuple(dataset, h5ad).
    // Randolph strata are filled after Seurat → H5AD conversion below.
    ds_meta = channel.fromList(
        active_configs
            .findAll { name, dcfg -> name != "randolph" }
            .collect { name, dcfg -> tuple(name, file(dcfg.sc_data)) }
    )

    // Per-dataset VCFs tagged with the dataset name: tuple(dataset, chr, vcf).
    // Cytoimmgen and Randolph arrive as plink / custom genotypes, not VCFs.
    vcf_files = channel.empty()
    active_configs.each { name, dcfg ->
        if (name == "randolph" || name == "cytoimmgen") {
            return
        }
        vcf_files = vcf_files.mix(
            channel.fromFilePairs(dcfg.vcf_glob, size: 1, flat: true)
                .map { chr, vcf -> tuple(name, chr, vcf) }
        )
    }

    tremor_sample_map = Channel.empty()
    harmonised_tremor = Channel.empty()
    if ("tremor" in active_datasets) {
        tremor_sample_map = BUILD_TREMOR_SAMPLE_MAP(
            vcf_files
                .filter { dataset, chr, vcf -> dataset == "tremor" }
                .map { dataset, chr, vcf ->
                    tuple(
                        dataset,
                        vcf,
                        file("$projectDir/resources/tremor-sample-map.tsv")
                    )
                }
                .first()
        )
        harmonised_tremor = HARMONISE_TREMOR_H5AD(
            ds_meta
                .filter { dataset, _ -> dataset == "tremor" }
                .combine(tremor_sample_map, by: 0)
        )
    }

    ds_meta = ds_meta
        .filter { dataset, _ -> dataset != "tremor" }
        .mix(harmonised_tremor)

    // Cytoimmgen: join CellDivider predictions and normalise obs columns.
    harmonised_cytoimmgen = Channel.empty()
    if ("cytoimmgen" in active_datasets) {
        def cyto_cfg = params.dataset_configs.cytoimmgen
        def cyto_h5ad = file(cyto_cfg.sc_data)
        def cyto_preds = file(cyto_cfg.predictions)
        def cyto_plink = file(cyto_cfg.plink_bed)
        if (!cyto_h5ad.exists() || !cyto_preds.exists() || !cyto_plink.exists()) {
            error "cytoimmgen data not found on this host. Run on Sanger with -profile sanger. Missing among: ${cyto_h5ad}, ${cyto_preds}, ${cyto_plink}"
        }
        harmonised_cytoimmgen = HARMONISE_CYTOIMMGEN_H5AD(
            ds_meta
                .filter { dataset, _ -> dataset == "cytoimmgen" }
                .map { dataset, h5ad ->
                    tuple(dataset, h5ad, file(cyto_cfg.predictions), cyto_cfg.obs_cols)
                }
        )
        ds_meta = ds_meta
            .filter { dataset, _ -> dataset != "cytoimmgen" }
            .mix(harmonised_cytoimmgen)
    }

    // Randolph: cluster Seurat objects → MTX → condition-stratified H5AD.
    randolph_mtx = Channel.empty()
    randolph_h5ad = Channel.empty()
    randolph_geno_beds = Channel.empty()
    randolph_annot = Channel.empty()
    if (wants_randolph) {
        def rcfg = params.dataset_configs.randolph
        randolph_mtx = CONVERT_RANDOLPH_SEURAT(
            channel.fromList(
                rcfg.seurat_clusters.collect { cluster, seurat_rds ->
                    tuple(
                        "randolph",
                        cluster,
                        file(seurat_rds),
                        file(rcfg.metadata)
                    )
                }
            )
        )
        randolph_h5ad = ASSEMBLE_RANDOLPH_H5AD(
            randolph_mtx
                .map { dataset, cluster, mtx -> tuple(dataset, mtx) }
                .groupTuple()
                .combine(Channel.of("NI", "flu"))
                .map { dataset, mtx_dirs, cond -> tuple(dataset, cond, mtx_dirs) }
        )
        ds_meta = ds_meta.mix(randolph_h5ad)

        randolph_geno_beds = CONVERT_RANDOLPH_GENOTYPES(
            Channel.value(tuple(
                "randolph",
                file(rcfg.genotypes),
                file(rcfg.snp_positions)
            ))
        ).flatMap { dataset, beds, bims, fams ->
            def bed_list = (beds instanceof List) ? beds : [beds]
            bed_list.collect { bed ->
                def base = bed.baseName.toString()
                def m = (base =~ /chr(\d+)$/)
                if (!m.find()) {
                    error "Could not parse chromosome from Randolph bed: ${base}"
                }
                tuple(dataset, "chr${m.group(1)}", bed)
            }
        }
        // Duplicate shared genotypes onto both condition strata.
        randolph_geno_beds = randolph_geno_beds.flatMap { dataset, chr, bed ->
            ["NI", "flu"].collect { cond -> tuple("${dataset}_${cond}", chr, bed) }
        }

        randolph_annot = CONVERT_RANDOLPH_ANNOT(
            Channel.value(tuple("randolph", file(rcfg.gene_positions)))
        ).flatMap { dataset, bed ->
            ["NI", "flu"].collect { cond -> tuple("${dataset}_${cond}", bed) }
        }
    }

    ids = EXTRACT_INDIV_IDS(
        ds_meta.filter { dataset, _ -> dataset != 'tremor' && !is_randolph_dataset(dataset) }
    )
    // OneK1K, Tremor, and each Randolph condition. OneK1K is split back out
    // below: the min_n_cells donor filter reads only that cells-per-individual table.
    cluster_sizes = COMPUTE_CLUSTER_SIZES(
        ds_meta.filter { dataset, _ ->
            dataset == 'onek1k' || dataset == 'tremor' || is_randolph_dataset(dataset)
        }
    )

    dataset_qc = SUMMARISE_DATASET_QC(ds_meta)
    filt_vcf_files = FILTER_VCF(
        vcf_files
            .filter { dataset, chr, vcf -> dataset != 'tremor' && !is_randolph_dataset(dataset) }
            .combine(ids, by: 0)
    )
    cytoimmgen_geno_beds = Channel.empty()
    if ("cytoimmgen" in active_datasets) {
        def cyto_plink = file(params.dataset_configs.cytoimmgen.plink_bed)
        cytoimmgen_geno_beds = SPLIT_CYTOIMMGEN_PLINK(
            Channel.from(1..22)
                .map { n -> tuple("cytoimmgen", "chr${n}", cyto_plink) }
                .combine(
                    ids.filter { dataset, _ids -> dataset == "cytoimmgen" },
                    by: 0
                )
        ).map { dataset, chr, bed, bim, fam -> tuple(dataset, chr, bed) }
    }

    bed_files = CONVERT_VCF_TO_BED(filt_vcf_files)
        .map { dataset, chr, bed, bim, fam -> tuple(dataset, chr, bed) }
        .mix(
            CONVERT_TREMOR_VCF_TO_BED(
                vcf_files
                    .filter { dataset, chr, vcf -> dataset == 'tremor' }
                    .combine(tremor_sample_map, by: 0)
            ).map { dataset, chr, bed, bim, fam -> tuple(dataset, chr, bed) }
        )
        .mix(randolph_geno_beds)
        .mix(cytoimmgen_geno_beds)
    pruned_snps = PRUNE_SNPS(bed_files)
    all_bed = CONCAT_BED_FILES(
        bed_files.map { dataset, chr, bed -> tuple(dataset, bed) }.groupTuple()
    ).map { dataset, bed, bim, fam -> tuple(dataset, bed) }
    geno_pcs = COMPUTE_GENOTYPE_PCS(all_bed)
    grm = CREATE_GRM(all_bed)
    anno_bed = CREATE_ANNOT_BED(
        channel.fromList(
            active_configs
                .findAll { name, dcfg -> name != "randolph" }
                .collect { name, dcfg -> tuple(name, dcfg.annot_bed_url) }
        )
    ).mix(randolph_annot)

    // Per-dataset cell_infos; info.dataset is set on every info map.
    cell_infos = channel.empty()
    stratum_configs.each { name, dcfg ->
        def ds_infos = channel.fromList(dcfg.cell_types)
            .flatMap { ct ->
                def info = [
                    dataset: name,
                    cell_type: ct.toString(),
                    cell_frac: 1.0d,
                    indiv_frac: 1.0d,
                    min_n_cells: -1,
                    count_frac: 1.0d,
                    condition: dcfg.condition,
                    parent_dataset: dcfg.parent_dataset,
                ]
                def combos = []
                def cell_fracs = [0.005d, 0.01d, 0.05d, 0.1d, 0.25d, 0.5d, 1.0d]
                if (name != "tremor" && info.cell_type in dcfg.subsample_cell_types) {
                    combos += cell_fracs.collect { f -> info + [cell_frac: f, indiv_frac: 1.0d, count_frac: 1.0d] }
                    if (info.cell_type in dcfg.indiv_frac_cell_types) {
                        def indiv_fracs = [0.1d, 0.25d, 0.5d, 1.0d]
                        combos += indiv_fracs.collect { f -> info + [cell_frac: 1.0d, indiv_frac: f, count_frac: 1.0d] }
                        // Joint cell × individual grid for CD4_NC power heatmap.
                        combos += joint_fracs.collectMany { cf ->
                            joint_fracs.collect { inf ->
                                info + [cell_frac: cf, indiv_frac: inf, min_n_cells: -1, count_frac: 1.0d, joint_both_frac: true]
                            }
                        }
                    }
                    // Same cell-fraction grid, dropping donors left with <5 or <10 cells.
                    if (name == "onek1k" && info.cell_type in ["B_IN", "CD4_NC"]) {
                        [5, 10].each { min_cells ->
                            combos += cell_fracs.collect { f ->
                                info + [cell_frac: f, indiv_frac: 1.0d, min_n_cells: min_cells, count_frac: 1.0d]
                            }
                        }
                    }
                    // Independent count-depth series on full cells / individuals.
                    def count_fracs = [0.1d, 0.25d, 0.5d, 1.0d]
                    combos += count_fracs.collect { f ->
                        info + [cell_frac: 1.0d, indiv_frac: 1.0d, min_n_cells: -1, count_frac: f]
                    }
                    combos = combos.unique { x -> "${x.cell_frac}|${x.indiv_frac}|${x.min_n_cells}|${x.count_frac}" }
                    return combos
                }
                return [info]
            }

        if (!dcfg.combined_types.isEmpty()) {
            ds_infos = ds_infos.mix(
                channel.fromList(
                    dcfg.combined_types.collect { cname, members ->
                        [
                            dataset: name,
                            cell_type: cname,
                            cell_frac: 1.0d,
                            indiv_frac: 1.0d,
                            min_n_cells: -1,
                            count_frac: 1.0d,
                            condition: dcfg.condition,
                            parent_dataset: dcfg.parent_dataset,
                        ]
                    }
                )
            )
        }
        cell_infos = cell_infos.mix(ds_infos)
    }

    cell_infos = cell_infos.map { info ->
        def has_min_n_cells = (info.min_n_cells >= 0)
        def is_full_data = (info.cell_frac == 1.0d && info.indiv_frac == 1.0d && !has_min_n_cells && info.count_frac == 1.0d)
        info + [is_full_data: is_full_data]
    }

    // TEMP: full-data cell types (skip T_all), the Plasma / B_IN / CD4_NC cell-fraction
    // series (with the 5- and 10-cell donor filters on B_IN / CD4_NC), the CD4_NC
    // donor-fraction series, and the count-fraction series.
    cell_infos = cell_infos.filter {
        it.cell_type != "T_all" && (it.dataset != "tremor" || it.is_full_data) && (
            it.is_full_data
            || Utils.isCellFracSeries(it)
            || Utils.isCellFracDonorFilterSeries(it)
            || Utils.isDonorSubsampleSeries(it)
            || Utils.isCountFracSeries(it)
        )
    }

    // min_n_cells combos that leave fewer than params.min_donors donors are recorded
    // and not run. nDonorsAfterSelection reads the OneK1K cells-per-individual table.
    cluster_sizes
        .filter { dataset, _sizes, _cells_per_indiv -> dataset == 'onek1k' }
        .multiMap { dataset, sizes, cells_per_indiv ->
            plots: tuple(dataset, sizes, cells_per_indiv)
            cells: cells_per_indiv
        }
        .set { cluster_size_ch }
    cell_info_branches = cell_infos.branch {
        min_cells: it.min_n_cells >= 0
        other: true
    }
    min_cells_scored = cell_info_branches.min_cells
        .combine(cluster_size_ch.cells)
        .map { info, cells_per_indiv ->
            tuple(info, Utils.nDonorsAfterSelection(cells_per_indiv, info))
        }
        .branch {
            skip: it[1] < (params.min_donors as int)
            keep: true
        }
    skipped_combos = min_cells_scored.skip
    cell_infos = cell_info_branches.other.mix(
        min_cells_scored.keep.map { info, _n_donors -> info }
    )

    // Pair each info with its dataset's h5ad.
    sc_input = cell_infos
        .map { info -> tuple(info.dataset, info) }
        .combine(ds_meta, by: 0)
        .map { dataset, info, scf -> tuple(info, scf) }

    gene_properties = COMPUTE_GENE_PROPERTIES(
        sc_input
            .map { info, scf -> tuple(info.dataset, info, scf) }
            .combine(anno_bed, by: 0)
            .map { dataset, info, scf, anno -> tuple(info, scf, anno) }
    )
    gene_filter_stats = COMPUTE_GENE_FILTER_STATS(
        ds_meta
            .filter { dataset, _h5ad -> dataset == "onek1k" }
            .combine(anno_bed, by: 0)
    )

    sc_input = sc_input.combine(gene_properties, by: 0)
    // TEMP: PB counts on full data only; the cell-, donor- and count-fraction series
    // need PB logcounts for lm. Cytoimmgen is single-cell only.
    pb_counts = COMPUTE_PB_COUNTS(
        sc_input.filter { it[0].is_full_data && it[0].dataset != "cytoimmgen" }
    )
    pb_logcounts = COMPUTE_PB_LOGCOUNTS(
        sc_input.filter {
            it[0].dataset != "cytoimmgen" && (
                it[0].is_full_data
                    || Utils.isDonorSubsampleSeries(it[0])
                    || Utils.isCellFracSeries(it[0])
                    || Utils.isCountFracSeries(it[0])
            )
        }
    )
    pb_tmm_int = COMPUTE_PB_TMM_INT(
        sc_input.filter { it[0].dataset == "tremor" && it[0].is_full_data }
    )
    pb_input = pb_counts.mix(pb_logcounts).mix(pb_tmm_int)
    pb_n_cells = COMPUTE_PB_N_CELLS(
        sc_input
            .filter {
                it[0].dataset == "onek1k" && (
                    it[0].is_full_data ||
                    (it[0].cell_type == "CD4_NC"
                        && it[0].indiv_frac == 1.0d
                        && it[0].count_frac == 1.0d
                        && it[0].min_n_cells < 0
                        && !is_joint_both_frac(it[0]))
                )
            }
            .map { info, scf, _gene_props -> tuple(info, scf) }
    )
    pheno = ANNOTATE_PHENO(
        pb_input
            .map { pb_type, info, expr -> tuple(info.dataset, pb_type, info, expr) }
            .combine(anno_bed, by: 0)
            .map { dataset, pb_type, info, expr, anno -> tuple(pb_type, info, expr, anno) }
    )
    sc_counts = COMPUTE_SC_COUNTS(sc_input)
    sc_sct = COMPUTE_SC_SCT_COUNTS(
        sc_counts
            .filter { _sc_type, info, _pheno ->
                info.cell_type == "B_all" && info.is_full_data
            }
            .map { _sc_type, info, pheno -> tuple(info.dataset, info, pheno) }
            .combine(ds_meta, by: 0)
            .map { _dataset, info, pheno, h5ad -> tuple(info, pheno, h5ad) }
    )
    sc_sct_counts = sc_sct.counts
    sc_sct_residuals = sc_sct.residuals
    sc_logcounts = COMPUTE_SC_LOGCOUNTS(
        // TEMP: no lmm_sc on the cell-fraction series. Cytoimmgen uses counts only.
        sc_input
            .filter { it[0].dataset != "cytoimmgen" }
            .filter { it[0].is_full_data }.filter { it[0].is_full_data
                       || (it[0].indiv_frac == 1.0d && it[0].count_frac == 1.0d)
                       || (it[0].cell_type == "CD4_NC" && it[0].cell_frac == 1.0d && it[0].count_frac == 1.0d)
                       || is_joint_both_frac(it[0])
                       || (it[0].min_n_cells >= 0 && it[0].count_frac == 1.0d)
                       || (it[0].cell_frac == 1.0d
                           && it[0].indiv_frac == 1.0d
                           && it[0].min_n_cells < 0
                           && it[0].count_frac != 1.0d) }
    )
    sc_pheno = sc_counts.mix(sc_logcounts).mix(sc_sct_counts).mix(sc_sct_residuals)

    pb_expr_covs = COMPUTE_PB_EXPR_COVS(
        sc_input.filter { !is_randolph_dataset(it[0].dataset) }
    )
    sc_expr_covs = COMPUTE_SC_EXPR_COVS(
        sc_input.filter {
            !is_randolph_dataset(it[0].dataset) && it[0].dataset != "cytoimmgen"
        }
    )

    if ("cytoimmgen" in active_datasets) {
        CYTOIMMGEN_QTL(
            sc_counts,
            pb_expr_covs,
            geno_pcs,
            harmonised_cytoimmgen,
            anno_bed,
            bed_files
        )
    }

    starcat_ref = DOWNLOAD_STARCAT_REF(params.starcat_ref_url)
    starcat_covs = COMPUTE_STARCAT_COVS(
        sc_input.filter {it[0].cell_type in ["T_all"]}
            .combine(starcat_ref)
    )

    slingshot_input = cell_infos
        .filter { it.cell_type == "B_all" }
        .map { info -> tuple(info.dataset, info) }
        .combine(ds_meta, by: 0)
        .map { dataset, info, scf -> tuple(info, scf) }
    slingshot_adata = PREPARE_SLINGSHOT_ADATA(slingshot_input)
    slingshot_out = RUN_SLINGSHOT(slingshot_adata)
    PLOT_SLINGSHOT(slingshot_out.map { info, _pt, plot_data -> tuple(info, plot_data) })

    seacells_input = cell_infos
        .filter { it.dataset == "onek1k" }
        .filter { it.is_full_data }
        .filter { !(it.cell_type in ["Plasma", "CD4_SOX4", "B_all"]) }
        // TEMP: GWAS-only run.
        .filter { false }
        .map { info -> tuple(info.dataset, info) }
        .combine(ds_meta, by: 0)
        .map { dataset, info, scf -> tuple(info, scf) }
    seacells_adata = PREPARE_SEACELLS_ADATA(seacells_input)
    // TEMP: skip SEACells on T_all (too many cells).
    seacells_out = COMPUTE_SEACELLS(seacells_adata.filter { it[0].cell_type != "T_all" })
    seacells_groups = seacells_out.groups

    sc_preprocess_input = sc_input
    sc_input = sc_counts
        .map { sc_type, info, sc_counts_file -> tuple(info, sc_counts_file) }
        .combine(pb_expr_covs, by: 0)
        .map { info, sc_counts_file, pb_covs_file -> tuple(info.dataset, info, sc_counts_file, pb_covs_file) }
        .combine(geno_pcs, by: 0)
        .map { dataset, info, sc_counts_file, pb_covs_file, geno_pcs_file ->
            tuple(info, sc_counts_file, pb_covs_file, geno_pcs_file)
        }

    // Run SAIGE-QTL on the three main cell types.
    saige_subset_bed = SAIGE_SUBSET_BED(all_bed)
    saigeqtl_input = sc_input
        .filter { it[0].is_full_data && it[0].cell_type in ["Plasma", "B_IN", "CD4_NC"] }
        .map { info, sc_counts_file, pb_covs_file, geno_pcs_file ->
            tuple(info.dataset, info, sc_counts_file, pb_covs_file, geno_pcs_file)
        }
        .combine(bed_files, by: 0)
        .map { dataset, info, sc_counts_file, pb_covs_file, geno_pcs_file, chr, bed_file ->
            tuple(dataset, info + [chr: chr], sc_counts_file, pb_covs_file, geno_pcs_file, bed_file)
        }
        .combine(anno_bed, by: 0)
        .map { dataset, info, sc_counts_file, pb_covs_file, geno_pcs_file, bed_file, anno ->
            tuple(info, sc_counts_file, pb_covs_file, geno_pcs_file, bed_file, anno)
        }
        | COLLATE_SAIGEQTL_INPUT

    gene_lists = EXTRACT_GENES(saigeqtl_input.map({[it[0], it[1]]}), 50)
        .flatMap { info, gene_lists ->
            def lists = (gene_lists instanceof List) ? gene_lists : [gene_lists]
            lists.collect { glist -> tuple(info, glist) }
        }

    saigeqtl_input = saigeqtl_input 
        .combine(gene_lists, by: 0)
        .filter { it[0].is_full_data }
        .map { it -> [it[0].dataset] + it }
        .combine(saige_subset_bed, by: 0)
        .map { dataset, info, input, bed, annot, gene_file, subset_bed ->
            tuple(info, input, bed, annot, gene_file, subset_bed)
        }

    saigeqtl_output = RUN_SAIGEQTL(saigeqtl_input)
    saigeqtl_output = COMPUTE_SAIGEQTL_POWER(saigeqtl_output)
    saigeqtl_file = CONCAT_SAIGEQTL_TSVS(saigeqtl_output.map{it[1]}.collect())

    // Run pseudobulk quasar.
    pb_covs_standard = COMBINE_PB_COVS(
        pb_expr_covs
            .filter { info, _covs -> info.dataset != "cytoimmgen" }
            .map { info, covs -> tuple(info.dataset, info, covs) }
            .combine(geno_pcs, by: 0)
            .map { dataset, info, covs, pcs -> tuple(info, covs, pcs) }
    )

    def randolph_meta = wants_randolph ? file(params.dataset_configs.randolph.metadata) : null
    def randolph_ctc = wants_randolph ? file(params.dataset_configs.randolph.ctc_metadata) : null
    randolph_pb_covs = Channel.empty()
    if (wants_randolph) {
        randolph_pb_covs = BUILD_RANDOLPH_COVS(
            pb_logcounts
                .filter { _t, info, _p -> is_randolph_dataset(info.dataset) }
                .map { _t, info, pheno_file -> tuple(info.dataset, info, pheno_file) }
                .combine(geno_pcs, by: 0)
                .map { _ds, info, pheno_file, pcs ->
                    tuple(info, pheno_file, pcs, randolph_meta, randolph_ctc)
                }
        )
    }
    pb_covs = pb_covs_standard.mix(randolph_pb_covs)
    tremor_tqtl_covs = BUILD_TREMOR_TQTL_COVS(
        pb_tmm_int
            .map { _t, info, pheno -> tuple(info.dataset, info, pheno) }
            .combine(geno_pcs, by: 0)
            .combine(ds_meta, by: 0)
            .map { _ds, info, pheno, pcs, h5ad -> tuple(info, pheno, pcs, h5ad) }
    )

    pc_gwas_input = COMPUTE_SC_PC_PHENO(
        sc_preprocess_input
            .filter { it[0].is_full_data && !(it[0].cell_type in ["B_all", "T_all"]) }
            .map { info, scf, _gene_props -> tuple(info, scf) }
    )
        .map { info, pheno -> tuple([info.dataset, info.cell_type], info, pheno) }
        .combine(
            pb_covs
                .filter { it[0].is_full_data && !(it[0].cell_type in ["B_all", "T_all"]) }
                .map { info, covs -> tuple([info.dataset, info.cell_type], covs) },
            by: 0
        )
        .map { key, info, pheno, covs ->
            tuple(info.dataset, info + [model: 'lm', gwas_label: 'pc'], pheno, covs)
        }
        .combine(all_bed, by: 0)
        .map { dataset, info, pheno, covs, bed -> tuple(info, pheno, covs, bed) }

    // TEMP: GWAS-only run, without the PC phenotype GWAS.
    pc_gwas = RUN_PC_GWAS(pc_gwas_input.filter { false })

    int_cov = Channel.of("none", "age", "sex")
    models_for_pb_type = [
        "counts": ["nb_glm", "nb_glmm", "p_glmm", "p_glmm_id"],
        "logcounts": ["lm", "lmm", "lm_cw"],
        "tmm_int": ["lm"],
    ]
    pb_quasar_input = pheno
        .combine(pb_covs, by: 0)
        .map { info, pb_type_val, pheno_bed, covs -> tuple(info.dataset, info, pb_type_val, pheno_bed, covs) }
        .combine(bed_files, by: 0)
        .combine(grm, by: 0)
        .combine(int_cov)
        .flatMap { dataset, info, pb_type_val, pheno_bed, covs, chr, bed_file, grm_path, int_cov_val ->
            models_for_pb_type[pb_type_val].collect { model_val ->
                def dict = info + [chr: chr, model: model_val, int_cov: int_cov_val, pb_type: pb_type_val]
                tuple(dict, pheno_bed, covs, bed_file, grm_path)
            }
        }
        .filter({
            if (it[0].dataset == "tremor") return it[0].is_full_data
            it[0].is_full_data ||
            (it[0].model in ["lm", "nb_glm", "lm_cw"] && it[0].indiv_frac == 1.0d && it[0].count_frac == 1.0d) ||
            (it[0].model == "lm" && it[0].cell_type == "CD4_NC" && it[0].cell_frac == 1.0d && it[0].count_frac == 1.0d) ||
            (it[0].model == "lm" && is_joint_both_frac(it[0])) ||
            (it[0].model in ["lm", "nb_glm"] && it[0].min_n_cells >= 0 && it[0].count_frac == 1.0d) ||
            (it[0].model in ["lm", "nb_glm"]
                && it[0].cell_frac == 1.0d
                && it[0].indiv_frac == 1.0d
                && it[0].min_n_cells < 0
                && it[0].count_frac != 1.0d)
        })
        .filter { Utils.keepPbQuasarTemp(it[0]) || Utils.keepPbPermTemp(it[0]) }

    // Swap TensorQTL-matched covs onto tmm_int runs; lm_cw runs get a cells-per-donor file.
    pb_quasar_branched = pb_quasar_input.branch {
        tmm: it[0].pb_type == "tmm_int"
        lm_cw: it[0].model == "lm_cw"
        other: true
    }
    def pb_n_cells_key = { info ->
        [info.dataset, info.cell_type, info.cell_frac, info.indiv_frac, info.min_n_cells, info.count_frac]
    }
    pb_lm_cw_input = pb_quasar_branched.lm_cw
        .map { info, pheno_bed, covs, bed_file, _grm_path ->
            tuple(pb_n_cells_key(info), info, pheno_bed, covs, bed_file)
        }
        .combine(pb_n_cells.map { info, n_cells -> tuple(pb_n_cells_key(info), n_cells) }, by: 0)
        .map { _k, info, pheno_bed, covs, bed_file, n_cells ->
            tuple(info, pheno_bed, covs, bed_file, n_cells)
        }
    pb_quasar_tmm = pb_quasar_branched.tmm
        .map { info, pheno_bed, _covs, bed_file, grm_path ->
            tuple([info.dataset, info.cell_type], info, pheno_bed, bed_file, grm_path)
        }
        .combine(
            tremor_tqtl_covs.map { info, covs -> tuple([info.dataset, info.cell_type], covs) },
            by: 0
        )
        .map { _k, info, pheno_bed, bed_file, grm_path, covs ->
            tuple(info, pheno_bed, covs, bed_file, grm_path)
        }
    pb_quasar_input = pb_quasar_branched.other.mix(pb_quasar_tmm)

    // NB-GLM without quantile residuals on the three example cell types.
    pb_nb_no_quant_input = pb_quasar_input
        .filter {
            it[0].dataset == "onek1k"
                && it[0].model == "nb_glm"
                && it[0].pb_type == "counts"
                && it[0].is_full_data
                && it[0].int_cov == "none"
                && it[0].cell_type in ["Plasma", "B_IN", "CD4_NC"]
        }
        .map { info, pheno, covs, bed, grm ->
            tuple(info + [model: "nb_glm_no_quant"], pheno, covs, bed, grm)
        }

    pb_quasar = RUN_QUASAR_PB(pb_quasar_input.filter { Utils.keepPbQuasarTemp(it[0]) })
        .mix(RUN_QUASAR_PB_LM_CW(pb_lm_cw_input))
        .mix(RUN_QUASAR_PB_NB_NO_QUANT(pb_nb_no_quant_input))
    pb_quasar = Utils.attachGeneProperties(pb_quasar, gene_properties)

    pb_quasar = COMPUTE_QUASAR_POWER_PB(pb_quasar)
    pb_quasar = COMPUTE_CONVERGENCE_PB(pb_quasar)

    // Tremor QuASAR LM vs published TensorQTL nominal concordance.
    tremor_tensorqtl_zips = Channel.empty()
    tremor_gene_map = Channel.empty()
    tremor_variant_map = Channel.empty()
    if ("tremor" in active_datasets) {
        def tremor_cfg = params.dataset_configs.tremor
        tremor_tensorqtl_zips = DOWNLOAD_TREMOR_TENSORQTL(
            Channel.fromList(tremor_cfg.cell_types).map { ct ->
                tuple("tremor", ct.toString(), params.tremor_tensorqtl_zenodo)
            }
        )
        tremor_gene_map = EXTRACT_TREMOR_GENE_MAP(
            Channel.value(tuple("tremor", file(tremor_cfg.sc_data)))
        )
        tremor_variant_map = BUILD_TREMOR_VARIANT_MAP(
            vcf_files
                .filter { dataset, chr, vcf -> dataset == "tremor" }
                .map { dataset, chr, vcf -> tuple(dataset, vcf) }
                .groupTuple()
        )
    }

    tremor_pb_lm_variants = pb_quasar
        .filter { info, region_file, variant_file, time_file, gene_prop_file, power_file, conv_file ->
            info.dataset == "tremor" &&
            info.model == "lm" &&
            info.int_cov == "none" &&
            info.pb_type == "tmm_int" &&
            info.cell_frac == 1.0d &&
            info.indiv_frac == 1.0d &&
            info.min_n_cells < 0 &&
            info.count_frac == 1.0d
        }
        .map { info, region_file, variant_file, time_file, gene_prop_file, power_file, conv_file ->
            tuple(info.dataset, info.cell_type, variant_file)
        }
        .groupTuple(by: [0, 1])

    tremor_tensorqtl_compare_input = tremor_tensorqtl_zips
        .combine(tremor_gene_map, by: 0)
        .combine(tremor_variant_map, by: 0)
        .combine(anno_bed, by: 0)
        .map { dataset, cell_type, zip, gene_map, variant_map, annot ->
            tuple(dataset, cell_type, zip, gene_map, variant_map, annot)
        }
        .combine(tremor_pb_lm_variants, by: [0, 1])
        .map { dataset, cell_type, zip, gene_map, variant_map, annot, variants ->
            tuple(dataset, cell_type, zip, gene_map, variant_map, annot, variants)
        }

    tremor_tensorqtl_compare = PREPARE_TREMOR_TENSORQTL_COMPARISON(tremor_tensorqtl_compare_input)

    // Run single-cell quasar.
    starcat_int_cov_by_cell_type = [
        "T_all": "starcat_all",
    ]
    starcat_cell_types = starcat_int_cov_by_cell_type.keySet() as List
    starcat_int_covs = starcat_int_cov_by_cell_type.values() as List

    sc_expr_pseudo_input = sc_expr_covs
        .filter { it[0].cell_type == "B_all" }
        .map { info, expr -> tuple(info.dataset, info, expr) }
        .combine(slingshot_out.map { sinfo, pt, _plot_data -> tuple(sinfo.dataset, pt) }, by: 0)
        .map { dataset, info, expr, pt -> tuple(info, expr, pt) }
    sc_expr_starcat_input = sc_expr_covs
        .filter { starcat_cell_types.contains(it[0].cell_type) }
        .combine(starcat_covs, by: 0)
        .map { info, expr, starcat_cov, starcat_plot -> tuple(info, expr, starcat_cov) }
    sc_expr_aug = JOIN_SC_INT_COVS(sc_expr_pseudo_input.mix(sc_expr_starcat_input))
    sc_expr_covs_aug = sc_expr_covs
        .filter { !(it[0].cell_type == "B_all" || starcat_cell_types.contains(it[0].cell_type)) }
        .mix(sc_expr_aug)

    both_expr_covs = pb_expr_covs.combine(sc_expr_covs_aug, by: 0)
    sc_covs_combined = COMBINE_SC_COVS(
        both_expr_covs
            .map { info, pb_c, sc_c -> tuple(info.dataset, info, pb_c, sc_c) }
            .combine(geno_pcs, by: 0)
            .map { dataset, info, pb_c, sc_c, pcs -> tuple(info, pb_c, sc_c, pcs) }
    )

    randolph_sc_covs = Channel.empty()
    if (wants_randolph) {
        randolph_sc_covs = EXPAND_RANDOLPH_SC_COVS(
            randolph_pb_covs
                .map { info, covs -> tuple([info.dataset, info.cell_type], info, covs) }
                .combine(
                    sc_logcounts.map { _t, info, pheno ->
                        tuple([info.dataset, info.cell_type], pheno)
                    },
                    by: 0
                )
                .map { _k, info, covs, pheno -> tuple(info, covs, pheno) }
        ).map { info, covs -> tuple(info, "bulk_pca", covs) }
    }

    // Broadcast the Tremor TensorQTL donor covariates (condition, sex, age,
    // seq_batch, geno PC1–3, expression PC1–30) onto single-cell rows.
    tremor_sc_covs = EXPAND_TREMOR_SC_COVS(
        tremor_tqtl_covs
            .map { info, covs -> tuple([info.dataset, info.cell_type], covs) }
            .combine(
                sc_logcounts
                    .filter { _t, info, _pheno -> info.dataset == "tremor" && info.is_full_data }
                    .map { _t, info, pheno -> tuple([info.dataset, info.cell_type], info, pheno) },
                by: 0
            )
            .map { _k, covs, info, pheno -> tuple(info, covs, pheno) }
    ).map { info, covs -> tuple(info, "tqtl", covs) }

    starcat_cov_names = [
        "starcat_Cytotoxic",
        "starcat_TEMRA",
        "starcat_CD4_CM",
        "starcat_CD8_EM",
        "starcat_CD4_Naive",
    ]
    base_cov_specs = Channel.of("bulk_pca", "sc_pca", "mean_sc_pca", "bulk_pca+pct_mito", "bulk_pca+cell_cycle")
    int_cov_specs = Channel.fromList([
        ["B_all", "bulk_pca+pseudotime"],
        ["B_all", "bulk_pca+scpc_all"],
        ["T_all", "bulk_pca+starcat_all"],
        ["T_all", "bulk_pca+starcat_CD4_Naive"],
    ])
    int_cov_for_cov_spec = [
        "bulk_pca+pseudotime": "pseudotime",
        "bulk_pca+scpc_all": "scpc_all",
        "bulk_pca+starcat_all": "starcat_all",
        "bulk_pca+starcat_CD4_Naive": "starcat_CD4_Naive",
    ]
    def interaction_cov_for_int_cov = { int_cov ->
        if (int_cov == "starcat_all") {
            return starcat_cov_names.join(",")
        }
        if (int_cov == "scpc_all") {
            return (1..5).collect { "scPC_${it}" }.join(",")
        }
        int_cov
    }
    base_cov_pairs = sc_covs_combined.combine(base_cov_specs)
    int_cov_pairs = sc_covs_combined
        .map { info, cov -> tuple(info.cell_type, info, cov) }
        .combine(int_cov_specs, by: 0)
        .map { cell_type, info, cov, cov_spec -> tuple(info, cov, cov_spec) }
    sc_covs = FILTER_COVS(base_cov_pairs.mix(int_cov_pairs)).mix(randolph_sc_covs).mix(tremor_sc_covs)

    gene_map = EXTRACT_GENE_MAP(ds_meta.filter { dataset, _h5ad -> dataset == "onek1k" })

    // Extra PHATE seeds (1–5) for the OneK1K B_all pseudotime interaction
    // and the K = 5 grouped fit. The published trajectory stays on seed 20261013.
    PT_SEEDS(
        slingshot_adata,
        sc_expr_covs,
        pb_expr_covs,
        geno_pcs,
        sc_counts,
        anno_bed,
        bed_files,
        sc_covs,
        gene_map
    )

    // CASTIE on OneK1K B_all counts and SCT counts with the pseudotime interaction,
    // using the same filtered covariate file as the matching single-cell P-GLMM run.
    castie_pheno = sc_counts.mix(sc_sct_counts)
        .filter { it[1].dataset == "onek1k" && it[1].is_full_data && it[1].cell_type == "B_all" }
        .map { data_type, info, pheno_file -> tuple(info, data_type, pheno_file) }
    castie_covs = sc_covs.filter { info, cov_spec, _covs ->
        info.dataset == "onek1k" &&
            info.is_full_data &&
            info.cell_type == "B_all" &&
            cov_spec == "bulk_pca+pseudotime"
    }
    castie_input = castie_pheno
        .combine(castie_covs, by: 0)
        .map { info, data_type, pheno_file, cov_spec, covs ->
            tuple(info.dataset, info, data_type, pheno_file, covs, cov_spec)
        }
        .combine(bed_files, by: 0)
        .map { dataset, info, data_type, pheno_file, covs, cov_spec, chr, bed_file ->
            tuple(
                dataset,
                info + [
                    chr: chr,
                    data_type: data_type,
                    cov_spec: cov_spec,
                    int_cov: int_cov_for_cov_spec.getOrDefault(cov_spec, "none"),
                ],
                pheno_file, covs, bed_file
            )
        }
        .combine(anno_bed, by: 0)
        .map { dataset, info, pheno_file, covs, bed_file, anno ->
            tuple(info, pheno_file, covs, bed_file, anno)
        }
        | COLLATE_CASTIE_INPUT

    castie_gene_lists = EXTRACT_CASTIE_GENES(castie_input.map({[it[0], it[1]]}), 10)
        .flatMap { info, gene_lists ->
            def lists = (gene_lists instanceof List) ? gene_lists : [gene_lists]
            lists.collect { glist -> tuple(info, glist) }
        }

    castie_run_input = castie_input
        .combine(castie_gene_lists, by: 0)
        .map { it -> [it[0].dataset] + it }
        .combine(saige_subset_bed, by: 0)
        .map { dataset, info, input, bed, annot, gene_file, subset_bed ->
            tuple(info, input, bed, annot, gene_file, subset_bed)
        }
        // These two tasks did not finish (chr14 counts genes-38 timed out;
        // chr12 sct_counts genes-11 was cancelled with no output).
        .filter { info, _input, _bed, _annot, gene_file, _subset_bed ->
            def name = gene_file.toString().tokenize('/').last()
            def key = "${info.data_type}:${name}".toString()
            !(key in [
                "counts:onek1k-B_all-chr14-genes-38.txt",
                "sct_counts:onek1k-B_all-chr12-genes-11.txt",
            ])
        }

    castie_output = RUN_CASTIE(castie_run_input)
    castie_file = CONCAT_CASTIE_TSVS(castie_output.map { it[1] }.collect())

    pc_sc_gwas_input = COMPUTE_SC_PC_SC_PHENO(
        sc_preprocess_input
            .filter { it[0].is_full_data && !(it[0].cell_type in ["B_all", "T_all"]) }
            .map { info, scf, _gene_props -> tuple(info, scf) }
    )
        .map { info, pheno -> tuple([info.dataset, info.cell_type], info, pheno) }
        .combine(
            sc_covs
                .filter { it[0].is_full_data && it[1] == "bulk_pca" && !(it[0].cell_type in ["B_all", "T_all"]) }
                .map { info, cov_spec, covs -> tuple([info.dataset, info.cell_type], covs) },
            by: 0
        )
        .map { key, info, pheno, covs ->
            tuple(info.dataset, info + [model: 'lmm_sc', gwas_label: 'pc'], pheno, covs)
        }
        .combine(all_bed, by: 0)
        .map { dataset, info, pheno, covs, bed -> tuple(info, pheno, covs, bed) }

    // TEMP: GWAS-only run, without the PC phenotype GWAS.
    pc_sc_gwas = RUN_PC_SC_GWAS(pc_sc_gwas_input.filter { false })

    models_for_data_type = [
        "counts": ["p_glmm_sc"],
        "log_counts": ["lmm_sc"],
        "sct_counts": ["p_glmm_sc"],
        "sct_residuals": ["lmm_sc"],
    ]
    sc_quasar_input = sc_pheno
        .map { data_type, info, sc_pheno_file -> tuple(info, data_type, sc_pheno_file) }
        .combine(sc_covs, by: 0)
        .map { info, data_type, sc_pheno_file, cov_spec, covs ->
            tuple(info.dataset, info, data_type, sc_pheno_file, cov_spec, covs)
        }
        .combine(anno_bed, by: 0)
        .combine(bed_files, by: 0)
        .flatMap { dataset, info, data_type, sc_pheno_file, cov_spec, covs, anno, chr, bed_file ->
            models_for_data_type[data_type].collect { model_val ->
                tuple(
                    info + [
                        chr: chr,
                        cov_spec: cov_spec,
                        data_type: data_type,
                        model: model_val,
                        int_cov: int_cov_for_cov_spec.getOrDefault(cov_spec, "none"),
                        interaction_cov: interaction_cov_for_int_cov(
                            int_cov_for_cov_spec.getOrDefault(cov_spec, "none")
                        ),
                    ],
                    sc_pheno_file, covs, anno, bed_file
                )
            }
        }
        .filter { !(it[0].cov_spec in ["sc_pca", "mean_sc_pca", "bulk_pca+pct_mito", "bulk_pca+cell_cycle"])
                || (it[0].cell_type in ["Plasma", "B_IN", "CD4_NC"]) }
        .filter { it[0].cov_spec in ["bulk_pca", "tqtl"] || it[0].model == "p_glmm_sc" || it[0].int_cov != "none" }
        .filter { Utils.keepScQuasarCovSeries(it[0]) }

    sc_cell_group_k = Channel.of("none", "seacells", 5)
    sc_input_by_mode = sc_quasar_input
        .combine(sc_cell_group_k)
        .map { info, sc_pheno, covs, anno, plink, k -> tuple(info + [k: k], sc_pheno, covs, anno, plink) }
        .branch {
            none:     it[0].k == "none"
            seacells: it[0].k == "seacells"
            binned:   it[0].k != "none" && it[0].k != "seacells"
            drop:     true
        }

    sc_none_full = sc_input_by_mode.none
        .map { info, sc_pheno, covs, anno, plink -> tuple(info, sc_pheno, covs, anno, plink, covs) }

    sc_seacells_full = sc_input_by_mode.seacells
        .map { info, sc_pheno, covs, anno, plink ->
            def base = [dataset: info.dataset, cell_type: info.cell_type, cell_frac: info.cell_frac, indiv_frac: info.indiv_frac]
            tuple(base, info, sc_pheno, covs, anno, plink)
        }
        .combine(
            seacells_groups.map { ginfo, cg ->
                tuple([dataset: ginfo.dataset, cell_type: ginfo.cell_type, cell_frac: ginfo.cell_frac, indiv_frac: ginfo.indiv_frac], cg)
            },
            by: 0
        )
        .map { base, info, sc_pheno, covs, anno, plink, cg ->
            tuple(info, sc_pheno, covs, anno, plink, cg)
        }

    def allow_grouped_int_cov = { int_cov ->
        int_cov != "none" && int_cov != "scpc_all" && (!is_starcat_int_cov(int_cov) || int_cov == "starcat_CD4_Naive")
    }
    sc_binned_groups = COMPUTE_CELL_GROUPS(
        sc_input_by_mode.binned
            .filter { allow_grouped_int_cov(it[0].int_cov) }
            .map { info, sc_pheno, covs, anno, plink -> tuple(info, covs) }
    )
    // Binned runs fit donor-level bulk_pca covariates only; the binning variable just defines the groups.
    def sc_cov_info = { info ->
        info.findAll { key, _v -> !(key in ["chr", "cov_spec", "data_type", "model", "int_cov", "interaction_cov", "k"]) }
    }
    bulk_pca_sc_covs = sc_covs
        .filter { info, cov_spec, covs -> cov_spec == "bulk_pca" }
        .map { info, cov_spec, covs -> tuple(info, covs) }
    sc_binned_full = sc_input_by_mode.binned
        .filter { allow_grouped_int_cov(it[0].int_cov) }
        .combine(sc_binned_groups, by: 0)
        .map { info, sc_pheno, covs, anno, plink, cg ->
            tuple(sc_cov_info(info), info, sc_pheno, anno, plink, cg)
        }
        .combine(bulk_pca_sc_covs, by: 0)
        .map { key, info, sc_pheno, anno, plink, cg, bulk_covs ->
            tuple(info, sc_pheno, bulk_covs, anno, plink, cg)
        }

    sc_quasar_input_full = sc_none_full
        .mix(sc_seacells_full)
        .mix(sc_binned_full)
        .filter({ is_int_sc_cov(it[0].int_cov) })
        .filter({it[0].k in ["none", 5]})
        .filter({ !is_starcat_int_cov(it[0].int_cov) || it[0].k == "none" || it[0].int_cov == "starcat_CD4_Naive" })
        .filter { it[0].model != "lmm_sc"
               || (it[0].dataset in ["onek1k", "tremor"]
                   && it[0].k == "none")
               || (is_randolph_dataset(it[0].dataset) && it[0].k == "none") }
        .filter { Utils.keepScQuasarCellType(it[0]) }
        .filter { !(it[0].data_type in ["sct_counts", "sct_residuals"])
               || (it[0].k == "none"
                   && it[0].cell_type == "B_all"
                   && it[0].int_cov in ["none", "pseudotime"]) }
        .filter { it[0].int_cov != "scpc_all"
               || (it[0].model == "p_glmm_sc" && it[0].data_type == "counts") }
        .filter { Utils.keepScQuasarScale(it[0]) }

    sc_quasar_observed_input = sc_quasar_input_full
        .filter { Utils.keepScQuasarTemp(it[0]) }
        .flatMap { row ->
            def info = row[0]
            def ablate_base = info.model == "p_glmm_sc"
                && info.data_type == "counts"
                && info.cov_spec == "bulk_pca"
                && info.k == "none"
                && info.int_cov == "none"
                && info.dataset == "onek1k"
                && !(info.cell_type in ["B_all", "T_all"])
            def ablate_ncells = ablate_base && (info.is_full_data || Utils.isCellFracSeries(info))
            def ablate_spa = ablate_base && (
                info.is_full_data || Utils.isCellFracSeries(info) || Utils.isDonorSubsampleSeries(info)
            )
            def rows = [row]
            if (ablate_ncells) rows << [info + [ablate: "donor-totals"]] + row.drop(1)
            if (ablate_spa) rows << [info + [ablate: "spa"]] + row.drop(1)
            rows
        }

    sc_quasar = RUN_QUASAR_SC(sc_quasar_observed_input)
        .mix(COARSEN_INTERACTION(sc_quasar_input_full).sc_quasar_coarsen)
    sc_quasar = Utils.attachGeneProperties(sc_quasar, gene_properties)

    sc_quasar = COMPUTE_QUASAR_POWER_SC(sc_quasar)
    sc_quasar = COMPUTE_CONVERGENCE_SC(sc_quasar)

    // Offset-precision experiment. Everything except the offset supplied to
    // p_glmm_sc is held fixed, so any power difference is attributable to how
    // precisely sequencing depth is described.
    sc_offset_base = sc_counts
        .map { sc_type, info, sc_pheno_file -> tuple(info, sc_pheno_file) }
        .filter { it[0].dataset == "onek1k" && it[0].cell_type == "CD4_NC" && it[0].is_full_data }

    sc_offset_files = COMPUTE_SC_OFFSETS(sc_offset_base)
        .flatMap { info, percell, donorflat, constant ->
            [tuple(info, "percell", percell),
             tuple(info, "donorflat", donorflat),
             tuple(info, "constant", constant)]
        }

    sc_offset_quasar_input = sc_offset_base
        .combine(sc_covs.filter { it[1] == "bulk_pca" }, by: 0)
        .combine(sc_offset_files, by: 0)
        .map { info, sc_pheno_file, cov_spec, covs, offset_spec, offset_file ->
            tuple(info.dataset, info, sc_pheno_file, cov_spec, covs, offset_spec, offset_file)
        }
        .combine(anno_bed, by: 0)
        .combine(bed_files, by: 0)
        .map { dataset, info, sc_pheno_file, cov_spec, covs, offset_spec, offset_file, anno, chr, bed_file ->
            def dict = info + [
                chr: chr,
                cov_spec: cov_spec,
                offset_spec: offset_spec,
                data_type: "counts",
                model: "p_glmm_sc",
                int_cov: "none",
                k: "none",
            ]
            tuple(dict, sc_pheno_file, covs, offset_file, anno, bed_file)
        }

    sc_offset_quasar = RUN_QUASAR_SC_OFFSET(sc_offset_quasar_input)
    sc_offset_quasar = Utils.attachGeneProperties(sc_offset_quasar, gene_properties)
    sc_offset_quasar = COMPUTE_QUASAR_POWER_SC_OFFSET(sc_offset_quasar)

    // B IN single-cell P-GLMM with donor totals ablated. Mode stays gwas.
    // Phenotype chromosome 21 only; each genotype chromosome is still tested.
    sc_quasar_gwas_input = sc_quasar_input_full
        .filter { it[0].dataset == "onek1k" && it[0].is_full_data && it[0].cell_type == "B_IN" }
        .filter { it[0].model == "p_glmm_sc" && it[0].data_type == "counts" }
        .filter { it[0].cov_spec == "bulk_pca" && it[0].int_cov == "none" && it[0].k == "none" }
        .map { info, pheno, covs, anno, bed, _cg ->
            tuple(info + [ablate: "donor-totals"], pheno, covs, anno, bed)
        }
        .combine(Channel.from(21..21))
        .map { info, pheno, covs, anno, bed, pheno_chr ->
            tuple(info + [pheno_chr: pheno_chr as int], pheno, covs, anno, bed)
        }

    sc_quasar_gwas = RUN_QUASAR_SC_GWAS(sc_quasar_gwas_input)

    // p_glmm_id and LM on Plasma, B_IN, and CD4_NC. Mode stays gwas;
    // trans effects are defined from these files afterwards.
    pb_quasar_gwas_input = pb_quasar_input
        .filter { it[0].dataset == "onek1k" && it[0].is_full_data && it[0].int_cov == "none" }
        .filter { it[0].cell_type in ["Plasma", "B_IN", "CD4_NC"] }
        .filter {
            (it[0].model == "p_glmm_id" && it[0].pb_type == "counts") ||
            (it[0].model == "lm" && it[0].pb_type == "logcounts")
        }
        .combine(Channel.from(1..22))
        .map { info, pheno, covs, bed, grm, pheno_chr ->
          tuple(info + [pheno_chr: pheno_chr as int], pheno, covs, bed)
        }

    pb_quasar_gwas = RUN_QUASAR_PB_GWAS(pb_quasar_gwas_input)

    // CIITA trans-eQTL locus. p_glmm_id on Plasma, B_IN, and CD4_NC, testing only
    // the variants in params.ciita_region, for the genes in the table.
    // CIITA itself is only tested in B_IN: it is filtered out of the Plasma and
    // CD4_NC phenotypes.
    def ciita_genes = file("${projectDir}/resources/ciita-region-genes.tsv")
        .readLines()
        .drop(1)
        .collect { it.split("\t") }
    def ciita_gene_ids = ciita_genes.collect { it[0] }.join(",")
    def ciita_trans_gene_ids = ciita_genes.findAll { it[1] != "CIITA" }.collect { it[0] }.join(",")
    def ciita_chr = "chr" + params.ciita_region.split(":")[0]
    def ciita_input = pb_quasar_input
        .filter { it[0].dataset == "onek1k" && it[0].is_full_data && it[0].int_cov == "none" }
        .filter { it[0].cell_type in ["Plasma", "B_IN", "CD4_NC"] }
        .filter { it[0].model == "p_glmm_id" && it[0].pb_type == "counts" }
        .filter { it[0].chr == ciita_chr }
    def ciita_region_files = RUN_QUASAR_PB_REGION(
        ciita_input.map { info, pheno, covs, bed, grm ->
            tuple(info, pheno, covs, bed, info.cell_type == "B_IN" ? ciita_gene_ids : ciita_trans_gene_ids)
        },
        params.ciita_region
    )
    def ciita_ld = COMPUTE_REGION_LD(
        ciita_input.map { info, pheno, covs, bed, grm -> bed }.first(),
        params.ciita_region,
        params.ciita_lead_snp
    )
    // combine() flattens the collected list, so regroup as (region files, LD file).
    def ciita_region_input = ciita_region_files.collect()
        .combine(ciita_ld)
        .map { items -> tuple(items.init(), items.last()) }

    // Genotype permutation analysis. Cell-fraction nulls use an external FAM shuffle.
    perm_sc_quasar_input = sc_quasar_input_full
      .filter( {it[0].data_type != "sct_counts"} )
      .filter { it[0].cov_spec in ["bulk_pca", "tqtl"] || int_cov_for_cov_spec.containsKey(it[0].cov_spec) }
      .filter( { is_int_sc_cov(it[0].int_cov) } )
      .filter( {it[0].k in ["none", 5]})
      .filter { Utils.keepScPermTemp(it[0]) || Utils.keepScIntPermTemp(it[0]) }
      // No permutations on the CD4_NC joint cell × individual grid (keep full data only).
      .filter( { !is_joint_both_frac(it[0]) || it[0].is_full_data } )

    // p_glmm_sc cell-fraction series, the CD4_NC donor-fraction series, full-data
    // p_glmm_sc on each OneK1K cluster, the continuous B_all pseudotime
    // interaction, and Randolph full-data p_glmm_sc on each cluster. Ten
    // external FAM permutations per chromosome, then one QuASAR run each.
    // Cell- and donor-fraction series also get an SPA-ablated copy so the
    // no-SPA null QQ is populated.
    rep_bed_files_sc = bed_files
      .combine(channel.of(1..10))
      .filter { it[0] == "onek1k" || is_randolph_dataset(it[0]) }
    permute_bed_files_sc = PERMUTE_BED_SC(rep_bed_files_sc)

    perm_sc_quasar = RUN_QUASAR_SC_PERM(
        perm_sc_quasar_input.flatMap { info, sc_pheno, covs, anno, bed, cg ->
            def subsample = info.dataset == "onek1k"
                && info.model == "p_glmm_sc"
                && info.data_type == "counts"
                && info.cov_spec == "bulk_pca"
                && info.k == "none"
                && info.int_cov == "none"
                && !info.ablate
                && (Utils.isCellFracSeries(info) || Utils.isDonorSubsampleSeries(info))
            def interaction = info.model == "p_glmm_sc"
                && info.data_type == "counts"
                && info.k == "none"
                && Utils.keepScIntPermTemp(info)
            def randolph_glmm = is_randolph_dataset(info.dataset)
                && info.model == "p_glmm_sc"
                && info.data_type == "counts"
                && info.cov_spec == "bulk_pca"
                && info.k == "none"
                && info.int_cov == "none"
                && info.is_full_data
                && !info.ablate
            // Discovery full data for every OneK1K cluster. B_all stays on the
            // pseudotime interaction null above, not this main-effect panel.
            def onek1k_clusters = info.dataset == "onek1k"
                && !(info.cell_type in ["B_all", "T_all"])
                && info.model == "p_glmm_sc"
                && info.data_type == "counts"
                && info.cov_spec == "bulk_pca"
                && info.k == "none"
                && info.int_cov == "none"
                && info.is_full_data
                && !info.ablate
            def rows = []
            if (subsample || interaction || randolph_glmm || onek1k_clusters) {
                rows << tuple(info, sc_pheno, covs, anno, bed, cg)
            }
            if (subsample) {
                rows << tuple(info + [ablate: "spa"], sc_pheno, covs, anno, bed, cg)
            }
            rows
        }
        .map { info, sc_pheno, covs, anno, bed, cg ->
            tuple(info.dataset, info.chr, info, sc_pheno, covs, anno, bed, cg)
        }
        .combine(permute_bed_files_sc, by: [0, 1])
        .map { _dataset, _chr, info, sc_pheno, covs, anno, _bed, cg, perm_bed ->
            tuple(info, sc_pheno, covs, anno, perm_bed, cg)
        }
    )
    perm_sc_quasar_filt = FILTER_VARIANTS_SC(Utils.combineWithPrunedSnps(perm_sc_quasar, pruned_snps))
    perm_sc_quasar_filt = Utils.attachGeneProperties(perm_sc_quasar_filt, gene_properties)

    rep_bed_files_pb = bed_files
      .combine(channel.of(1..10))
      // OneK1K beds for the pseudobulk-lm cell-fraction permutations.
      .filter { it[0] == "onek1k" }
    permute_bed_files_pb = PERMUTE_BED_PB(rep_bed_files_pb)

    perm_pb_quasar_input = pb_quasar_input
      .filter { it[0].model in ["nb_glm", "p_glmm_id", "lm"] }
      .filter { it[0].int_cov == "none" }
      .filter { !(it[0].cell_type in ["B_all", "T_all"]) }
      .filter { Utils.keepPbPermTemp(it[0]) }
      // OneK1K pseudobulk-lm cell-fraction series and the CD4_NC donor-fraction series.
      .filter {
          it[0].dataset == "onek1k" && (
              Utils.isCellFracSeries(it[0]) || Utils.isDonorSubsampleSeries(it[0])
          )
      }
      .filter {
          it[0].dataset == "onek1k"
              || it[0].dataset == "tremor"
              || is_randolph_dataset(it[0].dataset)
      }
      // Tremor permutations stay on full data. OneK1K also keeps the count-frac,
      // donor-fraction, and cell-fraction series.
      .filter {
          if (it[0].dataset == "tremor") return it[0].is_full_data
          it[0].is_full_data
              || (it[0].cell_frac == 1.0d
                  && it[0].indiv_frac == 1.0d
                  && it[0].min_n_cells < 0
                  && it[0].count_frac != 1.0d)
              || Utils.isDonorSubsampleSeries(it[0])
              || Utils.isCellFracSeries(it[0])
      }
      .filter { !is_joint_both_frac(it[0]) || it[0].is_full_data }
      .map { info, pheno, covs, bed, grm ->
          tuple(info.dataset, info.chr, info, pheno, covs, bed, grm)
      }
      .combine(permute_bed_files_pb, by: [0, 1])
      .map { _dataset, _chr, info, pheno, covs, _bed, grm, perm_bed ->
          tuple(info, pheno, covs, perm_bed, grm)
      }

    perm_pb_lm_cw_input = pb_lm_cw_input
      .filter { it[0].is_full_data && it[0].cell_type in ["Plasma", "B_IN", "CD4_NC"] }
      // TEMP: skip lm_cw perms while only running nb_glm genotype perms.
      .filter { false }
      .map { info, pheno, covs, bed, n_cells ->
          tuple(info.dataset, info.chr, info, pheno, covs, bed, n_cells)
      }
      .combine(permute_bed_files_pb, by: [0, 1])
      .map { _dataset, _chr, info, pheno, covs, _bed, n_cells, perm_bed ->
          tuple(info, pheno, covs, perm_bed, n_cells)
      }

    // Full-data NB-GLM genotype perms on the three example cell types, with and
    // without quantile residuals (for the calibration panel).
    perm_pb_nb_base = pb_quasar_input
      .filter {
          it[0].dataset == "onek1k"
              && it[0].model == "nb_glm"
              && it[0].pb_type == "counts"
              && it[0].is_full_data
              && it[0].int_cov == "none"
              && it[0].cell_type in ["Plasma", "B_IN", "CD4_NC"]
      }
    perm_pb_nb_quant_input = perm_pb_nb_base
      .map { info, pheno, covs, bed, grm ->
          tuple(info.dataset, info.chr, info, pheno, covs, bed, grm)
      }
      .combine(permute_bed_files_pb, by: [0, 1])
      .map { _dataset, _chr, info, pheno, covs, _bed, grm, perm_bed ->
          tuple(info, pheno, covs, perm_bed, grm)
      }
    perm_pb_nb_no_quant_input = perm_pb_nb_base
      .map { info, pheno, covs, bed, grm ->
          tuple(info.dataset, info.chr, info + [model: "nb_glm_no_quant"], pheno, covs, bed, grm)
      }
      .combine(permute_bed_files_pb, by: [0, 1])
      .map { _dataset, _chr, info, pheno, covs, _bed, grm, perm_bed ->
          tuple(info, pheno, covs, perm_bed, grm)
      }

    perm_pb_quasar = RUN_QUASAR_PB_PERM(perm_pb_quasar_input.mix(perm_pb_nb_quant_input))
        .mix(RUN_QUASAR_PB_LM_CW_PERM(perm_pb_lm_cw_input))
        .mix(RUN_QUASAR_PB_NB_NO_QUANT_PERM(perm_pb_nb_no_quant_input))
    perm_pb_quasar_filt = FILTER_VARIANTS_PB(Utils.combineWithPrunedSnps(perm_pb_quasar, pruned_snps))
    perm_pb_quasar_filt = Utils.attachGeneProperties(perm_pb_quasar_filt, gene_properties)

    // GWAS permutations: Plasma only, linear model and iid P-GLMM,
    // all phenotype chromosomes, one genotype shuffle.
    gwas_rep_bed_files = bed_files
        .filter { dataset, _chr, _bed -> dataset == "onek1k" }
        .combine(Channel.of(1..1))
    gwas_permute_bed_files = PERMUTE_BED_GWAS(gwas_rep_bed_files)

    pb_quasar_gwas_perm_input = pb_quasar_input
        .filter { it[0].dataset == "onek1k" && it[0].is_full_data && it[0].int_cov == "none" }
        .filter { it[0].cell_type == "Plasma" }
        .filter {
            (it[0].model == "lm" && it[0].pb_type == "logcounts") ||
            (it[0].model == "p_glmm_id" && it[0].pb_type == "counts")
        }
        .combine(Channel.from(1..22))
        .map { info, pheno, covs, bed, grm, pheno_chr ->
          tuple(info + [pheno_chr: pheno_chr as int], pheno, covs, bed)
        }
        .map { info, pheno, covs, bed ->
          tuple([info.dataset, info.chr], info, pheno, covs, bed)
        }
        .combine(gwas_permute_bed_files.map { ds, chr, pb -> tuple([ds, chr], pb) }, by: 0)
        .map({ it -> [it[1], it[2], it[3], it[5]]})

    pb_quasar_gwas_perm = RUN_QUASAR_PB_GWAS_PERM(pb_quasar_gwas_perm_input)

    // Disabled for now.
    // sc_quasar_gwas_perm_input = sc_quasar_input
    //     .filter({it[0].model == "lmm_sc"})
    //     .filter({it[0].cov_spec == "bulk_pca"})
    //     .filter({it[0].is_full_data})
    //     .filter({it[0].cell_type == "B_IN"})
    //     .combine(Channel.from(1..22))
    //     .map { info, sc_pheno, covs, anno, bed, pheno_chr ->
    //      tuple(info + [pheno_chr: pheno_chr as int], sc_pheno, covs, anno, bed)
    //     }
    //     .map { info, sc_pheno, covs, anno, bed ->
    //       tuple([info.dataset, info.chr], info, sc_pheno, covs, anno, bed)
    //     }
    //     .combine(gwas_permute_bed_files.map { ds, chr, pb -> tuple([ds, chr], pb) }, by: 0)
    //     .map({ it -> [it[1], it[2], it[3], it[4], it[6]]})
    //     .filter({it[0].pheno_chr== 1.0d})
    // sc_quasar_gwas_perm = RUN_QUASAR_SC_GWAS_PERM(sc_quasar_gwas_perm_input)
    sc_quasar_gwas_perm = Channel.empty()

    perm_int = PERM_INTERACTIONS(
        pb_covs,
        int_cov,
        pb_quasar_input,
        pruned_snps,
        gene_properties,
        sc_covs,
        sc_quasar_input_full,
        sc_counts
    )
    perm_int_pb_quasar_filt = perm_int.perm_int_pb_quasar_filt
    perm_int_sc_quasar_filt = perm_int.perm_int_sc_quasar_filt
    perm_int_sc_quasar_within_filt = perm_int.perm_int_sc_quasar_within_filt
    perm_int_sc_quasar_logcount_filt = perm_int.perm_int_sc_quasar_logcount_filt
    perm_scpc_geno_filt = perm_int.perm_scpc_geno_filt
    perm_scpc_cov_filt = perm_int.perm_scpc_cov_filt

    // Paper manifests / plots stay on the CSD3 datasets. Cytoimmgen publishes
    // QuASAR outputs via RUN_QUASAR_SC_CYTOIMMGEN and skips this block.
    // A Randolph-only run keeps the manifests and the PB-LM vs p_glmm_sc power
    // plot, and skips the OneK1K figure processes.
    def wants_paper_plots = active_datasets.any { it != "cytoimmgen" }
    def randolph_only = active_datasets.every { it == "randolph" }
    if (wants_paper_plots) {
        COLLECT_MANIFESTS(
            gene_properties,
            pb_quasar,
            sc_quasar,
            sc_offset_quasar,
            seacells_groups,
            seacells_out.sizes,
            sc_quasar_gwas,
            pb_quasar_gwas,
            pc_gwas,
            pc_sc_gwas,
            sc_quasar_gwas_perm,
            pb_quasar_gwas_perm,
            perm_int_pb_quasar_filt,
            perm_int_sc_quasar_filt,
            perm_int_sc_quasar_within_filt,
            perm_int_sc_quasar_logcount_filt,
            perm_sc_quasar_filt,
            perm_pb_quasar_filt,
            skipped_combos,
            perm_scpc_geno_filt,
            perm_scpc_cov_filt
        )

        if (randolph_only) {
            PLOT_POWER_QUASAR(
                COLLECT_MANIFESTS.out.pb_quasar_file,
                COLLECT_MANIFESTS.out.sc_quasar_file
            )
        } else {
        RUN_PLOTS(
            COLLECT_MANIFESTS.out.gene_properties_file,
            COLLECT_MANIFESTS.out.pb_quasar_file,
            COLLECT_MANIFESTS.out.sc_quasar_file,
            COLLECT_MANIFESTS.out.sc_offset_quasar_file,
            COLLECT_MANIFESTS.out.seacells_file,
            COLLECT_MANIFESTS.out.sc_quasar_gwas_file,
            COLLECT_MANIFESTS.out.pb_quasar_gwas_file,
            COLLECT_MANIFESTS.out.pc_gwas_file,
            COLLECT_MANIFESTS.out.pc_sc_gwas_file,
            COLLECT_MANIFESTS.out.sc_quasar_gwas_perm_file,
            COLLECT_MANIFESTS.out.pb_quasar_gwas_perm_file,
            COLLECT_MANIFESTS.out.perm_int_pb_quasar_file,
            COLLECT_MANIFESTS.out.sc_quasar_perm_int_file,
            COLLECT_MANIFESTS.out.sc_quasar_perm_int_within_file,
            COLLECT_MANIFESTS.out.sc_quasar_perm_int_logcount_file,
            COLLECT_MANIFESTS.out.perm_sc_quasar_file,
            COLLECT_MANIFESTS.out.perm_sc_quasar_spa_file,
            COLLECT_MANIFESTS.out.perm_pb_quasar_file,
            COLLECT_MANIFESTS.out.skipped_combos_file,
            saigeqtl_file,
            castie_file,
            cluster_size_ch.plots,
            tremor_tensorqtl_compare,
            dataset_qc,
            active_datasets,
            gene_map,
            all_bed,
            sc_preprocess_input,
            sc_covs,
            gene_filter_stats,
            anno_bed
                .filter { dataset, _bed -> dataset == "onek1k" }
                .map { _dataset, bed -> bed },
            ciita_region_input,
            COLLECT_MANIFESTS.out.scpc_perm_file
        )
        }
    }
}
