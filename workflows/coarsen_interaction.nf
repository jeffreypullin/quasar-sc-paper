include { RUN_QUASAR_SC_COARSEN } from '../modules/quasar'

// B_all continuous-pseudotime interaction with --coarsen-cells m in {5, 10, 20}.
workflow COARSEN_INTERACTION {
    take:
    sc_quasar_input_full

    main:
    sc_quasar_coarsen = RUN_QUASAR_SC_COARSEN(
        sc_quasar_input_full
            .filter { Utils.keepScQuasarTemp(it[0]) }
            .filter { info, _sc_pheno, _covs, _anno, _plink, _cell_groups ->
                info.model == "p_glmm_sc"
                    && info.data_type == "counts"
                    && info.k == "none"
                    && info.int_cov == "pseudotime"
                    && info.cell_type == "B_all"
                    && info.is_full_data
                    && !info.ablate
            }
            .combine(Channel.of(5, 10, 20))
            .map { info, sc_pheno, covs, anno, plink, cell_groups, m ->
                tuple(info + [coarsen_cells: m], sc_pheno, covs, anno, plink, cell_groups)
            }
    )

    emit:
    sc_quasar_coarsen
}
