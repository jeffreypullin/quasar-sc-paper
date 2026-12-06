time /home/jp2045/quasar/build/quasar \
  --plink /home/jp2045/quasar-sc-paper/data/nextflow/7c/89aa438c2e67cc1dc78369c4ba2901/onek1k-chr2 \
  --sc-pheno /home/jp2045/quasar-sc-paper/data/nextflow/e6/8a8d10b8d407b616c0b361d81f2f46/onek1k-CD4_NC-sc-pheno.tsv \
  --anno /home/jp2045/quasar-sc-paper/data/nextflow/e2/8e5d7ad37f3f0f7199d1b51a68513c/onek1k-annot.bed \
  --cov /home/jp2045/quasar-sc-paper/data/nextflow/bc/230222ae87e6c8b38baa6ff4d6642b/onek1k-CD4_NC-bulk_pca-covs.tsv \
  --out onek1k-chr2-CD4_NC-p_glmm_sc-counts-none-Knone \
  --model p_glmm_sc \
  --mode cis \
  --verbose
