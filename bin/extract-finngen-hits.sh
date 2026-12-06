#!/usr/bin/env bash
set -euo pipefail

finngen_dir=$1
out=$2
gws_p=5e-8

printf 'phenocode\tchr\tpos\trsid\tpval\n' > "$out"
for gz in "$finngen_dir"/finngen_R13_*.gz; do
  base=$(basename "$gz" .gz)
  pheno=${base#finngen_R13_}
  gzip -cd "$gz" | awk -F'\t' -v pheno="$pheno" -v p="$gws_p" \
    'NR>1 && ($7+0)<p {print pheno"\t"$1"\t"$2"\t"$5"\t"$7}' >> "$out"
done
