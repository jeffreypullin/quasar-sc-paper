#!/usr/bin/env bash
set -euo pipefail

finngen_dir=$1
windows=$2
out=$3

printf 'name\tchrom\tpos\tref\talt\trsids\tnearest_genes\tpval\tmlogp\tbeta\tsebeta\taf_alt\taf_alt_cases\taf_alt_controls\n' > "$out"
awk -F'\t' 'NR>1 {print $1"\t"$2"\t"$5"\t"$6"\t"$7}' "$windows" |
while IFS=$'\t' read -r name phenocode chr start end; do
  tabix "${finngen_dir}/finngen_R13_${phenocode}.gz" "${chr}:${start}-${end}" |
    awk -F'\t' -v name="$name" 'BEGIN{OFS="\t"} {print name, $1, $2, $3, $4, $5, $6, $7, $8, $9, $10, $11, $12, $13}' \
    || exit 1
done >> "$out"
