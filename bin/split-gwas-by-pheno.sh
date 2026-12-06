#!/usr/bin/env bash
set -euo pipefail

gwas=$1
windows=$2
out_dir=$3
mkdir -p "$out_dir"

awk -F'\t' -v out_dir="$out_dir" '
NR == FNR {
  if (FNR > 1) pheno[$1] = $2
  next
}
FNR == 1 { header = $0; next }
{
  p = pheno[$1]
  if (p == "") next
  path = out_dir "/" p ".tsv"
  if (!(p in seen)) {
    print header > path
    seen[p] = 1
  }
  print >> path
}
' "$windows" "$gwas"
