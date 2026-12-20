#!/usr/bin/env bash

set -euo pipefail

: "${SRC:=<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/ind_tis_sample_melt40.tsv}"
: "${OUT:=<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/sample_ind_tis.tsv}"

awk 'BEGIN{OFS="\t"; print "sample","individual","tissue"} {print $3,$1"_"$2,$2}' "$SRC" > "$OUT"

printf 'Wrote: %s\n' "$OUT"
sed -n '1,10p' "$OUT"
wc -l "$OUT"
