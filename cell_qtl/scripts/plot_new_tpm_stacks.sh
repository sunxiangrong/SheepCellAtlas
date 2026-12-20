#!/usr/bin/env bash

set -euo pipefail

: "${BASE:=<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL_rebuild}"
: "${INPUT_DIR:=${BASE}/00.inputs/dwls_tpm_results}"
: "${SCRIPT:=${BASE}/01.scripts/plot_deconvolution_stacks.py}"
: "${OUT_ROOT:=${BASE}/04.summary/tpm_incremental_stacks}"

mkdir -p "${OUT_ROOT}"

tmp_pair_file="$(mktemp)"
cleanup() {
  rm -f "${tmp_pair_file}"
}
trap cleanup EXIT

plotted_n=0
skipped_n=0

for pair_dir in "${INPUT_DIR}"/*; do
  [[ -d "${pair_dir}" ]] || continue
  pair="$(basename "${pair_dir}")"

  final_txt=""
  for f in "${pair_dir}"/*.txt; do
    [[ -f "${f}" ]] || continue
    bn="$(basename "${f}")"
    case "${bn}" in
      celltype_name_map.tsv|interaction.tsv|keep_samples.tsv)
        continue
        ;;
      *)
        final_txt="${f}"
        break
        ;;
    esac
  done

  # Skip unfinished pairs.
  [[ -n "${final_txt}" ]] || continue

  tissue="$(basename "${final_txt}" .txt)"
  pair_out="${OUT_ROOT}/${pair}"
  mkdir -p "${pair_out}"

  expected_png="${pair_out}/DWLS_stacked_bar_top1_${tissue}.txt.png"
  if [[ -f "${expected_png}" ]]; then
    skipped_n=$((skipped_n + 1))
    continue
  fi

  printf 'pair\tbulk_tissue\n%s\t%s\n' "${pair}" "${tissue}" > "${tmp_pair_file}"

  python3 "${SCRIPT}" \
    --input-dir "${INPUT_DIR}" \
    --pair-file "${tmp_pair_file}" \
    --output-dir "${pair_out}"

  plotted_n=$((plotted_n + 1))
done

echo "DONE: plotted=${plotted_n}, skipped_existing=${skipped_n}, out=${OUT_ROOT}"
