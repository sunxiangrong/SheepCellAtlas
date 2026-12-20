#!/usr/bin/env bash

set -euo pipefail

: "${BASE:=<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL_rebuild}"
: "${INPUT_DIR:=${BASE}/00.inputs/dwls_tpm_results}"
: "${SCRIPT:=${BASE}/01.scripts/plot_deconvolution_stacks.py}"
: "${OUT_DIR:=${BASE}/04.summary/tpm_remaining_stacks}"

mkdir -p "${OUT_DIR}"

PAIR_FILE="${OUT_DIR}/remaining_tpm_pairs.tsv"
cat > "${PAIR_FILE}" <<'EOF'
pair	bulk_tissue
Brain_Brain_merged	Brain
Rumen_Rumen	Rumen
EOF

python3 "${SCRIPT}" \
  --input-dir "${INPUT_DIR}" \
  --pair-file "${PAIR_FILE}" \
  --output-dir "${OUT_DIR}"

echo "DONE: ${OUT_DIR}"
