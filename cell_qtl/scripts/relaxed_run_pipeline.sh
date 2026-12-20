#!/bin/bash
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "${SCRIPT_DIR}/config.sh"

TARGET_BULK_TISSUE=${1:-}

mkdir -p "${INTERACTION_DIR}" "${SUMMARY_DIR}" "${LOG_DIR}" "${OMIGA_OUTPUT_DIR}"

"${RSCRIPT_BIN}" "${SCRIPT_DIR}/01_prepare_interaction_terms.R" \
  "${DECONV_DIR}" \
  "${BULK_QTL_DIR}" \
  "${MEDIAN_PROPORTION_CUTOFF}" \
  "${INTERACTION_DIR}" \
  "${SUMMARY_DIR}/interaction_manifest.${DECONV_MODE}.tsv"

bash "${SCRIPT_DIR}/02_submit_omiga_jobs.sh" "${TARGET_BULK_TISSUE}"
