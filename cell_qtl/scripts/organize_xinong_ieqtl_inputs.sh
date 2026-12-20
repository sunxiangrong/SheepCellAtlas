#!/usr/bin/env bash

set -euo pipefail

: "${BASE:=<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL_rebuild}"
: "${LEGACY_EQTL_ROOT:=<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/v4.interaction/v3.cell/dir}"
: "${SAMPLE_MANIFEST:=<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/sample_ind_tis.tsv}"
: "${MAPPING_TSV:=<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL_rebuild/00.inputs/reference_mapping/bulk_to_sc_mapping.tsv}"

INPUT_ROOT="${BASE}/00.inputs"
MANIFEST_DIR="${INPUT_ROOT}/00.sample_manifest"
MAPPING_DIR="${INPUT_ROOT}/01.reference_mapping"
EQTL_DIR="${INPUT_ROOT}/02.bulk_eqtl_inputs"

mkdir -p "${MANIFEST_DIR}" "${MAPPING_DIR}" "${EQTL_DIR}"

ln -sfn "${SAMPLE_MANIFEST}" "${MANIFEST_DIR}/sample_ind_tis.tsv"

if [[ -f "${MAPPING_TSV}" ]]; then
  ln -sfn "${MAPPING_TSV}" "${MAPPING_DIR}/bulk_to_sc_mapping.tsv"
fi

ln -sfn "${LEGACY_EQTL_ROOT}" "${EQTL_DIR}/current"

printf 'sample_manifest\t%s\n' "${MANIFEST_DIR}/sample_ind_tis.tsv"
printf 'reference_mapping\t%s\n' "${MAPPING_DIR}/bulk_to_sc_mapping.tsv"
printf 'bulk_eqtl_inputs\t%s\n' "${EQTL_DIR}/current"
