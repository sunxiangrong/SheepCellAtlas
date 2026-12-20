#!/usr/bin/env bash

set -euo pipefail

: "${BASE:=<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL_rebuild}"
: "${SC_REF_DIR:=<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/08.single_cell/01_rds}"
: "${R_EXEC:=<CLUSTER_HOME>/anaconda3/envs/scrna/bin/Rscript}"

SCRIPT_DIR="${BASE}/01.scripts"
MERGED_REF_DIR="${BASE}/00.inputs/sc_references_merged"
LOG_DIR="${BASE}/05.logs"

mkdir -p "${MERGED_REF_DIR}" "${LOG_DIR}"

submit_target() {
  local target="$1"
  local mem_gb="$2"
  local ncores="$3"
  local mem_mb=$(( mem_gb * 1024 ))
  local job_name="build_${target}"

  echo "Submitting ${job_name} to fat: mem=${mem_gb}G cores=${ncores}"
  jsub -q fat \
    -n "${ncores}" \
    -M "${mem_mb}" \
    -R "span[hosts=1]" \
    -J "${job_name}" \
    -e "${LOG_DIR}/${job_name}.%J.log" \
    -o "${LOG_DIR}/${job_name}.%J.log" \
    "${R_EXEC} ${SCRIPT_DIR}/build_merged_sc_references.R ${SC_REF_DIR} ${MERGED_REF_DIR} ${target}"
}

submit_target "Brain_merged" 320 24
submit_target "Small_intestine_merged" 220 16
submit_target "Large_intestine_merged" 180 12
