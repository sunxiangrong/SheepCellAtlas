#!/usr/bin/env bash

set -euo pipefail

: "${BASE:=<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL_rebuild}"
: "${COUNT_MATRIX:=<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/sheep.PCGlnc.gene.merged.count.txt}"
: "${MANIFEST:=<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/sample_ind_tis.tsv}"
: "${SC_REF_DIR:=<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/08.single_cell/01_rds}"
: "${R_EXEC:=<CLUSTER_HOME>/anaconda3/envs/R4.4_dwls/bin/R}"
: "${FAT_MEM_THRESHOLD:=260}"
: "${SKIP_MERGED_BUILD:=0}"
: "${SCHED_PROFILE:=/opt/jhinno/unischeduler/etc/profile.unischeduler}"

SCRIPT_DIR="${BASE}/01.scripts"
INPUT_DIR="${BASE}/00.inputs"
PAIR_FILE="${INPUT_DIR}/reference_mapping/tpm_rerun_pairs.tsv"
COUNT_SPLIT_DIR="${INPUT_DIR}/bulk_count_by_tissue"
MERGED_REF_DIR="${INPUT_DIR}/sc_references_merged"
RUN_DIR="${INPUT_DIR}/dwls_count_results"
LOG_DIR="${BASE}/05.logs"

mkdir -p "${COUNT_SPLIT_DIR}" "${MERGED_REF_DIR}" "${RUN_DIR}" "${LOG_DIR}"

if [[ -f "${SCHED_PROFILE}" ]]; then
  # jsub/jjobs are only available after initializing unischeduler.
  # shellcheck disable=SC1090
  export PYTHONPATH="${PYTHONPATH:-}"
  set +u
  source "${SCHED_PROFILE}"
  set -u
fi

if ! command -v jsub >/dev/null 2>&1; then
  echo "jsub not found; failed to initialize scheduler environment" >&2
  exit 1
fi

run_r_script() {
  local script_path=$1
  shift
  "${R_EXEC}" --slave --vanilla --args "$@" < "${script_path}"
}

if ! "${R_EXEC}" --slave --vanilla -e 'library(DWLS); library(SeuratObject); library(future.apply)'; then
  echo "R environment check failed for ${R_EXEC}" >&2
  exit 1
fi

if [[ ! -f "${COUNT_SPLIT_DIR}/Blood.txt" ]]; then
  python3 "${SCRIPT_DIR}/split_xinong_bulk_by_tissue.py" \
    --matrix "${COUNT_MATRIX}" \
    --manifest "${MANIFEST}" \
    --outdir "${COUNT_SPLIT_DIR}" \
    --gene-column Geneid
fi

if [[ "${SKIP_MERGED_BUILD}" != "1" ]]; then
  run_r_script "${SCRIPT_DIR}/build_merged_sc_references.R" "${SC_REF_DIR}" "${MERGED_REF_DIR}"
fi

tail -n +2 "${PAIR_FILE}" | while IFS=$'\t' read -r pair bulk_tissue sc_reference mem_gb reason; do
  bulk_file="${COUNT_SPLIT_DIR}/${bulk_tissue}.txt"
  out_dir="${RUN_DIR}/${pair}"
  mkdir -p "${out_dir}"

  if [[ -f "${SC_REF_DIR}/${sc_reference}_annotation.rds" ]]; then
    sc_file="${SC_REF_DIR}/${sc_reference}_annotation.rds"
  elif [[ -f "${MERGED_REF_DIR}/${sc_reference}_annotation.rds" ]]; then
    sc_file="${MERGED_REF_DIR}/${sc_reference}_annotation.rds"
  else
    echo "Missing sc reference for ${pair}: ${sc_reference}" >&2
    continue
  fi

  if [[ ! -f "${bulk_file}" ]]; then
    echo "Missing bulk tissue file for ${pair}: ${bulk_file}" >&2
    continue
  fi

  queue="normal"
  mem_per_core_gb=8
  max_cores=64
  if (( mem_gb >= FAT_MEM_THRESHOLD )) || [[ "${sc_reference}" == *_merged ]]; then
    queue="fat"
    mem_per_core_gb=16
    max_cores=96
  fi

  ncores=$(( (mem_gb + mem_per_core_gb - 1) / mem_per_core_gb ))
  if (( ncores < 1 )); then
    ncores=1
  elif (( ncores > max_cores )); then
    ncores=max_cores
  fi
  mem_mb=$(( mem_gb * 1024 ))

  job_name="DWLS_count_${pair}"
  echo "Submitting ${job_name} to ${queue}: mem=${mem_gb}G cores=${ncores} ref=${sc_reference}"
  batch_cmd="exec ${R_EXEC} --slave --vanilla --args ${sc_file} ${bulk_file} ${out_dir} < ${SCRIPT_DIR}/run_dwls_deconvolution.R"
  jsub -q "${queue}" \
    -n "${ncores}" \
    -M "${mem_mb}" \
    -R "span[hosts=1]" \
    -J "${job_name}" \
    -e "${LOG_DIR}/${job_name}.%J.log" \
    -o "${LOG_DIR}/${job_name}.%J.log" \
    "bash -lc '${batch_cmd}'"
done
