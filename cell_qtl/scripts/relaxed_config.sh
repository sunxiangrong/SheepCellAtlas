#!/bin/bash

PIPELINE_ROOT="<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL"
DECONV_MODE="${DECONV_MODE:-count}"

DECONV_COUNT_DIR="${PIPELINE_ROOT}/00.inputs/03.deconv_relaxed_count"
DECONV_TPM_DIR="${PIPELINE_ROOT}/00.inputs/04.deconv_relaxed_tpm"
BULK_QTL_DIR="${PIPELINE_ROOT}/00.inputs/02.bulk_eqtl_inputs"

if [[ "${DECONV_MODE}" == "tpm" ]]; then
  DECONV_DIR="${DECONV_TPM_DIR}"
  INTERACTION_DIR="${PIPELINE_ROOT}/02.interaction_terms/11.relaxed_tpm"
  OMIGA_OUTPUT_DIR="${PIPELINE_ROOT}/03.omiga_output/11.relaxed_tpm"
  SUMMARY_DIR="${PIPELINE_ROOT}/04.summary/11.relaxed_tpm"
  LOG_DIR="${PIPELINE_ROOT}/06.logs/11.relaxed_tpm"
else
  DECONV_DIR="${DECONV_COUNT_DIR}"
  INTERACTION_DIR="${PIPELINE_ROOT}/02.interaction_terms/10.relaxed_count"
  OMIGA_OUTPUT_DIR="${PIPELINE_ROOT}/03.omiga_output/10.relaxed_count"
  SUMMARY_DIR="${PIPELINE_ROOT}/04.summary/10.relaxed_count"
  LOG_DIR="${PIPELINE_ROOT}/06.logs/10.relaxed_count"
fi

TENSORQTL_PYTHON="<CLUSTER_HOME>/anaconda3/envs/tensorQTL/bin/python3"
OMIGA_BIN="<CLUSTER_HOME>/software/OmiGA-build-v1.0.1.250113_beta/bin/omiga"
RSCRIPT_BIN="<CLUSTER_HOME>/anaconda3/envs/scrna/bin/Rscript"

MEDIAN_PROPORTION_CUTOFF="0.1"
MAF_THRESHOLD_INTERACTION="0.05"
SEED="9527"
QUEUE="normal"
GPU_QUEUE="gpu"
GPU_RESOURCE='1 mig=1'
