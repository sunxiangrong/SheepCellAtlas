#!/usr/bin/env bash

set -euo pipefail

: "${OMIGA_BIN:=}"
: "${PREFIX:=ieqtl_run}"
: "${GENO_PREFIX:?set GENO_PREFIX to the PLINK genotype prefix}"
: "${PHENO_FILE:?set PHENO_FILE to the phenotype file}"
: "${COVAR_FILE:?set COVAR_FILE to the covariate file used in cis-eQTL}"
: "${INTERACTION_FILE:?set INTERACTION_FILE to the interaction.tsv file}"
: "${INTERACTION_NAME:?set INTERACTION_NAME to the selected cell type name}"
: "${OUTPUT_DIR:=}"

if [[ -z "${OMIGA_BIN}" ]]; then
  for candidate in \
    "<CLUSTER_HOME>/software/OmiGA-build-v1.0.1.250113_beta/bin/omiga" \
    "<HPC_ROOT>/OmiGA-build-v1.1.0-beta.1+250817/bin/OmiGA"
  do
    if [[ -x "${candidate}" ]]; then
      OMIGA_BIN="${candidate}"
      break
    fi
  done
fi

if [[ -z "${OMIGA_BIN}" || ! -x "${OMIGA_BIN}" ]]; then
  echo "OMIGA_BIN is not executable. Set OMIGA_BIN explicitly." >&2
  exit 1
fi

extra_args=()

if [[ -n "${PHENO_ANNOT:-}" ]]; then
  extra_args+=(--pheno-annot "$PHENO_ANNOT")
fi

if [[ -n "${ID_MAP:-}" ]]; then
  extra_args+=(--id-map "$ID_MAP")
fi

if [[ -n "${CIS_FILE:-}" ]]; then
  extra_args+=(--cis-file "$CIS_FILE")
fi

if [[ -n "${PERMUTATIONS:-}" ]]; then
  extra_args+=(--permutations "$PERMUTATIONS")
fi

if [[ -n "${CIS_WINDOW:-}" ]]; then
  extra_args+=(--cis-window "$CIS_WINDOW")
fi

if [[ -n "${DPROP_PC_COVAR:-}" ]]; then
  extra_args+=(--dprop-pc-covar "$DPROP_PC_COVAR")
fi

if [[ -n "${RM_COLLINEAR_COVAR:-}" ]]; then
  extra_args+=(--rm-collinear-covar "$RM_COLLINEAR_COVAR")
fi

if [[ "${NORMALIZED_INTERACTION:-1}" == "1" ]]; then
  extra_args+=(--normalized-interaction)
fi

if [[ "${NO_ADD_INTERACTION_TO_COVAR:-0}" == "1" ]]; then
  extra_args+=(--no-add-interaction-to-covar)
fi

if [[ -n "${THREADS:-}" ]]; then
  extra_args+=(--threads "$THREADS")
fi

if [[ "${FORCE_DOUBLE_PRECISION:-1}" == "1" ]]; then
  extra_args+=(--force-double-precision)
fi

if [[ -n "${MAF_THRESHOLD:-}" ]]; then
  extra_args+=(--maf-threshold "$MAF_THRESHOLD")
fi

if [[ -n "${OUTPUT_DIR}" ]]; then
  extra_args+=(--output-dir "$OUTPUT_DIR")
fi

cmd=(
  "$OMIGA_BIN"
  --prefix "$PREFIX"
  --mode cis_interaction
  --genotype "$GENO_PREFIX"
  --phenotype "$PHENO_FILE"
  --covariates "$COVAR_FILE"
  --interaction "$INTERACTION_FILE"
  --interaction-name "$INTERACTION_NAME"
  "${extra_args[@]}"
)

printf 'Running command:\n'
printf '%q ' "${cmd[@]}"
printf '\n'

"${cmd[@]}"
