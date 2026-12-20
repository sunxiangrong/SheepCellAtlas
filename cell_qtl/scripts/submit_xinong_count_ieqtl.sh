#!/usr/bin/env bash

set -euo pipefail

export PYTHONPATH="${PYTHONPATH-}"

if [[ -f /opt/jhinno/unischeduler/etc/profile.unischeduler ]]; then
  # Needed on xinong for jsub/jjobs.
  source /opt/jhinno/unischeduler/etc/profile.unischeduler
fi

: "${BASE:=<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL_rebuild}"
: "${MODE:=count}"
: "${FRACTION_THRESHOLD:=0.05}"
: "${QUEUE:=normal}"
: "${MEM_GB:=32}"
: "${THREADS:=}"
: "${SUBMIT:=1}"
: "${TISSUE_FILTER:=}"
: "${CELL_TYPE_FILTER:=}"
: "${OMIGA_BIN:=}"

has_deconv_txt() {
  local root="$1"
  [[ -d "${root}" ]] || return 1
  find "${root}" -maxdepth 2 -type f -name '*.txt' ! -name 'celltype_name_map.tsv' | head -n 1 | grep -q .
}

if [[ -z "${DECONV_ROOT:-}" ]]; then
  if [[ "${MODE}" == "tpm" ]]; then
    DECONV_ROOT="${BASE}/02.deconvolution/00.dwls_tpm_results"
    if ! has_deconv_txt "${DECONV_ROOT}"; then
      DECONV_ROOT="${BASE}/00.inputs/dwls_tpm_results"
    fi
  else
    DECONV_ROOT="${BASE}/02.deconvolution/01.dwls_count_results"
    if ! has_deconv_txt "${DECONV_ROOT}"; then
      DECONV_ROOT="${BASE}/00.inputs/dwls_count_results"
    fi
    if ! has_deconv_txt "${DECONV_ROOT}"; then
      DECONV_ROOT="<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/v4.interaction/v3.cell/00.DWLS_count_results"
    fi
  fi
fi

MANIFEST="${SAMPLE_MANIFEST:-${BASE}/00.inputs/00.sample_manifest/sample_ind_tis.tsv}"
if [[ ! -f "${MANIFEST}" ]]; then
  MANIFEST="${BASE}/00.inputs/sample_manifest/sample_ind_tis.tsv"
fi
if [[ ! -f "${MANIFEST}" ]]; then
  MANIFEST="<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/sample_ind_tis.tsv"
fi

EQTL_INPUT_ROOT="${EQTL_INPUT_ROOT:-${BASE}/00.inputs/02.bulk_eqtl_inputs/current}"
if [[ ! -d "${EQTL_INPUT_ROOT}" ]]; then
  EQTL_INPUT_ROOT="${BASE}/00.inputs/bulk_eqtl_inputs"
fi
if [[ ! -d "${EQTL_INPUT_ROOT}" ]]; then
  EQTL_INPUT_ROOT="<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/v4.interaction/v3.cell/dir"
fi

INTERACTION_ROOT="${INTERACTION_ROOT:-${BASE}/02.interaction_terms/01.${MODE}}"
OMIGA_ROOT="${OMIGA_ROOT:-${BASE}/03.omiga_output/01.${MODE}}"
SUMMARY_ROOT="${SUMMARY_ROOT:-${BASE}/04.summary/01.${MODE}_ieqtl}"
LOG_ROOT="${LOG_ROOT:-${BASE}/05.logs/01.${MODE}_ieqtl}"

SCRIPT_DIR="${BASE}/01.scripts"
PREP_SCRIPT="${SCRIPT_DIR}/prepare_ieqtl_inputs.py"
OMIGA_SCRIPT="${SCRIPT_DIR}/run_ieqtl_omiga.sh"

mkdir -p "${INTERACTION_ROOT}" "${OMIGA_ROOT}" "${SUMMARY_ROOT}" "${LOG_ROOT}"

MANIFEST_TSV="${SUMMARY_ROOT}/${MODE}_interaction_manifest.tsv"
if [[ ! -f "${MANIFEST_TSV}" ]]; then
  printf 'pair\ttissue\tcell_type\tdeconv_file\tinteraction_dir\tomiga_dir\n' > "${MANIFEST_TSV}"
fi

calc_threads() {
  local queue="$1"
  local mem_gb="$2"
  local ratio=8
  local max_threads=64

  if [[ "${queue}" == "fat" ]]; then
    ratio=16
    max_threads=96
  fi

  local threads=$(( (mem_gb + ratio - 1) / ratio ))
  if (( threads < 1 )); then
    threads=1
  fi
  if (( threads > max_threads )); then
    threads="${max_threads}"
  fi
  printf '%s\n' "${threads}"
}

JOB_THREADS="${THREADS:-$(calc_threads "${QUEUE}" "${MEM_GB}")}"

submit_one() {
  local pair="$1"
  local tissue="$2"
  local cell_type="$3"
  local cell_safe="$4"
  local interaction_dir="$5"
  local eqtl_tissue_root="$6"

  local geno_prefix="${eqtl_tissue_root}/genotypes/${tissue}"
  local pheno_file="${eqtl_tissue_root}/phenotypes/${tissue}.expression.bed.gz"
  local covar_file="${eqtl_tissue_root}/covFile/${tissue}.tsv"
  local out_dir="${OMIGA_ROOT}/${tissue}"
  local log_file="${LOG_ROOT}/${MODE}.${pair}.${cell_safe}.%J.log"
  local wrapper="${LOG_ROOT}/${MODE}.${pair}.${cell_safe}.wrapper.sh"
  local job_name="ieqtl_${MODE}_${pair}_${cell_safe}"
  local qtl_gz="${out_dir}/${cell_type}.cis_qtl.txt.gz"
  local iegene_gz="${out_dir}/${cell_type}.cis_qtl.iegene.txt.gz"

  mkdir -p "${out_dir}"

  if [[ -s "${qtl_gz}" && -s "${iegene_gz}" ]]; then
    printf 'SKIP_DONE\t%s\t%s\t%s\n' "${pair}" "${cell_type}" "${out_dir}"
    return 0
  fi

  cat > "${wrapper}" <<EOF
#!/usr/bin/env bash
set -euo pipefail
export OMIGA_BIN="${OMIGA_BIN}"
export PREFIX="${cell_type}"
export GENO_PREFIX="${geno_prefix}"
export PHENO_FILE="${pheno_file}"
export COVAR_FILE="${covar_file}"
export INTERACTION_FILE="${interaction_dir}/interaction.tsv"
export INTERACTION_NAME="${cell_type}"
export OUTPUT_DIR="${out_dir}"
export THREADS="${JOB_THREADS}"
export MAF_THRESHOLD="0.05"
bash "${OMIGA_SCRIPT}"
zcat "${out_dir}/${cell_type}.cis_qtl.txt.gz" | \\
awk 'NR==1{print \$0"\\tis_eGene"; next} {flag=((\$16<0.05 && \$14<\$15)?"TRUE":"FALSE"); print \$0"\\t"flag}' | \\
gzip -c > "${out_dir}/${cell_type}.cis_qtl.iegene.txt.gz"
EOF
  chmod +x "${wrapper}"

  if [[ "${SUBMIT}" == "1" ]]; then
    jsub -q "${QUEUE}" -n "${JOB_THREADS}" -R "rusage[mem=$((MEM_GB * 1024))] span[hosts=1]" \
      -J "${job_name}" \
      -e "${log_file}" \
      -o "${log_file}" \
      "bash ${wrapper}"
  else
    printf 'DRYRUN\t%s\t%s\t%s\n' "${pair}" "${cell_type}" "${wrapper}"
  fi
}

for path in "${DECONV_ROOT}"/*; do
  [[ -e "${path}" ]] || continue
  pair=""
  deconv_file=""
  if [[ -d "${path}" ]]; then
    pair="$(basename "${path}")"
    deconv_file="$(find "${path}" -maxdepth 1 -type f -name '*.txt' ! -name 'celltype_name_map.tsv' | head -n 1 || true)"
    tissue="$(basename "${deconv_file}" .txt)"
  elif [[ -f "${path}" && "${path}" == *.txt ]]; then
    deconv_file="${path}"
    pair="$(basename "${path}" .txt)"
    tissue="${pair%_*}"
  fi
  [[ -n "${deconv_file}" ]] || continue
  if [[ -n "${TISSUE_FILTER}" && "${tissue}" != "${TISSUE_FILTER}" ]]; then
    continue
  fi

  eqtl_tissue_root="${EQTL_INPUT_ROOT}/${tissue}"
  [[ -d "${eqtl_tissue_root}" ]] || continue
  [[ -f "${eqtl_tissue_root}/genotypes/${tissue}.bed" ]] || continue
  [[ -f "${eqtl_tissue_root}/phenotypes/${tissue}.expression.bed.gz" ]] || continue
  [[ -f "${eqtl_tissue_root}/covFile/${tissue}.tsv" ]] || continue

  while IFS= read -r cell_type; do
    [[ -n "${cell_type}" ]] || continue
    if [[ -n "${CELL_TYPE_FILTER}" && "${cell_type}" != "${CELL_TYPE_FILTER}" ]]; then
      continue
    fi

    cell_safe="$(python - <<'PY' "${cell_type}"
import re, sys
name = sys.argv[1]
name = re.sub(r'[^A-Za-z0-9._-]+', '_', name).strip('_')
print(name or 'celltype')
PY
)"

    interaction_dir="${INTERACTION_ROOT}/${tissue}/${cell_safe}"
    out_dir="${OMIGA_ROOT}/${tissue}"
    qtl_gz="${out_dir}/${cell_type}.cis_qtl.txt.gz"
    iegene_gz="${out_dir}/${cell_type}.cis_qtl.iegene.txt.gz"
    mkdir -p "${interaction_dir}"

    if [[ -s "${qtl_gz}" && -s "${iegene_gz}" ]]; then
      printf 'SKIP_DONE\t%s\t%s\t%s\n' "${pair}" "${cell_type}" "${out_dir}"
      continue
    fi

    if python "${PREP_SCRIPT}" \
      --deconv "${deconv_file}" \
      --tissue "${tissue}" \
      --cell-type "${cell_type}" \
      --covariate-file "${eqtl_tissue_root}/covFile/${tissue}.tsv" \
      --skip-manifest \
      --inverse-normal \
      --outdir "${interaction_dir}" \
      --fraction-threshold "${FRACTION_THRESHOLD}" \
      > "${interaction_dir}/prepare.stdout.log" \
      2> "${interaction_dir}/prepare.stderr.log"; then
      printf '%s\t%s\t%s\t%s\t%s\t%s\n' \
        "${pair}" "${tissue}" "${cell_type}" "${deconv_file}" "${interaction_dir}" "${OMIGA_ROOT}/${tissue}" \
        >> "${MANIFEST_TSV}"
      submit_one "${pair}" "${tissue}" "${cell_type}" "${cell_safe}" "${interaction_dir}" "${eqtl_tissue_root}"
    fi
  done < <(python - <<'PY' "${deconv_file}"
import pandas as pd
import sys
df = pd.read_csv(sys.argv[1], sep="\t", nrows=2)
cols = list(df.columns)
for col in cols[1:]:
    print(col)
PY
)
done

printf 'manifest\t%s\n' "${MANIFEST_TSV}"
printf 'queue\t%s\nmem_gb\t%s\nthreads\t%s\n' "${QUEUE}" "${MEM_GB}" "${JOB_THREADS}"
