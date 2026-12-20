#!/usr/bin/env bash

set -euo pipefail

: "${BASE:=<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL_rebuild}"
: "${PLINK_BIN:=<CLUSTER_HOME>/bin/plink}"

SCRIPT="${BASE}/01.scripts/plot_ieqtl_interaction_example.py"
OUTDIR="${BASE}/04.summary/01.tpm_ieqtl/raw_fraction_examples"
LOG="${BASE}/05.logs/01.tpm_ieqtl/plot_all_tpm_raw_examples.log"

mkdir -p "${OUTDIR}" "$(dirname "${LOG}")"

python - <<'PY' "${BASE}" "${OUTDIR}" "${SCRIPT}" "${PLINK_BIN}" > "${LOG}" 2>&1
import subprocess
import sys
from pathlib import Path

import pandas as pd

base = Path(sys.argv[1])
outdir = Path(sys.argv[2])
script = Path(sys.argv[3])
plink_bin = sys.argv[4]

summary = base / "04.summary/01.tpm_ieqtl/all_tissues.tpm.iegene_with_celltype.txt"
eqtl_root = base / "00.inputs/02.bulk_eqtl_inputs/current"
deconv_root = base / "00.inputs/dwls_tpm_results"

df = pd.read_csv(summary, sep="\t")
sig = df[(df["is_eGene"] == True) & (df["qval_g2"] < 0.05)].copy()
sig = sig.sort_values(["qval_g2", "pval_g2_acat", "pval_g2"])
rows = sig.groupby(["bulk_tissue", "cell_type"], as_index=False).first()

print(f"candidate_n\t{len(rows)}")

for _, row in rows.iterrows():
    tissue = row["bulk_tissue"]
    cell_type = row["cell_type"]
    gene_id = row["pheno_id"]
    variant_id = row["variant_id"]
    pair = row["pair"]

    deconv_dir = deconv_root / pair
    finals = [
        p for p in deconv_dir.glob("*.txt")
        if p.name not in {"celltype_name_map.tsv", "interaction.tsv", "keep_samples.tsv"}
    ]
    if not finals:
        print(f"skip\t{tissue}\t{cell_type}\tmissing_deconv")
        continue
    raw_deconv = finals[0]
    out_prefix = outdir / f"{tissue}__{cell_type}__{gene_id}__{variant_id}"
    cmd = [
        "python",
        str(script),
        "--plink-bin", plink_bin,
        "--geno-prefix", str(eqtl_root / tissue / "genotypes" / tissue),
        "--raw-deconv", str(raw_deconv),
        "--phenotype-bed", str(eqtl_root / tissue / "phenotypes" / f"{tissue}.expression.bed.gz"),
        "--variant-id", str(variant_id),
        "--gene-id", str(gene_id),
        "--cell-type", str(cell_type),
        "--panel-mode", "raw_only",
        "--out-prefix", str(out_prefix),
    ]
    try:
        subprocess.run(cmd, check=True)
        print(f"done\t{tissue}\t{cell_type}\t{gene_id}\t{variant_id}")
    except subprocess.CalledProcessError:
        print(f"fail\t{tissue}\t{cell_type}\t{gene_id}\t{variant_id}")
PY

tail -n 20 "${LOG}"
