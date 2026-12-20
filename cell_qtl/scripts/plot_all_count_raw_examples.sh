#!/usr/bin/env bash

set -euo pipefail

: "${BASE:=<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL_rebuild}"
: "${PLINK_BIN:=<CLUSTER_HOME>/bin/plink}"

SCRIPT="${BASE}/01.scripts/plot_ieqtl_interaction_example.py"
OUTDIR="${BASE}/04.summary/01.count_ieqtl/raw_fraction_examples"
LOG="${BASE}/05.logs/01.count_ieqtl/plot_all_count_raw_examples.log"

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

omiga_root = base / "03.omiga_output/01.count"
eqtl_root = base / "00.inputs/02.bulk_eqtl_inputs/current"
legacy_deconv = Path("<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/v4.interaction/v3.cell/00.DWLS_count_results")

rows = []
for f in omiga_root.glob("*/*.cis_qtl.iegene.txt.gz"):
    try:
        df = pd.read_csv(f, sep="\t", compression="gzip")
    except Exception:
        continue
    sig = df[(df.get("is_eGene", False) == True) & (df.get("qval_g2", 1.0) < 0.05)]
    if len(sig) == 0:
        continue
    top = sig.sort_values(["qval_g2", "pval_g2_acat", "pval_g2"]).iloc[0]
    tissue = f.parent.name
    cell_type = f.name.replace(".cis_qtl.iegene.txt.gz", "")
    rows.append((tissue, cell_type, top["pheno_id"], top["variant_id"]))

print(f"candidate_n\t{len(rows)}")

for tissue, cell_type, gene_id, variant_id in rows:
    pair = None
    for candidate in legacy_deconv.glob(f"{tissue}_*.txt"):
        pair = candidate
        break
    if pair is None:
        print(f"skip\t{tissue}\t{cell_type}\tmissing_deconv")
        continue

    out_prefix = outdir / f"{tissue}__{cell_type}__{gene_id}__{variant_id}"
    cmd = [
        "python",
        str(script),
        "--plink-bin",
        plink_bin,
        "--geno-prefix",
        str(eqtl_root / tissue / "genotypes" / tissue),
        "--interaction",
        str(base / "02.interaction_terms/01.count" / tissue / cell_type / "interaction.tsv"),
        "--raw-deconv",
        str(pair),
        "--phenotype-bed",
        str(eqtl_root / tissue / "phenotypes" / f"{tissue}.expression.bed.gz"),
        "--variant-id",
        str(variant_id),
        "--gene-id",
        str(gene_id),
        "--cell-type",
        str(cell_type),
        "--panel-mode",
        "raw_only",
        "--out-prefix",
        str(out_prefix),
    ]
    try:
        subprocess.run(cmd, check=True)
        print(f"done\t{tissue}\t{cell_type}\t{gene_id}\t{variant_id}")
    except subprocess.CalledProcessError:
        print(f"fail\t{tissue}\t{cell_type}\t{gene_id}\t{variant_id}")
PY

tail -n 20 "${LOG}"
