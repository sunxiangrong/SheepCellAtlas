#!/usr/bin/env python3

import argparse
import csv
from pathlib import Path


COMMON_COLUMNS = [
    "source",
    "source_run",
    "bulk_tissue",
    "sc_tissue",
    "cell_type",
    "pair",
    "iegene_file",
    "interaction_dir",
    "omiga_dir",
    "pheno_id",
    "num_var",
    "num_perm",
    "dof",
    "map_model",
    "variant_id",
    "start_distance",
    "af",
    "beta_g1",
    "beta_se_g1",
    "pval_g1",
    "beta_g2",
    "beta_se_g2",
    "pval_g2",
    "pval_g2_acat",
    "qval_g2",
    "is_eGene",
]


def read_tsv(path: Path):
    with path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            yield row


def normalize_old(row: dict) -> dict:
    bulk = row.get("bulk_tissue", "")
    sc = row.get("sc_tissue", "")
    pair = f"{bulk}_{sc}" if bulk and sc else ""
    return {
        "source": "count",
        "source_run": "legacy_count",
        "bulk_tissue": bulk,
        "sc_tissue": sc,
        "cell_type": row.get("cell_type", ""),
        "pair": pair,
        "iegene_file": "",
        "interaction_dir": "",
        "omiga_dir": "",
        "pheno_id": row.get("pheno_id", ""),
        "num_var": row.get("num_var", ""),
        "num_perm": row.get("num_perm", ""),
        "dof": row.get("dof", ""),
        "map_model": row.get("map_model", ""),
        "variant_id": row.get("variant_id", ""),
        "start_distance": row.get("start_distance", ""),
        "af": row.get("af", ""),
        "beta_g1": row.get("beta_g1", ""),
        "beta_se_g1": row.get("beta_se_g1", ""),
        "pval_g1": row.get("pval_g1", ""),
        "beta_g2": row.get("beta_g2", ""),
        "beta_se_g2": row.get("beta_se_g2", ""),
        "pval_g2": row.get("pval_g2", ""),
        "pval_g2_acat": row.get("pval_g2_acat", ""),
        "qval_g2": row.get("qval_g2", ""),
        "is_eGene": row.get("is_eGene", ""),
    }


def normalize_new(row: dict) -> dict:
    out = {k: row.get(k, "") for k in COMMON_COLUMNS}
    out["source_run"] = "rebuild_count"
    out["source"] = "count"
    return out


def main():
    p = argparse.ArgumentParser(description="Build fuller count ieGene table by combining legacy and rebuild outputs.")
    p.add_argument("--old", required=True)
    p.add_argument("--new", required=True)
    p.add_argument("--out", required=True)
    args = p.parse_args()

    old_path = Path(args.old)
    new_path = Path(args.new)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    with out_path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COMMON_COLUMNS, delimiter="\t")
        writer.writeheader()
        for row in read_tsv(old_path):
            writer.writerow(normalize_old(row))
        for row in read_tsv(new_path):
            writer.writerow(normalize_new(row))


if __name__ == "__main__":
    main()
