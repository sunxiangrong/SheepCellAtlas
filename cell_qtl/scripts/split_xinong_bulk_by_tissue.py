#!/usr/bin/env python3

import argparse
from pathlib import Path

import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Split xinong bulk expression matrices by tissue using sample_ind_tis.tsv."
    )
    parser.add_argument("--matrix", required=True, help="Input bulk matrix path")
    parser.add_argument("--manifest", required=True, help="sample_ind_tis.tsv path")
    parser.add_argument("--outdir", required=True, help="Output directory")
    parser.add_argument(
        "--gene-column",
        default=None,
        help="Gene ID column name. Defaults to the first column in the matrix.",
    )
    parser.add_argument(
        "--tissue-column",
        default="tissue",
        help="Tissue column in the manifest",
    )
    parser.add_argument(
        "--sample-key-column",
        default="individual",
        choices=["individual", "sample"],
        help="Column in the manifest used to match matrix sample columns",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    matrix_path = Path(args.matrix)
    manifest_path = Path(args.manifest)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    manifest = pd.read_csv(manifest_path, sep="\t", dtype=str)
    matrix = pd.read_csv(matrix_path, sep="\t", dtype=str)

    gene_column = args.gene_column or matrix.columns[0]
    if gene_column not in matrix.columns:
        raise SystemExit(f"Gene column not found: {gene_column}")

    required_cols = {args.tissue_column, args.sample_key_column}
    missing = required_cols.difference(manifest.columns)
    if missing:
        raise SystemExit(f"Manifest is missing columns: {sorted(missing)}")

    split_summary = []
    matrix_sample_cols = set(matrix.columns[1:])

    for tissue, sub in manifest.groupby(args.tissue_column, sort=True):
        sample_keys = [x for x in sub[args.sample_key_column].tolist() if x in matrix_sample_cols]
        if not sample_keys:
            split_summary.append((tissue, 0, "missing"))
            continue

        out = matrix[[gene_column] + sample_keys].copy()
        out_path = outdir / f"{tissue}.txt"
        out.to_csv(out_path, sep="\t", index=False)
        split_summary.append((tissue, len(sample_keys), "ok"))

    print("tissue\tn_samples\tstatus")
    for tissue, n_samples, status in split_summary:
        print(f"{tissue}\t{n_samples}\t{status}")


if __name__ == "__main__":
    main()
