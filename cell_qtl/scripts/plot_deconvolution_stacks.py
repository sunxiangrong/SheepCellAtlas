#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Plot DWLS stacked bars following the original IAS plotting style."
    )
    parser.add_argument("--input-dir", required=True, help="Directory containing DWLS pair subdirectories.")
    parser.add_argument("--pair-file", help="TSV with columns pair and bulk_tissue.")
    parser.add_argument("--output-dir", required=True, help="Directory for plot outputs.")
    return parser.parse_args()


def load_completed_pairs(input_dir: Path, pair_file: Path | None) -> list[tuple[str, str, Path]]:
    completed: list[tuple[str, str, Path]] = []
    if pair_file is None:
        for txt in sorted(input_dir.glob("*.txt")):
            tissue = txt.stem
            completed.append((tissue, tissue, txt))
        return completed

    with pair_file.open() as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for row in rd:
            pair = row["pair"]
            tissue = row["bulk_tissue"]
            txt = input_dir / pair / f"{tissue}.txt"
            if txt.exists() and txt.stat().st_size > 0:
                completed.append((pair, tissue, txt))
    return completed


def make_colors(n: int) -> list:
    if n <= 12:
        return list(plt.get_cmap("Set3").colors[:n])
    cmap = plt.get_cmap("tab20")
    return [cmap(i / max(1, n - 1)) for i in range(n)]


def plot_one_table(txt_file: Path, output_dir: Path) -> None:
    df = pd.read_csv(txt_file, sep="\t")
    sample_col = df.columns[0]
    df = df.rename(columns={sample_col: "Sample"})

    celltype_cols = [c for c in df.columns if c != "Sample"]
    row_sums = df[celltype_cols].sum(axis=1)
    nonzero = row_sums > 0
    df.loc[nonzero, celltype_cols] = df.loc[nonzero, celltype_cols].div(row_sums[nonzero], axis=0)
    cell_means = df[celltype_cols].mean(axis=0).sort_values(ascending=False)
    top1 = cell_means.index[0]

    df = df.assign(_sort_value=df[top1]).sort_values("_sort_value", ascending=False).drop(columns="_sort_value")
    df_plot = df.set_index("Sample")

    colors = make_colors(len(celltype_cols))
    ax = df_plot.plot(
        kind="bar",
        stacked=True,
        figsize=(10, 6),
        width=0.9,
        linewidth=0,
        color=colors,
    )
    ax.set_title(f"DWLS Results - Sorted by {top1}")
    ax.set_xlabel("Sample")
    ax.set_ylabel("Cell Proportion")
    ax.set_ylim(0, 1)
    ax.set_xticklabels([])
    ax.tick_params(axis="x", length=0)
    ax.legend(
        title="Cell Type",
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
        borderaxespad=0,
        fontsize=8,
        title_fontsize=9,
    )
    plt.tight_layout()

    modified_data = output_dir / f"Modified_{txt_file.name}"
    df.to_csv(modified_data, sep="\t", index=False)

    pdf_file = output_dir / f"DWLS_stacked_bar_top1_{txt_file.name}.pdf"
    png_file = output_dir / f"DWLS_stacked_bar_top1_{txt_file.name}.png"
    plt.savefig(pdf_file)
    plt.savefig(png_file, dpi=300)
    plt.close()


def main() -> None:
    args = parse_args()
    input_dir = Path(args.input_dir)
    pair_file = Path(args.pair_file) if args.pair_file else None
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    completed = load_completed_pairs(input_dir, pair_file)
    if not completed:
        raise SystemExit("No completed DWLS results found.")

    for _, _, txt_file in completed:
        plot_one_table(txt_file, output_dir)


if __name__ == "__main__":
    main()
