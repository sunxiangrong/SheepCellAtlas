#!/usr/bin/env python3

import argparse
import subprocess
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot one ieQTL interaction example.")
    parser.add_argument("--geno-prefix", required=True, help="PLINK prefix without .bed/.bim/.fam")
    parser.add_argument("--interaction", help="interaction.tsv path")
    parser.add_argument("--raw-deconv", help="Optional raw deconvolution matrix to plot raw fraction")
    parser.add_argument("--phenotype-bed", required=True, help="Phenotype BED.gz path")
    parser.add_argument("--variant-id", required=True, help="Variant ID in BIM / ieQTL results")
    parser.add_argument("--gene-id", required=True, help="Phenotype/gene ID in phenotype BED")
    parser.add_argument("--cell-type", required=True, help="Cell type column name in interaction.tsv")
    parser.add_argument("--out-prefix", required=True, help="Output prefix for png/pdf/tsv")
    parser.add_argument("--plink-bin", default="plink", help="PLINK executable")
    parser.add_argument(
        "--panel-mode",
        choices=["both", "raw_only", "interaction_only"],
        default="both",
        help="Which x-axis panel(s) to render",
    )
    parser.add_argument(
        "--raw-transform",
        choices=["none", "arcsin_sqrt", "logit"],
        default="none",
        help="Optional transform for raw fraction x-axis",
    )
    return parser.parse_args()


def run_plink_extract(plink_bin: str, geno_prefix: str, variant_id: str, out_prefix: str) -> Path:
    cmd = [
        plink_bin,
        "--bfile",
        geno_prefix,
        "--snp",
        variant_id,
        "--recode",
        "A",
        "--out",
        out_prefix,
    ]
    subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    return Path(out_prefix + ".raw")


def load_genotype(raw_path: Path, variant_id: str) -> pd.DataFrame:
    frame = pd.read_csv(raw_path, delim_whitespace=True)
    geno_col = variant_id
    if geno_col not in frame.columns:
        for col in frame.columns:
            if col.startswith(variant_id):
                geno_col = col
                break
    if geno_col not in frame.columns:
        raise SystemExit(f"Genotype column for variant not found in {raw_path}")
    return frame[["IID", geno_col]].rename(columns={"IID": "sample", geno_col: "genotype_dosage"})


def load_interaction(path: Path, cell_type: str) -> pd.DataFrame:
    frame = pd.read_csv(path, sep="\t")
    if "sample" not in frame.columns or cell_type not in frame.columns:
        raise SystemExit(f"Interaction file missing required columns: sample, {cell_type}")
    return frame[["sample", cell_type]].rename(columns={cell_type: "interaction"})


def load_raw_fraction(path: Path, cell_type: str) -> pd.DataFrame:
    frame = pd.read_csv(path, sep="\t")
    if "sample" not in frame.columns:
        if not isinstance(frame.index, pd.RangeIndex):
            frame = frame.reset_index().rename(columns={"index": "sample"})
        else:
            first = frame.columns[0]
            frame = frame.rename(columns={first: "sample"})
    if cell_type not in frame.columns:
        raise SystemExit(f"Cell type column not found in raw deconvolution file: {cell_type}")
    return frame[["sample", cell_type]].rename(columns={cell_type: "raw_fraction"})


def load_expression(path: Path, gene_id: str) -> pd.DataFrame:
    frame = pd.read_csv(path, sep="\t", compression="gzip")
    gene_row = frame.loc[frame["phenotype_id"] == gene_id]
    if gene_row.empty:
        raise SystemExit(f"Gene {gene_id} not found in phenotype file")
    gene_row = gene_row.iloc[0]
    sample_cols = frame.columns[4:]
    expr = pd.DataFrame({"sample": sample_cols, "expression": [gene_row[c] for c in sample_cols]})
    return expr


def genotype_label(series: pd.Series) -> pd.Series:
    mapping = {0: "0", 1: "1", 2: "2"}
    rounded = series.round().astype(int)
    return rounded.map(mapping).fillna(series.astype(str))


def transform_raw_fraction(series: pd.Series, mode: str) -> tuple[pd.Series, str, str]:
    if mode == "none":
        return series, "Raw fraction", "raw fraction"
    clipped = series.clip(lower=0.0, upper=1.0)
    if mode == "arcsin_sqrt":
        transformed = np.arcsin(np.sqrt(clipped))
        return transformed, "arcsin(sqrt(fraction))", "arcsin-sqrt fraction"
    eps = 1e-4
    transformed = np.log((clipped + eps) / (1.0 - clipped + eps))
    return transformed, "logit(fraction)", "logit fraction"


def main() -> None:
    args = parse_args()
    out_prefix = Path(args.out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory() as tmpdir:
        raw_path = run_plink_extract(
            args.plink_bin,
            args.geno_prefix,
            args.variant_id,
            str(Path(tmpdir) / "variant"),
        )
        geno = load_genotype(raw_path, args.variant_id)

    expression = load_expression(Path(args.phenotype_bed), args.gene_id)
    raw_fraction = load_raw_fraction(Path(args.raw_deconv), args.cell_type) if args.raw_deconv else None

    interaction = None
    if args.interaction:
        interaction = load_interaction(Path(args.interaction), args.cell_type)

    if args.panel_mode == "raw_only":
        if raw_fraction is None:
            raise SystemExit("--panel-mode raw_only requires --raw-deconv")
        merged = raw_fraction.merge(expression, on="sample", how="inner").merge(geno, on="sample", how="inner")
        merged["plot_raw"], raw_xlabel, raw_title = transform_raw_fraction(merged["raw_fraction"], args.raw_transform)
    else:
        if interaction is None:
            raise SystemExit("--interaction is required unless --panel-mode raw_only")
        merged = interaction.merge(expression, on="sample", how="inner").merge(geno, on="sample", how="inner")
        if raw_fraction is not None:
            merged = merged.merge(raw_fraction, on="sample", how="left")
            merged["plot_raw"], raw_xlabel, raw_title = transform_raw_fraction(merged["raw_fraction"], args.raw_transform)
    if merged.empty:
        raise SystemExit("No overlapping samples after merging interaction, expression, and genotype")

    merged["genotype_group"] = genotype_label(merged["genotype_dosage"])

    colors = {"0": "#4C78A8", "1": "#F58518", "2": "#54A24B"}

    if args.panel_mode == "raw_only":
        if raw_fraction is None:
            raise SystemExit("--panel-mode raw_only requires --raw-deconv")
        panels = [("plot_raw", f"{args.cell_type} {raw_xlabel}", raw_title)]
    elif args.panel_mode == "interaction_only":
        panels = [("interaction", f"{args.cell_type} interaction score", "Interaction score")]
    else:
        panels = [("interaction", f"{args.cell_type} interaction score", "Interaction score")]
        if raw_fraction is not None:
            panels.append(("plot_raw", f"{args.cell_type} {raw_xlabel}", raw_title))

    nrows = len(panels)
    fig, axes = plt.subplots(nrows=nrows, ncols=1, figsize=(7.2, 5.6 * nrows), sharey=True)
    if nrows == 1:
        axes = [axes]

    for ax, (col, xlabel, title_suffix) in zip(axes, panels):
        for group, sub in merged.groupby("genotype_group"):
            panel = sub.dropna(subset=[col, "expression"])
            ax.scatter(
                panel[col],
                panel["expression"],
                s=28,
                alpha=0.8,
                color=colors.get(group, "#888888"),
                label=group,
            )
            if len(panel) >= 2:
                x = panel[col].to_numpy()
                y = panel["expression"].to_numpy()
                fit = np.polyfit(x, y, 1)
                xs = np.array(sorted(x))
                ys = fit[0] * xs + fit[1]
                ax.plot(xs, ys, color=colors.get(group, "#888888"), linewidth=2)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(f"{args.gene_id} expression")
        ax.set_title(f"{args.gene_id} x {args.variant_id} x {args.cell_type} ({title_suffix})")

    axes[0].legend(title="Genotype", frameon=False)
    fig.tight_layout()

    fig.savefig(str(out_prefix) + ".png", dpi=300)
    fig.savefig(str(out_prefix) + ".pdf")
    merged.to_csv(str(out_prefix) + ".tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
