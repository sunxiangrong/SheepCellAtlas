#!/usr/bin/env python3

import argparse
import json
from pathlib import Path

import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Prepare interaction input for sheep cell-type ieQTL runs."
    )
    parser.add_argument("--sample-manifest", help="sample_ind_tis.tsv path")
    parser.add_argument("--deconv", required=True, help="Cell-type fraction matrix")
    parser.add_argument("--tissue", required=True, help="Target tissue name in manifest")
    parser.add_argument("--cell-type", required=True, help="Target cell type column in deconv")
    parser.add_argument("--outdir", required=True, help="Output directory")
    parser.add_argument(
        "--covariate-file",
        help="Optional covariate TSV used to align sample order from column names",
    )
    parser.add_argument(
        "--sample-column",
        default="sample",
        help="Sample column shared by manifest and deconvolution matrix",
    )
    parser.add_argument(
        "--tissue-column",
        default="tissue",
        help="Tissue column in the manifest",
    )
    parser.add_argument(
        "--fraction-threshold",
        type=float,
        default=0.05,
        help="Minimum mean fraction required for the selected cell type",
    )
    parser.add_argument(
        "--skip-manifest",
        action="store_true",
        help="Skip manifest tissue filtering and use deconvolution samples directly",
    )
    parser.add_argument(
        "--inverse-normal",
        action="store_true",
        help="Apply inverse-normal transform to the selected interaction term",
    )
    parser.add_argument(
        "--no-header-output",
        action="store_true",
        help="Write interaction.tsv without a header to match the old xinong counts workflow",
    )
    return parser.parse_args()


def read_deconv(path: Path, sample_column: str) -> pd.DataFrame:
    frame = pd.read_csv(path, sep="\t")
    if sample_column not in frame.columns:
        # TPM deconvolution outputs on xinong often store sample IDs as an
        # unnamed index column rather than an explicit "sample" header.
        # When pandas reads those files, the sample IDs land in the index and
        # the true cell-type columns remain intact. Preserve that layout by
        # materializing the index instead of renaming the first real cell type.
        if not isinstance(frame.index, pd.RangeIndex):
            frame = frame.reset_index().rename(columns={"index": sample_column})
        else:
            first = frame.columns[0]
            frame = frame.rename(columns={first: sample_column})
    return frame


def inverse_normal_transform(values: pd.Series) -> pd.Series:
    ranked = values.rank(method="average")
    probs = ranked / (len(values) + 1.0)
    from statistics import NormalDist

    normal = NormalDist()
    return probs.map(normal.inv_cdf)


def read_covariate_sample_ids(path: Path) -> list[str]:
    frame = pd.read_csv(path, sep="\t")
    if frame.shape[1] < 2:
        raise SystemExit(f"Covariate file has no sample columns: {path}")
    return list(frame.columns[1:])


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    deconv = read_deconv(Path(args.deconv), args.sample_column)

    if args.cell_type not in deconv.columns:
        raise SystemExit(f"Cell type column not found: {args.cell_type}")

    if args.covariate_file:
        covar_samples = read_covariate_sample_ids(Path(args.covariate_file))
        deconv = deconv.set_index(args.sample_column, drop=False)
        missing = [sample for sample in covar_samples if sample not in deconv.index]
        if missing:
            raise SystemExit(
                f"Missing {len(missing)} covariate samples in deconvolution matrix"
            )
        merged = deconv.loc[covar_samples].reset_index(drop=True)
    elif args.skip_manifest:
        merged = deconv.copy()
    else:
        if not args.sample_manifest:
            raise SystemExit("--sample-manifest is required unless --skip-manifest is used")
        manifest = pd.read_csv(args.sample_manifest, sep="\t")
        required_manifest = {args.sample_column, args.tissue_column}
        missing_manifest = required_manifest.difference(manifest.columns)
        if missing_manifest:
            raise SystemExit(f"Missing manifest columns: {sorted(missing_manifest)}")
        tissue_manifest = manifest.loc[manifest[args.tissue_column] == args.tissue].copy()
        merged = tissue_manifest.merge(deconv, on=args.sample_column, how="inner")
        if merged.empty:
            raise SystemExit("No overlapping samples after tissue filtering and merge")

    interaction = merged[[args.sample_column, args.cell_type]].copy()

    if args.inverse_normal:
        interaction[args.cell_type] = inverse_normal_transform(interaction[args.cell_type])

    mean_fraction = float(interaction[args.cell_type].mean())
    sd_fraction = float(interaction[args.cell_type].std(ddof=1))

    if mean_fraction < args.fraction_threshold:
        raise SystemExit(
            f"Mean fraction {mean_fraction:.4f} is below threshold {args.fraction_threshold:.4f}"
        )

    if pd.isna(sd_fraction) or sd_fraction == 0:
        filtered = interaction.copy()
    else:
        lower = mean_fraction - 3 * sd_fraction
        upper = mean_fraction + 3 * sd_fraction
        filtered = interaction.loc[
            interaction[args.cell_type].between(lower, upper, inclusive="both")
        ].copy()

    keep_samples = filtered[[args.sample_column]].copy()

    interaction_path = outdir / "interaction.tsv"
    keep_path = outdir / "keep_samples.tsv"
    summary_path = outdir / "summary.json"

    filtered.to_csv(
        interaction_path,
        sep="\t",
        index=False,
        header=not args.no_header_output,
    )
    keep_samples.to_csv(keep_path, sep="\t", index=False, header=False)

    summary = {
        "tissue": args.tissue,
        "cell_type": args.cell_type,
        "input_samples": int(interaction.shape[0]),
        "retained_samples": int(filtered.shape[0]),
        "dropped_samples": int(interaction.shape[0] - filtered.shape[0]),
        "mean_fraction": mean_fraction,
        "sd_fraction": 0.0 if pd.isna(sd_fraction) else sd_fraction,
        "fraction_threshold": args.fraction_threshold,
        "sample_column": args.sample_column,
        "tissue_column": args.tissue_column,
        "skip_manifest": bool(args.skip_manifest),
        "covariate_file": args.covariate_file,
        "inverse_normal": bool(args.inverse_normal),
    }
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")

    print(json.dumps(summary, indent=2))
    print(f"interaction_file\t{interaction_path}")
    print(f"keep_samples_file\t{keep_path}")


if __name__ == "__main__":
    main()
