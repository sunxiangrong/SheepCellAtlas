#!/usr/bin/env python3

import argparse
from pathlib import Path

import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build all_tissues.iegene_with_celltype tables.")
    parser.add_argument("--base", required=True, help="Xinong ieQTL rebuild base directory")
    parser.add_argument("--mode", choices=["count", "tpm", "both"], default="both")
    return parser.parse_args()


def derive_sc_tissue(pair: str, tissue: str) -> str:
    prefix = f"{tissue}_"
    if pair.startswith(prefix):
        return pair[len(prefix) :]
    if "_" in pair:
        return pair.split("_", 1)[1]
    return pair


def load_manifest(path: Path) -> dict[tuple[str, str], dict]:
    if not path.exists():
        return {}
    frame = pd.read_csv(path, sep="\t")
    mapping: dict[tuple[str, str], dict] = {}
    for _, row in frame.iterrows():
        key = (str(row["tissue"]), str(row["cell_type"]))
        pair = str(row["pair"])
        tissue = str(row["tissue"])
        mapping[key] = {
            "pair": pair,
            "bulk_tissue": tissue,
            "sc_tissue": derive_sc_tissue(pair, tissue),
            "deconv_file": str(row.get("deconv_file", "")),
            "interaction_dir": str(row.get("interaction_dir", "")),
            "omiga_dir": str(row.get("omiga_dir", "")),
        }
    return mapping


def build_one(base: Path, mode: str) -> Path:
    summary_dir = base / f"04.summary/01.{mode}_ieqtl"
    omiga_root = base / f"03.omiga_output/01.{mode}"
    manifest_path = summary_dir / f"{mode}_interaction_manifest.tsv"
    out_path = summary_dir / f"all_tissues.{mode}.iegene_with_celltype.txt"

    manifest_map = load_manifest(manifest_path)
    rows: list[pd.DataFrame] = []

    for path in sorted(omiga_root.glob("*/*.cis_qtl.iegene.txt.gz")):
        tissue = path.parent.name
        cell_type = path.name.replace(".cis_qtl.iegene.txt.gz", "")
        meta = manifest_map.get((tissue, cell_type), {})
        try:
            frame = pd.read_csv(path, sep="\t", compression="gzip")
        except Exception:
            continue
        frame.insert(0, "source", mode)
        frame.insert(1, "bulk_tissue", meta.get("bulk_tissue", tissue))
        frame.insert(2, "sc_tissue", meta.get("sc_tissue", "NA"))
        frame.insert(3, "cell_type", cell_type)
        frame.insert(4, "pair", meta.get("pair", "NA"))
        frame.insert(5, "iegene_file", str(path))
        frame.insert(6, "interaction_dir", meta.get("interaction_dir", ""))
        frame.insert(7, "omiga_dir", meta.get("omiga_dir", str(path.parent)))
        rows.append(frame)

    if rows:
        out = pd.concat(rows, ignore_index=True)
    else:
        out = pd.DataFrame(
            columns=[
                "source",
                "bulk_tissue",
                "sc_tissue",
                "cell_type",
                "pair",
                "iegene_file",
                "interaction_dir",
                "omiga_dir",
            ]
        )
    out.to_csv(out_path, sep="\t", index=False)
    return out_path


def main() -> None:
    args = parse_args()
    base = Path(args.base)
    outputs = []

    modes = ["count", "tpm"] if args.mode == "both" else [args.mode]
    combined_frames = []
    for mode in modes:
        out_path = build_one(base, mode)
        outputs.append(out_path)
        if out_path.exists():
            combined_frames.append(pd.read_csv(out_path, sep="\t"))

    if args.mode == "both":
        merged_path = base / "04.summary/all_tissues.iegene_with_celltype.txt"
        if combined_frames:
            merged = pd.concat(combined_frames, ignore_index=True)
        else:
            merged = pd.DataFrame()
        merged.to_csv(merged_path, sep="\t", index=False)
        outputs.append(merged_path)

    for path in outputs:
        print(path)


if __name__ == "__main__":
    main()
