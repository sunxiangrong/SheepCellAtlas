#!/usr/bin/env python3

import csv
from pathlib import Path


ROOT = Path("<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL")
OUTDIR = ROOT / "04.summary" / "20.compare"
OUTDIR.mkdir(parents=True, exist_ok=True)


def count_files(path: Path, pattern: str) -> int:
    if not path.exists():
        return 0
    return sum(1 for _ in path.rglob(pattern))


def count_top_txt(path: Path) -> int:
    if not path.exists():
        return 0
    return sum(1 for p in path.glob("*.txt") if p.is_file())


def count_top_png(path: Path) -> int:
    if not path.exists():
        return 0
    return sum(1 for p in path.rglob("*.png") if p.is_file())


rows = []
specs = [
    ("relaxed_count", ROOT / "00.inputs" / "03.deconv_relaxed_count", "deconv_txt"),
    ("relaxed_tpm", ROOT / "00.inputs" / "04.deconv_relaxed_tpm", "deconv_txt"),
    ("strict_count", ROOT / "00.inputs" / "05.deconv_strict_count", "deconv_txt"),
    ("strict_tpm", ROOT / "00.inputs" / "06.deconv_strict_tpm", "deconv_txt"),
    ("relaxed_count", ROOT / "02.interaction_terms" / "10.relaxed_count", "interaction_txt"),
    ("relaxed_tpm", ROOT / "02.interaction_terms" / "11.relaxed_tpm", "interaction_txt"),
    ("strict_count", ROOT / "02.interaction_terms" / "00.strict_count", "interaction_dirs"),
    ("strict_tpm", ROOT / "02.interaction_terms" / "01.strict_tpm", "interaction_dirs"),
    ("relaxed_count", ROOT / "03.omiga_output" / "10.relaxed_count", "iegene_gz"),
    ("relaxed_tpm", ROOT / "03.omiga_output" / "11.relaxed_tpm", "iegene_gz"),
    ("strict_count", ROOT / "03.omiga_output" / "00.strict_count", "iegene_gz"),
    ("strict_tpm", ROOT / "03.omiga_output" / "01.strict_tpm", "iegene_gz"),
    ("relaxed_count", ROOT / "04.summary" / "10.relaxed_count", "summary_files"),
    ("relaxed_tpm", ROOT / "04.summary" / "11.relaxed_tpm", "summary_files"),
    ("strict_count", ROOT / "04.summary" / "00.strict_count", "summary_files"),
    ("strict_tpm", ROOT / "04.summary" / "01.strict_tpm", "summary_files"),
    ("relaxed_count", ROOT / "05.figures" / "10.relaxed_count", "pngs"),
    ("relaxed_tpm", ROOT / "05.figures" / "11.relaxed_tpm", "pngs"),
    ("strict_count", ROOT / "05.figures" / "00.strict_count", "pngs"),
    ("strict_tpm", ROOT / "05.figures" / "01.strict_tpm", "pngs"),
]

for branch, path, metric in specs:
    if metric == "deconv_txt":
        n = count_top_txt(path)
    elif metric == "interaction_txt":
        n = count_files(path, "*.txt")
    elif metric == "interaction_dirs":
        n = sum(1 for p in path.iterdir() if p.is_dir()) if path.exists() else 0
    elif metric == "iegene_gz":
        n = count_files(path, "*.cis_qtl.iegene.txt.gz")
    elif metric == "summary_files":
        n = sum(1 for p in path.iterdir() if p.is_file()) if path.exists() else 0
    elif metric == "pngs":
        n = count_top_png(path)
    else:
        n = 0
    rows.append(
        {
            "branch": branch,
            "metric": metric,
            "count": n,
            "path": str(path),
            "exists": path.exists(),
        }
    )

with (OUTDIR / "ieqtl_layout_inventory.tsv").open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["branch", "metric", "count", "exists", "path"], delimiter="\t")
    w.writeheader()
    w.writerows(rows)


detail_rows = []
for branch, path in [
    ("relaxed_count", ROOT / "04.summary" / "10.relaxed_count"),
    ("relaxed_tpm", ROOT / "04.summary" / "11.relaxed_tpm"),
    ("strict_count", ROOT / "04.summary" / "00.strict_count"),
    ("strict_tpm", ROOT / "04.summary" / "01.strict_tpm"),
]:
    if not path.exists():
        continue
    for p in sorted(path.iterdir()):
        detail_rows.append(
            {
                "branch": branch,
                "name": p.name,
                "type": "dir" if p.is_dir() else "file",
                "path": str(p),
                "size_bytes": p.stat().st_size if p.is_file() else "",
            }
        )

with (OUTDIR / "ieqtl_summary_file_manifest.tsv").open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["branch", "name", "type", "size_bytes", "path"], delimiter="\t")
    w.writeheader()
    w.writerows(detail_rows)

print("WROTE", OUTDIR / "ieqtl_layout_inventory.tsv")
print("WROTE", OUTDIR / "ieqtl_summary_file_manifest.tsv")
