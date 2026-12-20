#!/usr/bin/env bash

set -euo pipefail

ROOT="<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL"
REBUILD="<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL_rebuild"

mkdir -p \
  "$ROOT/00.inputs/00.sample_manifest" \
  "$ROOT/00.inputs/01.reference_mapping" \
  "$ROOT/00.inputs/02.bulk_eqtl_inputs" \
  "$ROOT/00.inputs/03.deconv_relaxed_count" \
  "$ROOT/00.inputs/04.deconv_relaxed_tpm" \
  "$ROOT/00.inputs/05.deconv_strict_count" \
  "$ROOT/00.inputs/06.deconv_strict_tpm" \
  "$ROOT/01.scripts/00.strict" \
  "$ROOT/01.scripts/10.relaxed" \
  "$ROOT/02.interaction_terms/00.strict_count" \
  "$ROOT/02.interaction_terms/01.strict_tpm" \
  "$ROOT/02.interaction_terms/10.relaxed_count" \
  "$ROOT/02.interaction_terms/11.relaxed_tpm" \
  "$ROOT/03.omiga_output/00.strict_count" \
  "$ROOT/03.omiga_output/01.strict_tpm" \
  "$ROOT/03.omiga_output/10.relaxed_count" \
  "$ROOT/03.omiga_output/11.relaxed_tpm" \
  "$ROOT/04.summary/00.strict_count" \
  "$ROOT/04.summary/01.strict_tpm" \
  "$ROOT/04.summary/10.relaxed_count" \
  "$ROOT/04.summary/11.relaxed_tpm" \
  "$ROOT/04.summary/20.compare" \
  "$ROOT/05.figures/00.strict_count" \
  "$ROOT/05.figures/01.strict_tpm" \
  "$ROOT/05.figures/10.relaxed_count" \
  "$ROOT/05.figures/11.relaxed_tpm" \
  "$ROOT/05.figures/20.compare" \
  "$ROOT/06.logs/00.strict_count" \
  "$ROOT/06.logs/01.strict_tpm" \
  "$ROOT/06.logs/10.relaxed_count" \
  "$ROOT/06.logs/11.relaxed_tpm" \
  "$ROOT/98.archive"

move_contents_if_exist() {
  local src_dir="$1"
  local dst_dir="$2"
  [[ -d "$src_dir" ]] || return 0
  mkdir -p "$dst_dir"
  shopt -s nullglob dotglob
  for item in "$src_dir"/*; do
    [[ -e "$item" ]] || continue
    local base
    base="$(basename "$item")"
    if [[ ! -e "$dst_dir/$base" ]]; then
      mv "$item" "$dst_dir/$base"
      echo "MOVE_ITEM $item -> $dst_dir/$base"
    fi
  done
  shopt -u nullglob dotglob
  rmdir "$src_dir" 2>/dev/null || true
}

# Relaxed inputs from current root
move_contents_if_exist "$ROOT/00.inputs/dwls_count_results" "$ROOT/00.inputs/03.deconv_relaxed_count"
move_contents_if_exist "$ROOT/00.inputs/dwls_tpm_results" "$ROOT/00.inputs/04.deconv_relaxed_tpm"

# Keep older bulk inputs archived, use rebuild bulk inputs as canonical common input
move_contents_if_exist "$ROOT/00.inputs/bulk_eqtl_inputs" "$ROOT/98.archive/bulk_eqtl_inputs_relaxed"

# Relaxed scripts from current root
if [[ -d "$ROOT/01.scripts" ]]; then
  shopt -s nullglob
  for item in "$ROOT/01.scripts"/*; do
    base="$(basename "$item")"
    [[ "$base" == "00.strict" || "$base" == "10.relaxed" ]] && continue
    if [[ ! -e "$ROOT/01.scripts/10.relaxed/$base" ]]; then
      mv "$item" "$ROOT/01.scripts/10.relaxed/$base"
      echo "MOVE_SCRIPT $item -> $ROOT/01.scripts/10.relaxed/$base"
    fi
  done
  shopt -u nullglob
fi

# Relaxed interaction files already in current root (flat old layout)
if [[ -d "$ROOT/02.interaction_terms" ]]; then
  find "$ROOT/02.interaction_terms" -maxdepth 1 -type f -name '*.txt' -print0 | while IFS= read -r -d '' f; do
    base="$(basename "$f")"
    if [[ ! -e "$ROOT/02.interaction_terms/10.relaxed_count/$base" ]]; then
      mv "$f" "$ROOT/02.interaction_terms/10.relaxed_count/$base"
      echo "MOVE_RELAXED_INTERACTION $f"
    fi
  done
fi

# Relaxed summaries already in current root
if [[ -d "$ROOT/04.summary" ]]; then
  find "$ROOT/04.summary" -maxdepth 1 -type f -print0 | while IFS= read -r -d '' f; do
    base="$(basename "$f")"
    if [[ ! -e "$ROOT/04.summary/10.relaxed_count/$base" ]]; then
      mv "$f" "$ROOT/04.summary/10.relaxed_count/$base"
      echo "MOVE_RELAXED_SUMMARY $f"
    fi
  done
fi

# Relaxed archive already parked under 98.legacy
move_contents_if_exist "$ROOT/98.legacy/omiga_output" "$ROOT/03.omiga_output/10.relaxed_count"
move_contents_if_exist "$ROOT/98.legacy/v3.cell" "$ROOT/98.archive/v3.cell"
move_contents_if_exist "$ROOT/log" "$ROOT/06.logs/10.relaxed_count"

# Strict/common inputs from rebuild
move_contents_if_exist "$REBUILD/00.inputs/00.sample_manifest" "$ROOT/00.inputs/00.sample_manifest"
move_contents_if_exist "$REBUILD/00.inputs/01.reference_mapping" "$ROOT/00.inputs/01.reference_mapping"
move_contents_if_exist "$REBUILD/00.inputs/02.bulk_eqtl_inputs" "$ROOT/00.inputs/02.bulk_eqtl_inputs"
move_contents_if_exist "$REBUILD/00.inputs/sample_manifest" "$ROOT/00.inputs/00.sample_manifest"
move_contents_if_exist "$REBUILD/00.inputs/reference_mapping" "$ROOT/00.inputs/01.reference_mapping"
move_contents_if_exist "$REBUILD/00.inputs/bulk_eqtl_inputs" "$ROOT/00.inputs/02.bulk_eqtl_inputs"
move_contents_if_exist "$REBUILD/00.inputs/dwls_count_results" "$ROOT/00.inputs/05.deconv_strict_count"
move_contents_if_exist "$REBUILD/00.inputs/dwls_tpm_results" "$ROOT/00.inputs/06.deconv_strict_tpm"

# Strict scripts from rebuild
move_contents_if_exist "$REBUILD/01.scripts" "$ROOT/01.scripts/00.strict"

# Strict interactions
move_contents_if_exist "$REBUILD/02.interaction_terms/01.count" "$ROOT/02.interaction_terms/00.strict_count"
move_contents_if_exist "$REBUILD/02.interaction_terms/01.tpm" "$ROOT/02.interaction_terms/01.strict_tpm"

# Strict OmiGA
move_contents_if_exist "$REBUILD/03.omiga_output/01.count" "$ROOT/03.omiga_output/00.strict_count"
move_contents_if_exist "$REBUILD/03.omiga_output/01.tpm" "$ROOT/03.omiga_output/01.strict_tpm"

# Strict summaries
move_contents_if_exist "$REBUILD/04.summary/01.count_ieqtl" "$ROOT/04.summary/00.strict_count"
move_contents_if_exist "$REBUILD/04.summary/01.tpm_ieqtl" "$ROOT/04.summary/01.strict_tpm"
move_contents_if_exist "$REBUILD/04.summary/00.legacy_count_ieqtl" "$ROOT/04.summary/10.relaxed_count"
move_contents_if_exist "$REBUILD/04.summary/00.legacy_tpm_ieqtl" "$ROOT/04.summary/11.relaxed_tpm"
if [[ -d "$REBUILD/04.summary/tpm_incremental_stacks" && ! -e "$ROOT/05.figures/01.strict_tpm/tpm_incremental_stacks" ]]; then mv "$REBUILD/04.summary/tpm_incremental_stacks" "$ROOT/05.figures/01.strict_tpm/tpm_incremental_stacks"; fi
if [[ -d "$REBUILD/04.summary/tpm_remaining_stacks" && ! -e "$ROOT/05.figures/01.strict_tpm/tpm_remaining_stacks" ]]; then mv "$REBUILD/04.summary/tpm_remaining_stacks" "$ROOT/05.figures/01.strict_tpm/tpm_remaining_stacks"; fi
if [[ -d "$REBUILD/04.summary/tpm_partial_stacks_ias_style" && ! -e "$ROOT/05.figures/01.strict_tpm/tpm_partial_stacks_ias_style" ]]; then mv "$REBUILD/04.summary/tpm_partial_stacks_ias_style" "$ROOT/05.figures/01.strict_tpm/tpm_partial_stacks_ias_style"; fi
if [[ -d "$REBUILD/04.summary/01.count_ieqtl/raw_fraction_examples" && ! -e "$ROOT/05.figures/00.strict_count/raw_fraction_examples" ]]; then mv "$REBUILD/04.summary/01.count_ieqtl/raw_fraction_examples" "$ROOT/05.figures/00.strict_count/raw_fraction_examples"; fi
if [[ -d "$REBUILD/04.summary/01.tpm_ieqtl/raw_fraction_examples" && ! -e "$ROOT/05.figures/01.strict_tpm/raw_fraction_examples" ]]; then mv "$REBUILD/04.summary/01.tpm_ieqtl/raw_fraction_examples" "$ROOT/05.figures/01.strict_tpm/raw_fraction_examples"; fi
if [[ -d "$REBUILD/04.summary/00.legacy_count_ieqtl/raw_fraction_examples" && ! -e "$ROOT/05.figures/10.relaxed_count/raw_fraction_examples" ]]; then mv "$REBUILD/04.summary/00.legacy_count_ieqtl/raw_fraction_examples" "$ROOT/05.figures/10.relaxed_count/raw_fraction_examples"; fi
if [[ -d "$REBUILD/04.summary/01.count_ieqtl/examples" && ! -e "$ROOT/05.figures/00.strict_count/examples" ]]; then mv "$REBUILD/04.summary/01.count_ieqtl/examples" "$ROOT/05.figures/00.strict_count/examples"; fi
if [[ -f "$REBUILD/04.summary/all_tissues.iegene_with_celltype.txt" && ! -e "$ROOT/04.summary/20.compare/all_tissues.iegene_with_celltype.txt" ]]; then mv "$REBUILD/04.summary/all_tissues.iegene_with_celltype.txt" "$ROOT/04.summary/20.compare/all_tissues.iegene_with_celltype.txt"; fi

# Strict logs
move_contents_if_exist "$REBUILD/05.logs/01.count_ieqtl" "$ROOT/06.logs/00.strict_count"
move_contents_if_exist "$REBUILD/05.logs/01.tpm_ieqtl" "$ROOT/06.logs/01.strict_tpm"
move_contents_if_exist "$REBUILD/05.logs/00.legacy_count_ieqtl" "$ROOT/06.logs/10.relaxed_count"
move_contents_if_exist "$REBUILD/05.logs/00.legacy_tpm_ieqtl" "$ROOT/06.logs/11.relaxed_tpm"

# Rebuild docs / leftovers to archive
move_contents_if_exist "$REBUILD/docs" "$ROOT/98.archive/rebuild_docs"
if [[ -d "$REBUILD" ]]; then
  mkdir -p "$ROOT/98.archive/08.cell_type_ieQTL_rebuild_leftover"
  move_contents_if_exist "$REBUILD" "$ROOT/98.archive/08.cell_type_ieQTL_rebuild_leftover"
fi

echo "DONE"
