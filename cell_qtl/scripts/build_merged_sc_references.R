#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(Seurat))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript build_merged_sc_references.R <input_dir> <output_dir> [targets_comma_separated]")
}

input_dir <- args[1]
output_dir <- args[2]
selected_targets <- if (length(args) >= 3) strsplit(args[3], ",", fixed = TRUE)[[1]] else NULL
selected_targets <- if (is.null(selected_targets)) NULL else trimws(selected_targets)
force_rebuild <- identical(Sys.getenv("FORCE_REBUILD_MERGED", unset = "0"), "1")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

merge_plan <- list(
  Brain_merged = c("Brainstriatum", "Medullaoblongata", "Midbrain", "OpticChiasma"),
  Small_intestine_merged = c("Duodenum", "Jejunum", "Ileum"),
  Large_intestine_merged = c("Colon", "Rectum")
)

targets <- names(merge_plan)
if (!is.null(selected_targets)) {
  unknown <- setdiff(selected_targets, targets)
  if (length(unknown) > 0) {
    stop("Unknown merge target(s): ", paste(unknown, collapse = ", "))
  }
  targets <- selected_targets
}

for (target in targets) {
  members <- merge_plan[[target]]
  paths <- file.path(input_dir, paste0(members, "_annotation.rds"))
  missing <- paths[!file.exists(paths)]
  if (length(missing) > 0) {
    stop("Missing input RDS for ", target, ": ", paste(missing, collapse = ", "))
  }

  out_file <- file.path(output_dir, paste0(target, "_annotation.rds"))
  if (file.exists(out_file) && !force_rebuild) {
    message("Skip existing merged reference: ", out_file)
    next
  }

  objs <- lapply(paths, readRDS)
  for (i in seq_along(objs)) {
    objs[[i]]$Tissue <- members[[i]]
  }

  merged <- merge(
    objs[[1]],
    y = objs[2:length(objs)],
    add.cell.ids = members
  )

  saveRDS(merged, out_file)
  message("Wrote merged reference: ", out_file)
}
