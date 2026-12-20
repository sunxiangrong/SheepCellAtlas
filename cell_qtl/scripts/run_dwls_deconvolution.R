#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(SeuratObject))
suppressPackageStartupMessages(library(SingleCellExperiment))
suppressPackageStartupMessages(library(remotes))
suppressPackageStartupMessages(library(Biobase))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(future.apply))
suppressPackageStartupMessages(library(DWLS))
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript run_dwls_deconvolution.R <sc_file> <bulk_file> <output_dir>")
}

sc_file <- args[1]
bulk_file <- args[2]
output_dir <- args[3]

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_file <- file.path(output_dir, basename(bulk_file))
name_map_file <- file.path(output_dir, "celltype_name_map.tsv")

sanitize_celltype_names <- function(x) {
  x <- trimws(as.character(x))
  x <- gsub("\\+", "_plus_", x)
  x <- gsub("/", "_slash_", x)
  x <- gsub("[^A-Za-z0-9_]", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

sc <- readRDS(sc_file)

if (!"cell_type" %in% colnames(sc@meta.data)) {
  stop("Missing `cell_type` column in sc@meta.data")
}
sample_col <- NULL
if ("sample" %in% colnames(sc@meta.data)) {
  sample_col <- "sample"
} else if ("orig.ident" %in% colnames(sc@meta.data)) {
  sample_col <- "orig.ident"
} else {
  stop("Missing both `sample` and `orig.ident` columns in sc@meta.data")
}

Idents(sc) <- "cell_type"
if ("Unknown cells" %in% levels(Idents(sc))) {
  sc <- subset(sc, idents = "Unknown cells", invert = TRUE)
}

counts <- data.frame(sc@assays$RNA@counts)
meta <- data.frame(sc@meta.data, stringsAsFactors = FALSE)

original_cell_types <- meta$cell_type
unique_cell_types <- unique(original_cell_types)
sanitized_unique_cell_types <- make.unique(
  sanitize_celltype_names(unique_cell_types),
  sep = "_"
)
celltype_map <- setNames(sanitized_unique_cell_types, unique_cell_types)
sanitized_cell_types <- unname(celltype_map[original_cell_types])

name_map <- data.frame(
  original_cell_type = unique_cell_types,
  sanitized_cell_type = sanitized_unique_cell_types,
  stringsAsFactors = FALSE
)
fwrite(name_map, name_map_file, sep = "\t", quote = FALSE)

phenoData <- data.frame(
  cell_type = sanitized_cell_types,
  sample = meta[[sample_col]],
  row.names = rownames(meta),
  stringsAsFactors = FALSE
)

message("Sanitized cell types used for signature matrix:")
print(sort(unique(phenoData$cell_type)))
if (length(unique(phenoData$cell_type)) >= nrow(phenoData)) {
  stop("Sanitized cell types unexpectedly became cell-level unique labels")
}

Signature <- buildSignatureMatrixMAST(
  scdata = counts,
  id = phenoData[, "cell_type"],
  path = output_dir,
  diff.cutoff = 0.5,
  pval.cutoff = 0.01
)

tpm <- fread(bulk_file)
tpm <- na.omit(tpm)
tpm <- as.data.frame(tpm)
rownames(tpm) <- tpm[, 1]
tpm <- tpm[, -1, drop = FALSE]
if (ncol(tpm) < 1) {
  stop("Bulk matrix has no sample columns after removing the gene column")
}

res <- data.frame()
for (j in seq_len(ncol(tpm))) {
  b <- setNames(tpm[, j], rownames(tpm))
  tr <- trimData(Signature, b)
  RES <- data.frame(t(solveDampenedWLS(tr$sig, tr$bulk)))
  res <- rbind(res, RES)
}

rownames(res) <- colnames(tpm)
res[res < 1e-5] <- 0

write.table(
  res,
  file = output_file,
  sep = "\t",
  quote = FALSE,
  row.names = TRUE,
  col.names = TRUE
)

message("DWLS deconvolution finished: ", output_file)
message("Cell type name map saved to: ", name_map_file)
