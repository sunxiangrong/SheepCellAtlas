# Xinong deconvolution rebuild

This document reorganizes the `xinong`-side deconvolution inputs using the newly confirmed sheep GTEx files.

## Goal

Prepare a clean deconvolution input layer for sheep cell-type ieQTL:

- standard sample manifest
- bulk TPM and count matrices split by tissue
- explicit bulk-to-sc reference mapping
- a reproducible handoff to DWLS or another deconvolution runner

## Confirmed input files on xinong

Main eQTL directory:
- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL`

Raw sample-to-tissue file:
- `ind_tis_sample_melt40.tsv`

Generated standard sample manifest:
- `sample_ind_tis.tsv`

Bulk expression matrices:
- `x00_18.tpm.txt`
- `x12.tpm.txt`
- `sheep.PCGlnc.gene.merged.count.txt`

Single-cell reference candidates:
- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/sc/ourdata.rds`
- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/sc/publicdata.rds`

## How the sample manifest was derived

Source rows in `ind_tis_sample_melt40.tsv` look like:

```tsv
GS12    Heart   XZ12
```

The old sheep QTL script `02.prepare.sh` (`<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/bak/v1.min40_split/02.prepare.sh`) used:

```bash
awk '{print $1"_"$2"\t"$3}'
```

This proves:
- column 1 is the raw individual identifier
- column 2 is the tissue
- column 3 is the sample identifier
- the old workflow built the effective expression sample key as `individual_raw + "_" + tissue`

The standardized manifest therefore uses:

```tsv
sample    individual    tissue
XZ12      GS12_Heart    Heart
```

## Why this matters

Existing phenotype BED files use sample columns such as:
- `SAMEA103992880_Blood`
- `SAMN03940439_Blood`

So the rebuilt deconvolution workflow should default to the `individual` column when matching bulk matrix columns.

## Local project helpers

Build the standard manifest:

```bash
bash scripts/build_xinong_sample_manifest.sh
```

Split the main TPM matrix by tissue:

```bash
python scripts/split_xinong_bulk_by_tissue.py \
  --matrix <CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/x00_18.tpm.txt \
  --manifest <CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/sample_ind_tis.tsv \
  --outdir <CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/04.cell_type_ieQTL/00.cell_type_deconvolution/bulk_count_tpm/00.tpm
```

Split the main count matrix by tissue:

```bash
python scripts/split_xinong_bulk_by_tissue.py \
  --matrix <CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/sheep.PCGlnc.gene.merged.count.txt \
  --manifest <CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/sample_ind_tis.tsv \
  --outdir <CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/04.cell_type_ieQTL/00.cell_type_deconvolution/bulk_count_tpm/00.count
```

## bulk-to-sc mapping

The old `xinong` workflow did not expose one canonical mapping file.

For the rebuilt workflow, use:
- [bulk_to_sc_mapping.tsv](../config/bulk_to_sc_mapping.tsv)

This mapping is currently a practical draft built from:
- the `xinong` bulk tissue directories under `v10.sex_specific`
- the working `ias` sheep atlas deconvolution choices

## Remaining decisions before running deconvolution

- choose whether `x00_18.tpm.txt` or `x12.tpm.txt` is the intended TPM source
- inspect `ourdata.rds` and `publicdata.rds` metadata to decide whether to use one or merge both
- confirm whether any tissues need merged sc references such as `Brain_merged` or `Small_intestine_merged`

## Known DWLS script issue and fix

The old IAS TPM deconvolution script failed on tissues such as `Jejunum_Jejunum` and `Lymph_node_Lymphnode` even when memory was sufficient.

Root cause:
- the script defined a general cell-type sanitizer
- but then used a narrower replacement chain before `buildSignatureMatrixMAST`
- names such as `Progenitor_cells__Transit_amplifying_cells,_TACs_` still contained commas
- `buildSignatureMatrixMAST` later built object names from these labels and failed inside `parse()`

Local fixed runner:
- [scripts/run_dwls_deconvolution.R](../scripts/run_dwls_deconvolution.R)

What it changes:
- applies one consistent sanitizer to every `cell_type`
- replaces all non-alphanumeric and non-underscore characters
- writes `celltype_name_map.tsv` so sanitized names can be traced back to the original labels
