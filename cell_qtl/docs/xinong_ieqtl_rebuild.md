# Xinong ieQTL rebuild

This note defines the clean rebuild layout for sheep cell-type ieQTL on `xinong`.

## Rebuild target

Recommended new directory:

```text
<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL_rebuild
```

## Why rebuild instead of patching the old directory

The old directory mixes:

- TPM and count assumptions
- stale manifests
- partially generated interaction files
- empty or unfinished OmiGA outputs
- filename parsing logic that breaks merged references

The old directory can still be kept as historical reference:

- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL`

## Proposed directory layout

```text
08.cell_type_ieQTL_rebuild/
  00.inputs/
    00.sample_manifest/
    01.reference_mapping/
    02.bulk_eqtl_inputs/
  01.scripts/
  02.deconvolution/
    00.dwls_tpm_results/
    01.dwls_count_results/
  03.interaction_terms/
    00.tpm/
    01.count/
  04.omiga_output/
    00.tpm/
    01.count/
  05.summary/
  06.logs/
  docs/
```

## Inputs to wire in

Sample manifest:
- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/sample_ind_tis.tsv`

Bulk TPM matrices:
- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/x00_18.tpm.txt`
- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/x12.tpm.txt`

Bulk count matrix:
- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/sheep.PCGlnc.gene.merged.count.txt`

Single-cell references:
- tissue-level references under
  `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/08.single_cell/01_rds`

## Recommended execution order

1. build and validate `sample_ind_tis.tsv`
2. split bulk TPM by tissue
3. finish missing DWLS TPM pairs on xinong
4. collect a clean `dwls_tpm_results` directory
5. generate ieQTL interaction files
6. run a single-tissue OmiGA pilot
7. expand to the full ieQTL set

## Immediate migration set from the local project

Configs:
- `config/bulk_to_sc_mapping.tsv`
- `config/xinong_deconvolution_paths.env`

Scripts:
- `scripts/build_xinong_sample_manifest.sh`
- `scripts/split_xinong_bulk_by_tissue.py`
- `scripts/run_dwls_deconvolution.R`
- `scripts/submit_xinong_count_rerun.sh`
- `scripts/prepare_ieqtl_inputs.py`
- `scripts/run_ieqtl_omiga.sh`

Docs:
- `docs/ieqtl_workflow.md`
- `docs/xinong_deconvolution.md`
- `docs/xinong_inputs.md`
- `docs/xinong_ieqtl_rebuild.md`
