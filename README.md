# SheepCA genetics analysis code

English | [中文说明](README.zh-CN.md)

Public analysis code for the **Sheep Cell Atlas (SheepCA)** — single-cell
regulatory genetics and cross-species complex-trait mapping in sheep
(1.46M cells, 42 tissues, 129 cell types).

**Authors:** X. Zhang\*, **X. Sun\*** (second co-first author), et al.

*\* Equal contribution (co-first authors) · † Corresponding author (co-corresponding author where marked).*

The repository is organised by the three manuscript analysis topics, with
directories numbered by analysis module and processing order (not by figure
number), following the thematic, numbered workflow style of the
[FarmGTEx Cattle Cell Atlas pipeline](https://github.com/FarmGTEx/CattleCellAtlas_pipeline_V0):

```text
01_ieQTL_cell_type_regulation/       cell-type interaction eQTLs (ieQTL) and bulk-eQTL comparison
02_complex_trait_cell_mapping/       sheep complex-trait cell mapping (scPagwas, PCC candidates)
03_cross_species_disease_analysis/   human-disease GWAS mapped onto sheep cells
supporting_analyses_not_in_requested_figures/   supporting colocalization and regulatory-annotation analyses
cell_qtl/                       upstream DWLS deconvolution + OmiGA ieQTL workflow (see cell_qtl/SOURCE_README.md)
```

Note on terminology: *ieQTL* here refers to genotype-by-inferred-cell-fraction
interaction in bulk samples (DWLS deconvolution + OmiGA), not direct
single-cell eQTL. The upstream DWLS/OmiGA workflow is in [`cell_qtl/`](cell_qtl/SOURCE_README.md) in this repository, with a maintained driver also in
[BioMultiOmics-Toolkit](https://github.com/sunxiangrong/BioMultiOmics-Toolkit/blob/main/01_server_pipelines/04_post_gwas_methods/06_ieqtl_dwls_and_omiga_driver.sh);
this repository starts from the resulting ieQTL calls and trait-mapping tables.

## Quick start

Create the environment and run the smoke test (syntax and `--help` checks for
the Python entry points):

```bash
conda env create -f environment.yml
conda activate sheepca-genetics
bash tests/smoke_test.sh
```

Example — rank PCC candidate contexts from per-context tables
(see `config/pcc_contexts.example.tsv` for the context list format):

```bash
python 02_complex_trait_cell_mapping/03_candidate_genes_and_pathways/00_rank_candidate_contexts.py \
  --input-dir /path/to/pcc_tables \
  --contexts config/pcc_contexts.example.tsv \
  --out-dir results/pcc_contexts \
  --include-all-genes
```

Example — prepare ieGene sharing tables from OmiGA summary outputs:

```bash
python 01_ieQTL_cell_type_regulation/01_ieQTL_discovery_and_sharing/00_prepare_sharing_tables.py \
  --summary /path/to/iegene_summary.tsv \
  --merged /path/to/merged_ieqtl.tsv.gz \
  --out-dir results/sharing_tables
```

Every script documents its inputs and outputs in its module README; input
schemas are specified in [`docs/data-contracts.md`](docs/data-contracts.md),
and [`PUBLICATION_MANIFEST.tsv`](PUBLICATION_MANIFEST.tsv) maps each analysis
step to its public entry point.

## Data availability

This repository contains analysis code only. It does not contain restricted
genotypes, expression matrices, single-cell objects, or individual-level
metadata; scripts take all data locations as command-line arguments (see
[`config/README.md`](config/README.md)).

## Related repositories

- **[`BioMultiOmics-Toolkit`](https://github.com/sunxiangrong/BioMultiOmics-Toolkit)** — unified WGS, RNA-seq/scRNA-seq, Meta-GWAS and post-GWAS pipelines, Colab plotting templates, and the SheepGTEx TWAS module.
- **Academic homepage**: [https://sunxiangrong.github.io](https://sunxiangrong.github.io)

**Contact:** [xiangrong.sun@ucdconnect.ie](mailto:xiangrong.sun@ucdconnect.ie) · **GitHub:** [github.com/sunxiangrong](https://github.com/sunxiangrong)

— Xiangrong
