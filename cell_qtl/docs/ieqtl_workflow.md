# Sheep cell-type ieQTL workflow

## Goal

Replicate the paper's cell-type ieQTL logic for sheep on IAS:

- bulk RNA-seq expression
- genotype data
- single-cell reference-derived cell-type fractions
- genotype x cell-type fraction interaction testing

## Verified server assets

- IAS home: `<HPC_ROOT>`
- Existing sheep project: `<HPC_ROOT>/00.Sheep_Single_Cell_Atlas`
- ieQTL directory: `<HPC_ROOT>/00.Sheep_Single_Cell_Atlas/00.cell_type_ieQTL`
- Deconvolution script: `<HPC_ROOT>/00.Sheep_Single_Cell_Atlas/00.cell_type_ieQTL/00.cell_type_deconvolution/DWLS_CellComponents_deconvolution.R`
- Bulk sample manifest: `<HPC_ROOT>/00.Sheep_Single_Cell_Atlas/00.cell_type_ieQTL/00.cell_type_deconvolution/bulk_count_tpm/sample_ind_tis.tsv`
- OmiGA: `<HPC_ROOT>/OmiGA-build-v1.1.0-beta.1+250817/bin/OmiGA`

## What the paper does for ieQTL

From the cited 2025 cattle paper:

- Only cell types or cell states with fraction greater than 5 percent were considered.
- Samples beyond mean +/- 3 SD for the tested interaction factor were excluded.
- The tested interaction factor was the estimated cell-type or cell-state fraction.
- ieQTL mapping used OmiGA `--mode cis_interaction`.
- Other parameters were kept the same as the eQTL mapping step.

## Recommended sheep pipeline

1. Pick a tissue-cell type pair with enough samples and a stable deconvolution profile.
2. Confirm the deconvolution matrix exists for that tissue.
3. Generate an interaction table from the cell-type fraction matrix.
4. Filter interaction outliers with the paper's mean +/- 3 SD rule.
5. Reuse the tested eGenes from the cis-eQTL stage.
6. Run OmiGA `cis_interaction` with:
   - PLINK genotype prefix
   - expression phenotype file
   - phenotype annotation
   - sample ID map
   - the same covariates used for cis-eQTL
   - interaction file for the selected cell type
7. Review QQ, genomic inflation, lead ieGenes, and tissue-cell specificity.

## Immediate priorities

The deconvolution stage already exists on IAS. The missing piece is a clean, repeatable ieQTL launch layer.

Start with one tissue-cell type pair rather than all tissues. Blood or mammary gland are usually the most forgiving because interaction models need enough effective sample size.

## Suggested first run

Use one pair with clear deconvolution output, such as:

- tissue: `Blood`
- single-cell reference tissue: `PBMC`
- candidate cell type: `CD4_plus__T_cells` or `B_cells`

Before running:

- verify the fraction matrix orientation and sample IDs
- verify the expression phenotype file matches the same sample namespace
- verify the tested eGenes file from cis-eQTL is available
- verify covariates are the same as the earlier eQTL run

## Local helper scripts

Prepare interaction input:

```bash
python scripts/prepare_ieqtl_inputs.py \
  --sample-manifest /path/to/sample_ind_tis.tsv \
  --deconv /path/to/deconv_matrix.tsv \
  --tissue Blood \
  --cell-type CD4_plus__T_cells \
  --outdir work/blood_cd4
```

Build and run an OmiGA command:

```bash
bash scripts/run_ieqtl_omiga.sh
```

The shell wrapper is template-driven by environment variables so it can be adapted per tissue.

## Open questions to settle before large-scale runs

- Which sheep tissues have complete genotype, expression, and deconvolution overlap?
- What is the canonical phenotype file format already used in your sheep eQTL stage?
- Where is the tested eGenes file from cis-eQTL stored?
- Should the 5 percent rule be enforced by mean fraction, median fraction, or tissue-level estimated median as in the paper's descriptive section?

Until those are fixed, scale-out across all tissues is premature.
