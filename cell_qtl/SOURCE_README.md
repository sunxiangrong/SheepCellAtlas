# cell_qtl

## 中文简介

这个项目用于整理和复现 sheep/goat GTEx 体系下的 cell-type interaction eQTL 分析，重点是：

- 单细胞参考驱动的反卷积结果
- bulk RNA-seq 表达矩阵
- genotype × cell-type fraction interaction
- OmiGA `cis_interaction` 结果重整、比较和复现

当前仓库主要对应西农目录下的：

- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL`

## English Overview

This repository organizes and documents the sheep/goat GTEx-style cell-type interaction eQTL workflow, with emphasis on:

- deconvolution based on single-cell references
- bulk RNA-seq expression inputs
- genotype × cell-type fraction interaction testing
- OmiGA `cis_interaction` result management, comparison, and reproducibility

The current working server-side project root is:

- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL`

## 当前重点 / Current Focus

- 整理 `count` 与 `tpm` 两条主线的输入来源与批次差异
- 明确 `strict` 与 `relaxed` 两套过滤口径
- 追踪 `qval_g2 < 0.01` 的新分支结果
- 为关键结果分支补齐可复现文档

## 关键结论 / Key Working Conclusions

### 中文

- `count` 线当前主要依赖旧的反卷积比例表
- `tpm` 线当前主要依赖新的反卷积结果
- `strict_tpm_q001` 当前定义为：
  - 只看 `qval_g2 < 0.01`
  - 不再要求 `pval_g2 < pval_g2_acat`
- 旧版 `strict_tpm` 存在系统性坏文件问题，因此后续又启动了：
  - `strict_tpm_rerun`

### English

- The `count` branch currently relies mainly on older deconvolution fraction tables.
- The `tpm` branch currently relies mainly on newer deconvolution outputs.
- The current `strict_tpm_q001` definition is:
  - keep hits with `qval_g2 < 0.01`
  - do not additionally require `pval_g2 < pval_g2_acat`
- The old `strict_tpm` branch contains systematic broken files, so a full:
  - `strict_tpm_rerun`
  was launched later.

## 服务器背景 / Verified Server Context

### IAS

- Server: `ias` (`<SERVER_HOST>`)
- Main sheep atlas path:
  - `<HPC_ROOT>/00.Sheep_Single_Cell_Atlas`
- ieQTL workspace:
  - `<HPC_ROOT>/00.Sheep_Single_Cell_Atlas/00.cell_type_ieQTL`
- Existing deconvolution results:
  - `<HPC_ROOT>/00.Sheep_Single_Cell_Atlas/00.cell_type_ieQTL/00.cell_type_deconvolution`
- OmiGA binary:
  - `<HPC_ROOT>/OmiGA-build-v1.1.0-beta.1+250817/bin/OmiGA`

### 西农 / Xinong

- Main QTL root:
  - `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL`
- ieQTL root:
  - `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL`
- bulk eQTL root used for current standardized runs:
  - `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/v1.min40_split`

## 文章规则起点 / Paper-Derived Starting Rules

Reference paper:

- Li et al. 2025, *An atlas of cell type specific regulatory effects in cattle*

Common ieQTL logic used in this project:

1. Use deconvoluted cell-type fractions as the interaction term.
2. Focus on cell types with fraction above 5 percent.
3. Remove samples outside mean +/- 3 SD for the selected interaction term.
4. Run OmiGA with `--mode cis_interaction`.
5. Keep covariates aligned with the original eQTL stage.

## 重点文档 / Key Documents

- [docs/ieqtl_workflow.md](docs/ieqtl_workflow.md)
- [docs/ieqtl_layout_README.md](docs/ieqtl_layout_README.md)
- [docs/xinong_deconvolution.md](docs/xinong_deconvolution.md)
- [docs/xinong_ieqtl_rebuild.md](docs/xinong_ieqtl_rebuild.md)
- [docs/xinong_inputs.md](docs/xinong_inputs.md)
- [docs/strict_tpm_q001_reproducibility.md](docs/strict_tpm_q001_reproducibility.md)

## 关键配置 / Key Config Files

- [config/bulk_to_sc_mapping.tsv](config/bulk_to_sc_mapping.tsv)
- [config/tpm_rerun_pairs.tsv](config/tpm_rerun_pairs.tsv)
- [config/xinong_deconvolution_paths.env](config/xinong_deconvolution_paths.env.example)
- [config/xinong_ieqtl_rebuild_paths.env](config/xinong_ieqtl_rebuild_paths.env.example)

## 关键脚本 / Key Scripts

- [scripts/prepare_ieqtl_inputs.py](scripts/prepare_ieqtl_inputs.py)
- [scripts/run_ieqtl_omiga.sh](scripts/run_ieqtl_omiga.sh)
- [scripts/submit_xinong_count_ieqtl.sh](scripts/submit_xinong_count_ieqtl.sh)
- [scripts/submit_xinong_tpm_rerun.sh](scripts/submit_xinong_tpm_rerun.sh)
- [scripts/submit_xinong_count_rerun.sh](scripts/submit_xinong_count_rerun.sh)
- [scripts/plot_ieqtl_interaction_example.py](scripts/plot_ieqtl_interaction_example.py)
- [scripts/build_ieqtl_summary_ppt.py](scripts/build_ieqtl_summary_ppt.py)

## strict_tpm_q001 复现入口 / strict_tpm_q001 Reproducibility Entry

如果要快速理解当前 `strict_tpm_q001` 这一版，请直接看：

- [docs/strict_tpm_q001_reproducibility.md](docs/strict_tpm_q001_reproducibility.md)

这份文档记录了：

- 远端输入路径
- strict TPM deconvolution 根目录
- interaction 目录结构
- 原始 strict_tpm OmiGA 输出与 rerun 输出
- 当前 `qval_g2 < 0.01` 的定义方式
- 当前版本的限制与推荐终版链路

## 当前仓库状态 / Repository Status

### 中文

- 这个仓库已经初始化并提交到 GitHub
- 当前适合继续补：
  - `relaxed_tpm_q001`
  - `strict_count_q001_rerun`
  - `strict_tpm_rerun` 终版复现文档

### English

- This repository is now initialized and pushed to GitHub.
- The next useful additions are:
  - reproducibility notes for `relaxed_tpm_q001`
  - reproducibility notes for `strict_count_q001_rerun`
  - a final rerun-based reproducibility note for `strict_tpm_rerun`
