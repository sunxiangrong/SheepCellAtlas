# SheepCA 遗传调控与性状分析

[English](README.md) | 中文说明

**绵羊单细胞图谱（SheepCA）**的公开分析代码：绵羊单细胞调控遗传学与跨物种
复杂性状定位（146.6 万细胞、42 种组织、129 种细胞类型）。

**作者：** X. Zhang\*, **X. Sun\***（第二共同第一作者）, et al.

*\* 共同第一作者 · † 共同通讯作者（标注处）。*

代码按论文中的三个分析问题组织，目录编号表示分析模块和步骤顺序，不按图号
建文件夹；组织方式参考
[FarmGTEx Cattle Cell Atlas pipeline](https://github.com/FarmGTEx/CattleCellAtlas_pipeline_V0)
的主题分模块、模块内编号方式。

```text
01_ieQTL_cell_type_regulation/       细胞类型互作 ieQTL 及与 bulk eQTL 的比较
02_complex_trait_cell_mapping/       绵羊复杂性状细胞定位（scPagwas、PCC 候选）
03_cross_species_disease_analysis/   人类疾病 GWAS 到绵羊细胞的跨物种分析
supporting_analyses_not_in_requested_figures/   共定位与调控注释等支撑分析
cell_qtl/                       上游 DWLS 去卷积 + OmiGA ieQTL 流程（见 cell_qtl/SOURCE_README.md）
```

术语说明：这里的 *ieQTL* 指 bulk 样本中基因型 × 推断细胞比例的交互效应
（DWLS 去卷积 + OmiGA），不是 direct single-cell eQTL。上游 DWLS/OmiGA 流程见本仓 [`cell_qtl/`](cell_qtl/SOURCE_README.md)，维护版驱动脚本另见
[BioMultiOmics-Toolkit](https://github.com/sunxiangrong/BioMultiOmics-Toolkit/blob/main/01_server_pipelines/04_post_gwas_methods/06_ieqtl_dwls_and_omiga_driver.sh)；
本仓库从 ieQTL 结果与性状定位表开始。

## 快速开始

创建环境并运行冒烟测试（Python 入口脚本的语法与 `--help` 检查）：

```bash
conda env create -f environment.yml
conda activate sheepca-genetics
bash tests/smoke_test.sh
```

示例——由各背景的 PCC 表生成候选排序（背景清单格式见
`config/pcc_contexts.example.tsv`）：

```bash
python 02_complex_trait_cell_mapping/03_candidate_genes_and_pathways/00_rank_candidate_contexts.py \
  --input-dir /path/to/pcc_tables \
  --contexts config/pcc_contexts.example.tsv \
  --out-dir results/pcc_contexts \
  --include-all-genes
```

示例——由 OmiGA 汇总输出准备 ieGene 共享表：

```bash
python 01_ieQTL_cell_type_regulation/01_ieQTL_discovery_and_sharing/00_prepare_sharing_tables.py \
  --summary /path/to/iegene_summary.tsv \
  --merged /path/to/merged_ieqtl.tsv.gz \
  --out-dir results/sharing_tables
```

每个脚本的输入输出见其模块 README；输入格式规范见
[`docs/data-contracts.zh-CN.md`](docs/data-contracts.zh-CN.md)，
[`PUBLICATION_MANIFEST.zh-CN.tsv`](PUBLICATION_MANIFEST.zh-CN.tsv)
将每个分析步骤映射到其公开入口脚本。

## 数据说明

本仓库仅包含分析代码，不包含受限基因型、表达矩阵、单细胞对象或个体元数据；
所有数据路径均由脚本命令行参数传入（见 [`config/README.md`](config/README.md)）。

## 相关仓库

- **[`BioMultiOmics-Toolkit`](https://github.com/sunxiangrong/BioMultiOmics-Toolkit)** — WGS、RNA-seq/scRNA-seq、Meta-GWAS 与 post-GWAS 统一流水线、Colab 作图模板及 SheepGTEx TWAS 模块。
- **学术主页**：[https://sunxiangrong.github.io](https://sunxiangrong.github.io)

**联系方式：** [xiangrong.sun@ucdconnect.ie](mailto:xiangrong.sun@ucdconnect.ie) · **GitHub：** [github.com/sunxiangrong](https://github.com/sunxiangrong)

— Xiangrong
