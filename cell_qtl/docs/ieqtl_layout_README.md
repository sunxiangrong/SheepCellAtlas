# Sheep cell type ieQTL workflow

这个目录现在只保留一个主目录：

- `08.cell_type_ieQTL`

并在目录内部区分两套口径：

- `strict`
  - 新版严格过滤
  - 代表规则包括更严格的样本对齐、细胞比例过滤和异常值处理
- `relaxed`
  - 旧版宽松过滤
  - 代表规则是旧脚本口径，例如按中位数比例阈值保留 cell type

## 主目录结构

- `00.inputs/`
  - `00.sample_manifest/`
  - `01.reference_mapping/`
  - `02.bulk_eqtl_inputs/`
  - `03.deconv_relaxed_count/`
  - `04.deconv_relaxed_tpm/`
  - `05.deconv_strict_count/`
  - `06.deconv_strict_tpm/`

- `01.scripts/`
  - `00.strict/`
  - `10.relaxed/`

- `02.interaction_terms/`
  - `00.strict_count/`
  - `01.strict_tpm/`
  - `10.relaxed_count/`
  - `11.relaxed_tpm/`

- `03.omiga_output/`
  - `00.strict_count/`
  - `01.strict_tpm/`
  - `10.relaxed_count/`
  - `11.relaxed_tpm/`

- `04.summary/`
  - `00.strict_count/`
  - `01.strict_tpm/`
  - `10.relaxed_count/`
  - `11.relaxed_tpm/`
  - `20.compare/`

- `05.figures/`
  - `00.strict_count/`
  - `01.strict_tpm/`
  - `10.relaxed_count/`
  - `11.relaxed_tpm/`
  - `20.compare/`

- `06.logs/`
  - `00.strict_count/`
  - `01.strict_tpm/`
  - `10.relaxed_count/`
  - `11.relaxed_tpm/`

- `98.archive/`
  - 历史输入、旧链接、rebuild 残留和其它归档内容

## 当前使用原则

- `strict` 是当前正式结果的主线
- `relaxed` 作为宽松口径对照和补充
- 旧的 `08.cell_type_ieQTL_rebuild` 已经并入当前主目录
- 不再保留额外第二个 `08` 主目录

## 宽松标准重新跑

宽松标准使用：

- `01.scripts/10.relaxed/config.sh`
- `01.scripts/10.relaxed/00_run_pipeline.sh`

通过设置：

- `DECONV_MODE=count`
- `DECONV_MODE=tpm`

分别重跑 relaxed `count` 和 relaxed `tpm` 的：

- interaction 生成
- OmiGA `cis_interaction`

## 清单表

当前目录状态和结果数量对比写到：

- `04.summary/20.compare/ieqtl_layout_inventory.tsv`
- `04.summary/20.compare/ieqtl_summary_file_manifest.tsv`
