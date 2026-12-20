# strict_tpm_q001 Reproducibility

这份文档整理 `08.cell_type_ieQTL` 中 `strict_tpm_q001` 这一版结果的完整链路，目标是让后续提交到 GitHub 后，别人能按文档快速理解：

- 这一版结果是什么
- 上游输入来自哪里
- interaction 是怎么准备的
- OmiGA 原始结果来自哪里
- `qval_g2 < 0.01` 是怎么重新定义出来的
- 当前版本和 `strict_tpm_rerun` 的关系

## 1. 当前版本的定义

当前 `strict_tpm_q001` 指的是：

- 基于旧版 `strict_tpm` OmiGA 输出
- 重新定义 `is_eGene`
- 规则只保留：
  - `qval_g2 < 0.01`
- 不再要求：
  - `pval_g2 < pval_g2_acat`

结果目录：

- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL/03.omiga_output/03.strict_tpm_q001`

统计目录：

- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL/04.summary/03.strict_tpm_q001`

统计文件：

- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL/04.summary/03.strict_tpm_q001/stats.tsv`

当前统计结果：

- `total_files = 121`
- `files_with_egene = 19`
- `total_egene_rows = 1018`
- `unique_genes = 877`
- `tissues_with_egene = 11`

## 2. 目录链路总览

这一版结果涉及的关键目录如下：

### 2.1 deconvolution 输入

- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL/00.inputs/06.deconv_strict_tpm`

说明：

- 这是 strict tpm 线的反卷积结果根目录
- 每个 pair 一个子目录
- 子目录下通常包含：
  - `*.txt`
  - `*_MIST.rds`
  - `*_MIST.RData`
  - `*_lrTest.csv`

例如：

- `.../06.deconv_strict_tpm/Embryo_Conceptus/`
- `.../06.deconv_strict_tpm/Oviduct_Oviduct/`
- `.../06.deconv_strict_tpm/Granulosa_cell_Ovary/`

### 2.2 strict_tpm interaction 目录

- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL/02.interaction_terms/01.strict_tpm`

结构：

- `<tissue>/<cell_type>/`

每个 `cell_type` 目录里常见文件：

- `interaction.tsv`
- `keep_samples.tsv`
- `prepare.stdout.log`
- `prepare.stderr.log`
- 有时还有 `summary.json`

示例：

- `.../02.interaction_terms/01.strict_tpm/Oviduct/Ciliated_cells/interaction.tsv`
- `.../02.interaction_terms/01.strict_tpm/Oviduct/Ciliated_cells/keep_samples.tsv`

`interaction.tsv` 的格式是：

- 第一列：`sample`
- 第二列：当前 cell type 的 interaction 值

例如：

```tsv
sample	Ciliated_cells
BZCJ77_Oviduct	-0.24703899073897728
FZ74_Oviduct	-0.24703899073897728
```

`keep_samples.tsv` 是后续 strict 重跑时最关键的样本白名单。

### 2.3 strict_tpm 原始 OmiGA 输出

- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL/03.omiga_output/01.strict_tpm`

这是 `strict_tpm_q001` 的直接上游。

里面每个组织目录下包含：

- `*.cis_qtl.txt.gz`
- `*.cis_qtl.iegene.txt.gz`

注意：

- 这批旧版 `strict_tpm` 存在系统性坏文件问题
- 也正因为这个问题，后续又启动了全量修复重跑：
  - `<CLUSTER_HOME>/.../03.omiga_output/13.strict_tpm_rerun`

### 2.4 q001 重定义输出

- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL/03.omiga_output/03.strict_tpm_q001`

这一步不是重新跑 OmiGA，而是：

- 读取 `01.strict_tpm` 下现成的 `*.cis_qtl.iegene.txt.gz`
- 按 `qval_g2 < 0.01` 重写 `is_eGene`
- 再写到 `03.strict_tpm_q001`

## 3. bulk / phenotype / genotype 输入

strict tpm 这条线当前统一基于 bulk 根目录：

- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/v1.min40_split`

每个组织目录约定如下：

- genotype prefix:
  - `<bulk_root>/<tissue>/genotypes/<tissue>`
- phenotype:
  - `<bulk_root>/<tissue>/phenotypes/<tissue>.expression.bed.gz`
- covariates:
  - `<bulk_root>/<tissue>/covFile/<tissue>.tsv`

当前默认使用的是：

- `phenotypes/<tissue>.expression.bed.gz`

不是：

- `phenotypes/<tissue>.tmm.expression.bed.gz`

## 4. interaction 准备脚本

本地仓库里的对应脚本是：

- [scripts/prepare_ieqtl_inputs.py](../scripts/prepare_ieqtl_inputs.py)

核心逻辑：

1. 读入 deconvolution 矩阵
2. 选择单个 `cell_type`
3. 用 covariate 样本顺序做样本对齐
4. 检查 `mean fraction >= fraction-threshold`
5. 对 interaction 值做 `mean ± 3 SD` 过滤
6. 写出：
   - `interaction.tsv`
   - `keep_samples.tsv`

当前 strict 线关键参数：

- `fraction-threshold = 0.05`
- `inverse-normal = TRUE`
- `3 SD` 样本过滤开启

## 5. OmiGA 运行脚本

本地模板脚本：

- [scripts/run_ieqtl_omiga.sh](../scripts/run_ieqtl_omiga.sh)

本地提交流程参考脚本：

- [scripts/submit_xinong_count_ieqtl.sh](../scripts/submit_xinong_count_ieqtl.sh)

虽然文件名里写的是 `count`，但它说明了当前 xinong ieQTL 提交层的基本模式：

1. 为每个 `tissue × cell_type` 准备一个 `interaction_dir`
2. 指定：
   - `GENO_PREFIX`
   - `PHENO_FILE`
   - `COVAR_FILE`
   - `INTERACTION_FILE`
   - `INTERACTION_NAME`
3. 调 OmiGA：
   - `--mode cis_interaction`
4. 从 `cis_qtl.txt.gz` 再派生 `cis_qtl.iegene.txt.gz`

`strict_tpm` 后来发现的系统性问题是：

- OmiGA 旧提交层没有总是保证
  - `interaction.tsv`
  - `keep_samples.tsv`
  - phenotype
  - covariate
  四者样本完全一致
- 导致一部分任务卡在：
  - `Loading interaction file ...`
- 最后遗留了结构空的 `*.cis_qtl.iegene.txt.gz`

## 6. q001 重定义脚本

当前使用的重定义脚本是远端这份：

- `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL/01.scripts/20.compare/redefine_qval_only.py`

逻辑非常简单：

1. 读取上游 `*.cis_qtl.iegene.txt.gz`
2. 对每一行读取 `qval_g2`
3. 重新写：
   - `is_eGene = TRUE` 当且仅当 `qval_g2 < 0.01`
4. 输出新的 `stats.tsv`

也就是说：

- `strict_tpm_q001` 不是新的 mapping 结果
- 只是旧 strict_tpm 结果的一个更严格显著性子集

## 7. 与 strict_tpm_rerun 的关系

当前还存在一条全量修复链路：

- rerun 输出：
  - `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL/03.omiga_output/13.strict_tpm_rerun`
- rerun 脚本：
  - `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL/01.scripts/20.compare/rerun_all_strict_tpm.py`
- rerun 日志：
  - `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL/06.logs/13.strict_tpm_rerun`

这条 rerun 的目的不是改阈值，而是修复旧 strict_tpm 的样本对齐问题：

1. 对每个 strict interaction 目录读取 `keep_samples.tsv`
2. 用这个白名单过滤 phenotype 和 covariate
3. 再重新跑 OmiGA

因此当前要特别区分两个版本：

- **当前可见的 `strict_tpm_q001`**
  - 基于旧 `01.strict_tpm`
  - 快速重定义版

- **未来更稳的 `strict_tpm_q001`**
  - 应该基于 `13.strict_tpm_rerun`
  - 即先修复 OmiGA，再重新做 q001

## 8. 复现建议

如果目标是完整复现当前仓库里已经汇报过的 `strict_tpm_q001` 统计结果，最短链路是：

1. 使用现有 strict tpm 原始输出：
   - `03.omiga_output/01.strict_tpm`
2. 运行：
   - `redefine_qval_only.py`
3. 输出到：
   - `03.omiga_output/03.strict_tpm_q001`
4. 再统计：
   - `04.summary/03.strict_tpm_q001/stats.tsv`

如果目标是复现一个**更干净、可作为正式终版**的 strict tpm q001，建议链路改成：

1. 使用：
   - `06.deconv_strict_tpm`
   - `02.interaction_terms/01.strict_tpm`
   - `v1.min40_split`
2. 先运行：
   - `rerun_all_strict_tpm.py`
3. 生成新的：
   - `13.strict_tpm_rerun`
4. 再基于 rerun 输出运行：
   - `redefine_qval_only.py`

## 9. 当前限制

当前这版 `strict_tpm_q001` 需要明确写出这个限制：

- 它继承的是旧 `strict_tpm` OmiGA 输出
- 而旧 `strict_tpm` 已确认存在系统性坏文件
- 因此 `strict_tpm_q001` 适合当前统计和阶段性汇报
- 但如果要作为长期正式版本，建议切换到：
  - `strict_tpm_rerun -> strict_tpm_q001`

## 10. 建议在 GitHub 中保留的文件

建议提交以下仓库文件：

- [README.md](../SOURCE_README.md)
- [docs/ieqtl_layout_README.md](ieqtl_layout_README.md)
- [docs/strict_tpm_q001_reproducibility.md](strict_tpm_q001_reproducibility.md)
- [scripts/prepare_ieqtl_inputs.py](../scripts/prepare_ieqtl_inputs.py)
- [scripts/run_ieqtl_omiga.sh](../scripts/run_ieqtl_omiga.sh)
- [scripts/submit_xinong_count_ieqtl.sh](../scripts/submit_xinong_count_ieqtl.sh)

此外，远端专用脚本路径也建议在仓库文档里保留引用：

- `.../01.scripts/20.compare/redefine_qval_only.py`
- `.../01.scripts/20.compare/rerun_all_strict_tpm.py`

这样仓库侧负责说明逻辑和路径，服务器侧负责实际执行。
