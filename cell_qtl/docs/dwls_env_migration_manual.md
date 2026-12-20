# 西农 sheep cell-type ieQTL / DWLS 环境迁移操作手册

## 1. 当前项目路径

- 西农重建目录：
  - `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL_rebuild`
- 单细胞 reference：
  - `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/08.single_cell/01_rds`
- merged reference 输出：
  - `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL_rebuild/00.inputs/sc_references_merged`
- bulk expression 总矩阵：
  - `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/sheep.PCGlnc.gene.merged.tpm.txt`
  - `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/sheep.PCGlnc.gene.merged.count.txt`
- 样本表：
  - `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/01.eQTL/sample_ind_tis.tsv`

## 2. 当前流程整理

### 2.1 bulk 数据拆分

目的：
- 将全量 `count` / `TPM` 矩阵按组织拆成 `51` 个 tissue 文件

输入：
- `sheep.PCGlnc.gene.merged.tpm.txt`
- `sheep.PCGlnc.gene.merged.count.txt`
- `sample_ind_tis.tsv`

输出：
- `00.inputs/bulk_tpm_by_tissue/*.txt`
- `00.inputs/bulk_count_by_tissue/*.txt`

对应脚本：
- `split_xinong_bulk_by_tissue.py`

### 2.2 merged reference 构建

目的：
- 让 bulk 大组织和单细胞细分组织在粒度上对齐

需要 merge 的 3 组：
- `Brain_merged = Brainstriatum + Medullaoblongata + Midbrain + OpticChiasma`
- `Small_intestine_merged = Duodenum + Jejunum + Ileum`
- `Large_intestine_merged = Colon + Rectum`

依据：
- IAS 旧脚本 `00.run_DWLS_RDS_tpm.sh` 中明确使用：
  - `Brain -> Brain_merged`
  - `Small_intestine -> Small_intestine_merged`
  - `Large_intestine -> Large_intestine_merged`

输出：
- `Brain_merged_annotation.rds`
- `Small_intestine_merged_annotation.rds`
- `Large_intestine_merged_annotation.rds`

当前状态：
- 3 个 merged 文件都已落盘

### 2.3 DWLS 提交策略

当前提交脚本：
- `submit_xinong_tpm_rerun.sh`
- `submit_xinong_count_rerun.sh`

双队列策略：
- `mem_gb >= 260` 或 `sc_reference` 为 `*_merged` 的任务进 `fat`
- 其他任务进 `normal`

当前经验：
- merged reference 构建本身并不需要超大内存
- 真正的内存瓶颈在后面的 `DWLS buildSignatureMatrixMAST`

## 3. 当前遇到的问题

### 3.1 merged reference 本身

检查结果：
- `Small_intestine_merged_annotation.rds` 保留了：
  - `cell_type`
  - `orig.ident`
  - `Tissue`
- `Large_intestine_merged_annotation.rds` 也保留了这些字段
- `Brain_merged_annotation.rds` 曾出现过一次读取异常，后续需要继续核查

### 3.2 西农 `scrna` 环境缺包

当前西农环境：
- `<CLUSTER_HOME>/anaconda3/envs/scrna`

检查结果：
- 已有：
  - `Seurat`
  - `SeuratObject`
  - `SingleCellExperiment`
  - `Biobase`
  - `future.apply`
  - `data.table`
  - `dplyr`
  - `remotes`
- 缺失：
  - `DWLS`
  - `energy`

### 3.3 IAS 环境状态

IAS 可用环境：
- `<HPC_ROOT>/miniconda3/envs/R4.4`

验证结果：
- `DWLS = TRUE`
- `energy = TRUE`
- 其余依赖也齐全

结论：
- IAS 的 `R4.4` 是旧版可运行 `DWLS` 的标准环境

## 4. 正确的环境迁移思路

不要只手工复制单个 R 包目录。

原因：
- 只复制 `DWLS`、`energy` 会继续缺下游依赖
- 已经实测，复制后又报缺 `reshape`

正确思路：
- 用 `conda pack` 迁移完整 conda 环境
- 再单独打包完整 R library

## 5. 参考迁移流程解释

### 5.1 在源服务器构建并打包 conda 环境

```bash
mamba create -n scrna -c conda-forge -c bioconda r-base=4.2.0 python=3.10.12 pyscenic=0.12.1 netcdf4
conda pack -n scrna -o scrna.tar.gz
```

作用：
- 构建环境骨架
- 打包 Python、R、本地二进制与 conda 依赖

### 5.2 单独整理并打包 R 包库

```bash
mv scrna/lib/R/library scrna/lib/R/library_bak
cp -rax scrna/lib/R/library_bak scrna/lib/R/library
for i in `ls -d <HPC_ROOT>/R/x86_64-conda-linux-gnu-library/4.2/* | grep -v '00LOCK'` ; do ln -s $i scrna/lib/R/library ; done > scrna.rlib.log
for i in `ls -d <HPC_ROOT>/anaconda3/envs/scrna/lib/R/library/* | grep -v '00LOCK'` ; do ln -s $i scrna/lib/R/library ; done >> scrna.rlib.log
tar -zchf scrna.rlib.tar.gz scrna/lib/R/library > scrna.rlib.log
```

作用：
- 保留 conda 环境自带的基础 R 库
- 再把用户自己装的 R 包和现成环境里的 R 包一起链接进来
- 最终单独打包出完整 `R` 包库

核心思想：
- `scrna.tar.gz` 负责环境本体
- `scrna.rlib.tar.gz` 负责完整的 `R` 包集合

### 5.3 在目标服务器展开环境

```bash
mkdir scrna 
tar -zxf scrna.tar.gz -C scrna
conda activate scrna 
conda-unpack
mv scrna/lib/R/library scrna/lib/R/library_bak
tar -zxf scrna.rlib.tar.gz
```

作用：
- 解压完整 conda 环境
- 用 `conda-unpack` 修正路径
- 再覆盖为源服务器整理好的完整 R 包库

## 6. 本项目建议的迁移方案

### 方案 A：推荐

从 IAS 的 `R4.4` 或新建可运行 `DWLS` 的环境，按以下方式迁移到西农：

1. 在 IAS 准备一个完整 `DWLS` 可用环境
2. 用 `conda pack` 打包环境本体
3. 把整个 `R` library 单独打包
4. 复制到西农
5. 在西农解压并执行 `conda-unpack`
6. 让 `submit_xinong_tpm_rerun.sh` 和 `submit_xinong_count_rerun.sh` 的 `R_EXEC` 指向这个新环境

优点：
- 最稳
- 不会反复碰到 “缺一个补一个” 的问题

### 方案 B：不推荐

只从 IAS 拷单个包到西农现有 `scrna`：
- 已实测会继续缺下游依赖
- 不适合这次全量 `DWLS`

## 7. 当前建议执行顺序

1. 在 IAS 准备可打包的 `DWLS` 完整环境
2. 参考上面的 `conda pack + R library` 流程迁移到西农
3. 修改西农 `R_EXEC`
4. 先试跑 `Jejunum_Jejunum`
5. 通过后再全量提交 `TPM + count` 的 `DWLS`

## 8. 当前关键文件

- 重建版 `DWLS` 运行脚本：
  - `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL_rebuild/01.scripts/run_dwls_deconvolution.R`
- `TPM` 提交脚本：
  - `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL_rebuild/01.scripts/submit_xinong_tpm_rerun.sh`
- `count` 提交脚本：
  - `<CLUSTER_HOME>/00.sheep_goatGTEx/01.sheepGTEx/03.QTL/08.cell_type_ieQTL_rebuild/01.scripts/submit_xinong_count_rerun.sh`
- 自动等待 merged 后再提交的脚本：
