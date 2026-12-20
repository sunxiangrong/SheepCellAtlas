# 01 · 全局谱系关联

对应 Fig. 6a：15 个性状 × 8 个谱系的关联及多重校正。GWAS 输入准备与 scPagwas 运行见 BioMultiOmics-Toolkit 流水线；本模块负责该面板的汇总与作图。

`01_plot_lineage_associations.py` 只从已有的关联汇总表生成谱系结果图，当前脚本中的性状/输入范围不等于论文指定的 15×8 全量分析；运行前需确认输入确实覆盖目标性状和谱系。
