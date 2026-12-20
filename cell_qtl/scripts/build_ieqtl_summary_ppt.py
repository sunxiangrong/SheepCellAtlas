from pathlib import Path

from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN
from pptx.util import Inches, Pt


ROOT = Path(__file__).resolve().parents[1]  # cell_qtl/
OUT = ROOT / "ieqtl_summary_20260329.pptx"
DOCS = ROOT / "docs"

FIG_INTERACTION = DOCS / "Embryo_Conceptus__Trophectoderm_cells__PPA2__6_19246371.compare.png"
FIG_OLD_COUNT_STACK = DOCS / "DWLS_stacked_bar_top1_Embryo_Conceptus_old_count.png"
FIG_NEW_TPM_STACK = DOCS / "DWLS_stacked_bar_top1_Embryo_new_tpm.png"

prs = Presentation()
prs.slide_width = Inches(13.333)
prs.slide_height = Inches(7.5)

BG = RGBColor(248, 245, 238)
INK = RGBColor(30, 33, 36)
ACCENT = RGBColor(28, 81, 91)
ACCENT_2 = RGBColor(58, 139, 126)
ACCENT_3 = RGBColor(227, 123, 67)
MUTED = RGBColor(98, 102, 107)
WHITE = RGBColor(255, 255, 255)
SOFT = RGBColor(233, 237, 235)


def set_bg(slide):
    fill = slide.background.fill
    fill.solid()
    fill.fore_color.rgb = BG


def add_header(slide, title, subtitle=""):
    box = slide.shapes.add_textbox(Inches(0.55), Inches(0.28), Inches(12.0), Inches(0.7))
    p = box.text_frame.paragraphs[0]
    r = p.add_run()
    r.text = title
    r.font.size = Pt(24)
    r.font.bold = True
    r.font.color.rgb = ACCENT
    if subtitle:
        sub = slide.shapes.add_textbox(Inches(0.58), Inches(0.88), Inches(11.8), Inches(0.35))
        p2 = sub.text_frame.paragraphs[0]
        r2 = p2.add_run()
        r2.text = subtitle
        r2.font.size = Pt(11)
        r2.font.color.rgb = MUTED


def add_bullets(slide, items, left, top, width, height, font=18, color=INK):
    box = slide.shapes.add_textbox(Inches(left), Inches(top), Inches(width), Inches(height))
    tf = box.text_frame
    tf.clear()
    for i, item in enumerate(items):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.text = item
        p.font.size = Pt(font)
        p.font.color.rgb = color
        p.space_after = Pt(7)


def add_section_label(slide, text, left, top, width=2.8):
    shape = slide.shapes.add_shape(
        MSO_SHAPE.ROUNDED_RECTANGLE, Inches(left), Inches(top), Inches(width), Inches(0.34)
    )
    shape.fill.solid()
    shape.fill.fore_color.rgb = ACCENT
    shape.line.color.rgb = ACCENT
    p = shape.text_frame.paragraphs[0]
    p.alignment = PP_ALIGN.CENTER
    r = p.add_run()
    r.text = text
    r.font.size = Pt(12)
    r.font.bold = True
    r.font.color.rgb = WHITE


def add_table(slide, headers, rows, left, top, width, height, font=11):
    shape = slide.shapes.add_table(len(rows) + 1, len(headers), Inches(left), Inches(top), Inches(width), Inches(height))
    table = shape.table
    col_w = width / len(headers)
    for i in range(len(headers)):
        table.columns[i].width = Inches(col_w)
    for i, h in enumerate(headers):
        cell = table.cell(0, i)
        cell.text = str(h)
        cell.fill.solid()
        cell.fill.fore_color.rgb = ACCENT_2
        p = cell.text_frame.paragraphs[0]
        p.alignment = PP_ALIGN.CENTER
        p.font.size = Pt(font)
        p.font.bold = True
        p.font.color.rgb = WHITE
    for r_idx, row in enumerate(rows, start=1):
        for c_idx, val in enumerate(row):
            cell = table.cell(r_idx, c_idx)
            cell.text = str(val)
            if r_idx % 2 == 1:
                cell.fill.solid()
                cell.fill.fore_color.rgb = SOFT
            p = cell.text_frame.paragraphs[0]
            p.font.size = Pt(font)
            p.font.color.rgb = INK
            if c_idx == 0:
                p.font.bold = True


def add_metric_card(slide, title, value, note, left, top, color):
    card = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(left), Inches(top), Inches(2.45), Inches(1.2))
    card.fill.solid()
    card.fill.fore_color.rgb = WHITE
    card.line.color.rgb = color
    t = card.text_frame
    p1 = t.paragraphs[0]
    r1 = p1.add_run()
    r1.text = title
    r1.font.size = Pt(12)
    r1.font.bold = True
    r1.font.color.rgb = color
    p2 = t.add_paragraph()
    r2 = p2.add_run()
    r2.text = str(value)
    r2.font.size = Pt(24)
    r2.font.bold = True
    r2.font.color.rgb = INK
    p3 = t.add_paragraph()
    r3 = p3.add_run()
    r3.text = note
    r3.font.size = Pt(10)
    r3.font.color.rgb = MUTED


# Slide 1
slide = prs.slides.add_slide(prs.slide_layouts[6])
set_bg(slide)
add_header(slide, "Cell ieQTL Result Summary", "Sheep GTEx · batch comparison, parameter comparison, and plotting status")
add_section_label(slide, "Project Focus", 0.55, 1.18, 1.8)
add_bullets(
    slide,
    [
        "目标：比较旧 count 与新 tpm 两类流程，明确 strict / relaxed 与 q-value 收紧后的结果差异。",
        "重点：不同批次的 ieGene 数、pair 覆盖范围、作图输出与 strict_count 坏文件修复。",
        "简化结论：count 目前主要依赖旧反卷积表；tpm 目前主要依赖新反卷积表。",
    ],
    0.72,
    1.62,
    12.0,
    2.1,
    font=20,
)
add_metric_card(slide, "old count branch", "relaxed_count", "旧反卷积表原生配套", 0.75, 4.55, ACCENT)
add_metric_card(slide, "new tpm branch", "strict/relaxed_tpm", "新反卷积表", 3.45, 4.55, ACCENT_2)
add_metric_card(slide, "stricter branch", "strict_tpm_q001", "qval_g2 < 0.01", 6.15, 4.55, ACCENT_3)
add_metric_card(slide, "current blocker", "strict_count", "坏文件修复未完全收口", 8.85, 4.55, RGBColor(172, 82, 49))

# Slide 2
slide = prs.slides.add_slide(prs.slide_layouts[6])
set_bg(slide)
add_header(slide, "Methods, Inputs, And Parameters")
add_section_label(slide, "Input Layers", 0.55, 1.18, 1.6)
add_bullets(
    slide,
    [
        "bulk 输入固定到 v1.min40_split；表达矩阵统一使用 <tissue>.expression.bed.gz。",
        "count 线：当前作图 raw fraction 主要回退使用旧 count deconvolution 结果。",
        "tpm 线：当前 strict_tpm / relaxed_tpm 使用新 tpm deconvolution 结果。",
    ],
    0.72,
    1.58,
    6.0,
    2.0,
    font=16,
)
add_section_label(slide, "Filtering And Calls", 6.85, 1.18, 1.9)
add_bullets(
    slide,
    [
        "relaxed：旧逻辑，按 median proportion cutoff 过滤，无 3SD 样本剔除。",
        "strict：fraction threshold = 0.05；按 mean ± 3SD 去除异常样本；interaction 做标准化处理。",
        "SNP 过滤：MAF threshold = 0.05。",
        "正式 ieGene：qval_g2 < 0.05 且 pval_g2 < pval_g2_acat。",
        "更严格分支：仅把 qval_g2 阈值从 0.05 收紧到 0.01，其余参数不变。",
    ],
    7.02,
    1.58,
    5.55,
    2.9,
    font=16,
)
headers = ["branch", "deconv source", "main parameters", "status"]
rows = [
    ["relaxed_count", "old count", "older / relaxed", "stable"],
    ["strict_count", "count, raw plot uses old count", "strict sample filter", "repairing bad OmiGA files"],
    ["relaxed_tpm", "new tpm", "relaxed", "stable"],
    ["strict_tpm", "new tpm", "strict", "stable"],
    ["strict_tpm_q001", "strict_tpm downstream", "qval_g2 < 0.01", "stable"],
]
add_table(slide, headers, rows, 0.6, 4.65, 12.0, 2.15, font=11)

# Slide 3
slide = prs.slides.add_slide(prs.slide_layouts[6])
set_bg(slide)
add_header(slide, "Overall ieGene Results")
headers = ["branch", "total_files", "files_with_egene", "egene_rows", "unique_genes", "tissues"]
rows = [
    ["strict_count", 95, 18, 1430, 966, 9],
    ["relaxed_count", 120, 87, 18326, 8925, 40],
    ["strict_tpm", 121, 27, 5067, 3939, 17],
    ["relaxed_tpm", 78, 49, 5994, 4629, 26],
]
add_table(slide, headers, rows, 0.55, 1.45, 12.2, 3.0, font=12)
add_bullets(
    slide,
    [
        "relaxed_count 的 ieGene 最多，反映旧 count 配套链路覆盖范围最广。",
        "strict_count 显著更少，但当前受原始坏文件问题影响，不宜直接与 q001 正式比较。",
        "strict_tpm 与 relaxed_tpm 都是新 tpm 流程，适合作为当前正式主线结果。",
    ],
    0.75,
    5.0,
    11.9,
    1.6,
    font=18,
)

# Slide 4
slide = prs.slides.add_slide(prs.slide_layouts[6])
set_bg(slide)
add_header(slide, "Stricter q-value Branch: strict_tpm vs strict_tpm_q001")
add_metric_card(slide, "strict_tpm", "27 files", "5067 eGene rows · 3939 genes", 0.75, 1.55, ACCENT_2)
add_metric_card(slide, "strict_tpm_q001", "19 files", "1018 eGene rows · 877 genes", 3.55, 1.55, ACCENT_3)
add_metric_card(slide, "row reduction", "80%", "5067 -> 1018", 6.35, 1.55, ACCENT)
add_metric_card(slide, "gene reduction", "78%", "3939 -> 877", 9.15, 1.55, RGBColor(153, 102, 51))
add_bullets(
    slide,
    [
        "仅修改一项参数：qval_g2 0.05 -> 0.01。",
        "其余过滤参数不变，因此这个分支最适合直接评估更严格显著性阈值对结果数量的影响。",
        "结论：文件数略减，但总 eGene 行数和 unique genes 都明显收缩，说明原本 0.05 阈值下包含大量边缘 signal。",
    ],
    0.8,
    3.55,
    12.0,
    2.0,
    font=18,
)
headers = ["branch", "files_with_egene", "egene_rows", "unique_genes", "tissues"]
rows = [["strict_tpm", 27, 5067, 3939, 17], ["strict_tpm_q001", 19, 1018, 877, 11]]
add_table(slide, headers, rows, 1.15, 5.35, 11.0, 1.35, font=12)

# Slide 5
slide = prs.slides.add_slide(prs.slide_layouts[6])
set_bg(slide)
add_header(slide, "Pair Mapping And Old/New Pair Coverage")
headers = ["pair", "bulk_tissue", "sc_reference", "old_count", "new_count", "new_strict_tpm", "new_relaxed_tpm"]
rows = [
    ["Abomasum_Abomasum", "Abomasum", "Abomasum", 1, 0, 0, 1],
    ["Artery", "Artery", "", 0, 1, 0, 0],
    ["Blood_PBMC", "Blood", "PBMC", 1, 0, 0, 0],
    ["Granulosa_cell_Ovary", "Granulosa_cell", "Ovary", 0, 0, 1, 1],
    ["Embryo_Conceptus", "Embryo", "Conceptus", 1, 1, 1, 1],
    ["Cerebral_cortex_Cerebralcortex", "Cerebral_cortex", "Cerebralcortex", 1, 0, 1, 0],
]
add_table(slide, headers, rows, 0.45, 1.45, 12.35, 2.55, font=10)
add_bullets(
    slide,
    [
        "pair 解析按 rsplit(\"_\", 1)：前一列是 bulk_tissue，后一列是 sc_reference。",
        "当前共整理到 64 个 pair：旧 relaxed_count 覆盖 40 个；新 strict_count 9 个；新 strict_tpm 17 个；新 relaxed_tpm 26 个。",
        "pair 覆盖范围差异解释了旧 count 与新 tpm 在组织/参考选择上的显著不同。",
    ],
    0.75,
    4.45,
    11.8,
    1.5,
    font=18,
)

# Slide 6
slide = prs.slides.add_slide(prs.slide_layouts[6])
set_bg(slide)
add_header(slide, "Deconvolution Comparison: old count vs new tpm")
slide.shapes.add_picture(str(FIG_OLD_COUNT_STACK), Inches(0.65), Inches(1.35), width=Inches(5.8))
slide.shapes.add_picture(str(FIG_NEW_TPM_STACK), Inches(6.9), Inches(1.35), width=Inches(5.8))
add_section_label(slide, "old count", 1.95, 5.2, 1.5)
add_section_label(slide, "new strict_tpm", 8.25, 5.2, 1.9)
add_bullets(
    slide,
    [
        "旧 count 堆积图总数 48，新 strict_tpm 堆积图总数 51。",
        "共有 pair 37 个；旧独有 11 个，多为旧脑区/旧肠道拆分；新独有 14 个，多为新 pair 体系和合并组织。",
    ],
    0.8,
    5.7,
    12.0,
    1.0,
    font=17,
)

# Slide 7
slide = prs.slides.add_slide(prs.slide_layouts[6])
set_bg(slide)
add_header(slide, "Interaction Example Plot")
slide.shapes.add_picture(str(FIG_INTERACTION), Inches(0.7), Inches(1.35), width=Inches(7.4))
add_bullets(
    slide,
    [
        "示例来自 relaxed_count / Embryo_Conceptus / Trophectoderm_cells / PPA2 / 6_19246371。",
        "现在作图图例使用真实基因型标签，不再显示 0/1/2。",
        "脚本已加入拟合保护：某个 genotype 组样本过少或 x 几乎不变化时，仅保留散点，避免整张图失败。",
    ],
    8.45,
    1.6,
    4.1,
    2.2,
    font=16,
)
headers = ["plot branch", "png count", "status"]
rows = [
    ["relaxed_count", 3517, "running"],
    ["relaxed_tpm", 1824, "running"],
    ["strict_tpm", 1877, "mostly complete"],
    ["strict_tpm_q001", 975, "parallel plotting"],
]
add_table(slide, headers, rows, 8.35, 4.1, 4.25, 2.0, font=10)

# Slide 8
slide = prs.slides.add_slide(prs.slide_layouts[6])
set_bg(slide)
add_header(slide, "Current Technical Issues")
add_bullets(
    slide,
    [
        "strict_count 原始 OmiGA 结果中 69/95 个 cis_qtl.iegene 文件为空，根因是 strict sample filtering 后 interaction 与 phenotype/covariate 样本未同步过滤。",
        "并行修复已经补回 67 个；剩余 2 个都是 C7_plus stromal cells，问题集中在名字尾部下划线与目录映射。",
        "作图阶段已经修掉的错误：CRLF 行尾污染 genotype_prefix；np.polyfit 对病态数据崩溃；基因型标签仍显示 0/1/2。",
        "运行性能的主要成本在 conda run 初始化和 pandas/matplotlib 导入，因此批量图采用按分支提交或每图一核并行，而不是反复冷启动。",
    ],
    0.72,
    1.5,
    12.0,
    4.2,
    font=18,
)
add_metric_card(slide, "strict_count repaired", "67 / 69", "two special cases still pending", 0.9, 5.8, ACCENT_3)
add_metric_card(slide, "strict_tpm_q001 plots", "975", "currently best presentation branch", 3.8, 5.8, ACCENT_2)
add_metric_card(slide, "current storage", "166.6T / 170T", "close to quota limit", 6.7, 5.8, RGBColor(168, 101, 62))
add_metric_card(slide, "recommended next", "finish strict_count", "then redefine strict_count_q001", 9.6, 5.8, ACCENT)

# Slide 9
slide = prs.slides.add_slide(prs.slide_layouts[6])
set_bg(slide)
add_header(slide, "Recommended Narrative For Report")
add_bullets(
    slide,
    [
        "第一层结论：count 目前主要使用旧反卷积表，tpm 目前主要使用新反卷积表。",
        "第二层结论：若看稳定主线结果，strict_tpm 与 strict_tpm_q001 最适合作为正式展示分支。",
        "第三层结论：strict_count 需要先完成坏文件修复，再重新定义 q=0.01 严格分支并补画图。",
        "建议汇报顺序：pair 体系与输入来源 -> 四个批次结果对比 -> strict_tpm_q001 参数收紧结果 -> 代表性散点图与堆积图 -> strict_count 修复进展。",
    ],
    0.75,
    1.55,
    12.0,
    3.5,
    font=20,
)
add_section_label(slide, "Key message", 0.75, 5.55, 1.65)
add_bullets(
    slide,
    [
        "现在最稳的正式图和正式统计，优先从 strict_tpm_q001 出。",
        "count 线要等 strict_count 剩余 2 个坏文件补齐后再收口。",
    ],
    0.9,
    5.95,
    11.5,
    0.9,
    font=19,
)

prs.save(str(OUT))
print(OUT)
