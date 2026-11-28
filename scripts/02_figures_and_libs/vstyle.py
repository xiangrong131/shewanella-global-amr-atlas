# -*- coding: utf-8 -*-
"""
v11 共享样式。所有 v11 出图脚本只从这里取版式与颜色, 脚本里不许再写 hex 字面量(颜色走 _pal.py 的全包唯一调色板)。

规格来源(都核过, 不凭记忆):
  宽 170 mm · 图内文字最小 7 pt · 线宽 0.25–1 pt · 图+图注总高 <= 225 mm  ← GigaScience 作者须知(2026-09-28 审计核对, 见
  GigaScience_main_figure_audit_20260928/MAIN_FIGURE_AUDIT.md §5); 原七图 180 mm/5 pt 缩到 170 mm 后 4.72 pt, 95% 以上文字 <7 pt。
  用户规则 SCI_FIGURE_RULES: L0.1 图内文字 <=5 词/30 字符且单行; L0.3 孤立汇总点族级禁令(只许「淡带+饱和竖刻度」);
  面板字母必须挂在各自 axes 上(sV1 靠它把字母映射到 axes)。
字号: 7 pt 是**下限**。要放不下就少标, 不缩字(先砍尾巴并把省略数写进图内, 不是缩到 5 pt)。
"""
import os, sys

G = "${SHEWANELLA_DATA_DIR:-./data}"
W = G + "/v12_pipeline"
sys.path.insert(0, G)
from _pal import PAL, col, OTHER, NA, UNKNOWN, UNASSIG   # noqa: E402  全包唯一调色板

import matplotlib as mpl                                  # noqa: E402
mpl.use("Agg")
import matplotlib.pyplot as plt                           # noqa: E402
from matplotlib.patches import Rectangle                  # noqa: E402

W_MM = 170.0
FS = 7.0                    # 正文/刻度/图例最小字号
FS_LETTER = 9.0             # panel 字母(粗体)
mpl.rcParams.update({
    "font.family": "Arial", "font.size": FS, "axes.labelsize": FS, "axes.titlesize": FS,
    "xtick.labelsize": FS, "ytick.labelsize": FS, "legend.fontsize": FS,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2.0, "ytick.major.size": 2.0, "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
    "axes.labelpad": 1.5, "lines.linewidth": 0.6, "patch.linewidth": 0.3, "figure.dpi": 100, "savefig.dpi": 600,
})


def fig_mm(h_mm):
    """170 mm 宽、h_mm 高的画布。"""
    return plt.figure(figsize=(W_MM / 25.4, h_mm / 25.4))


def ax_mm(fig, x, y, w, h):
    """以毫米放轴: (x, y) 是**左上角**距画布左/上边, 与排版时的直觉一致。"""
    H = fig.get_size_inches()[1] * 25.4
    ax = fig.add_axes([x / W_MM, 1.0 - (y + h) / H, w / W_MM, h / H])
    ax._mm = (x, y, w, h)
    ax.patch.set_visible(False)            # 透明底: 全页图例层(zorder -1)上的图例/色条不会被后画的轴盖住
    return ax


def letter(ax, s, dx=-6.0, dy=1.5):
    """panel 字母: 挂在 axes 上(transAxes), 位置以 mm 偏移(dx<0 向左, dy>0 向上), 粗体 9 pt。"""
    x, y, w, h = ax._mm
    ax.text(dx / w, 1.0 + dy / h, s, transform=ax.transAxes, fontsize=FS_LETTER, fontweight="bold", ha="left", va="bottom")


def band_tick_h(ax, ypos, lo, hi, est, color, h=0.56, tick_h=0.82, alpha=0.40, lw=1.1, z=3):
    """L0.3 明文认可的替代字形(SCI_FIGURE_RULES L0.3): 淡色带(alpha≈0.40)= 区间或零模型范围, 饱和竖刻度 = 点估计。
    不画裸点、不画穿过点的线。range 为 0 时自然只剩一个刻度。"""
    ax.add_patch(Rectangle((lo, ypos - h / 2.0), max(hi - lo, 1e-9), h, fc=color, ec="none", alpha=alpha, zorder=z))
    ax.plot([est, est], [ypos - tick_h / 2.0, ypos + tick_h / 2.0], color=color, lw=lw, solid_capstyle="butt", zorder=z + 1)


def clean(ax, left=True, bottom=True):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_visible(left)
    ax.spines["bottom"].set_visible(bottom)


def save(fig, name, outdir=None):
    outdir = outdir or (W + "/04_figures")
    os.makedirs(outdir, exist_ok=True)
    p = os.path.join(outdir, name + ".pdf")
    fig.savefig(p)
    fig.savefig(os.path.join(outdir, name + ".png"), dpi=220)
    return p


def sp_color(species):
    """物种色: 有专属色走调色板, 否则 Other 灰(**绝不**落到 unassigned 色 —— 原 Fig7 就是这里错了 353 个基因组)。"""
    if species == "unassigned":
        return UNASSIG
    return PAL["species"].get(species, OTHER)


# ───────────────────────── 追加: 中性墨色 / 系统类型色 / 图例块 ─────────────────────────
INK = "#222222"        # 中性墨(线、轴、观测刻度)—— 不是类别色, 不进调色板
GREY = "#9aa5b1"       # 与 PAL["grey"]["Other"] 同值, 零模型淡带/参照元素用

# 系统类型 5 类: 只此一处定义, 全包复用(T4SS 三型走 mpf 变量, MOB 与 dCONJ 走 element 变量)
SYS_ORDER = ["MOB", "T4SS_typeF", "T4SS_typeT", "T4SS_typeG", "dCONJ_typeT"]
SYS_LABEL = {"MOB": "MOB only", "T4SS_typeF": "T4SS-F", "T4SS_typeT": "T4SS-T", "T4SS_typeG": "T4SS-G", "dCONJ_typeT": "dCONJ-T"}
SYS_COLOR = {"MOB": col("element", "IME"), "T4SS_typeF": col("mpf", "MPF-F"), "T4SS_typeT": col("mpf", "MPF-T"),
             "T4SS_typeG": col("mpf", "MPF-G"), "dCONJ_typeT": col("element", "dCONJ")}
COMP_COLOR = {"chromosome": col("replicon", "Chromosome"), "plasmid": col("replicon", "Plasmid")}
COMP_LABEL = {"chromosome": "Chromosome", "plasmid": "Plasmid"}


def legend_block(ax, x, y, title, items, ncol=1, col_w=24.0, row_h=3.1, sw=2.3, marker="s", tgap=1.05):
    """在一个以毫米为单位的 axes(xlim 0..w, ylim h..0)里画图例块: 粗体小标题 + 色块/标记 + 文字。条目文字 <=5 词, 7 pt。
    items = [(label, color)] 或 [(label, color, marker)]。返回块的底边 y(mm), 便于下一块接着排。"""
    ax.text(x, y, title, fontsize=FS, fontweight="bold", ha="left", va="top")
    y0 = y + row_h * tgap
    nrow = -(-len(items) // ncol)
    for k, it in enumerate(items):
        lab, c = it[0], it[1]
        mk = it[2] if len(it) > 2 else marker
        ec_ = it[3] if len(it) > 3 else None                 # v22: 可选第 4 项 = 色块描边色(白色块「未分型」用)
        cx, cy = x + (k // nrow) * col_w, y0 + (k % nrow) * row_h
        if mk == "s":
            ax.add_patch(Rectangle((cx, cy - sw / 2.0 + 0.2), sw, sw, fc=c, ec=(ec_ or "none"), lw=(0.3 if ec_ else 0.0), clip_on=False))
        else:
            ax.plot([cx + sw / 2.0], [cy + 0.2], marker=mk, ms=sw * 2.45, mfc=c, mec=INK, mew=0.3, ls="none", clip_on=False)
        ax.text(cx + sw + 1.0, cy + 0.2, lab, fontsize=FS, ha="left", va="center")
    return y0 + nrow * row_h


# ───────────────────────── 追加: v11 扩展调色板(药物类别) ─────────────────────────
import csv as _csv
INK2 = "#6b7785"       # 次级中性墨(第二组线/刻度), 不是类别色
_P11 = {}
for _r in _csv.DictReader(open(W + "/PALETTE_V12.tsv"), delimiter="\t"):
    _P11.setdefault(_r["variable"], {})[_r["level"]] = _r["hex"]
# ───────────────────────── v22: 物种色 / 座位等位色覆盖层(去掉红 / 绿) ─────────────────────────
# 全包唯一调色板在 G/fig/PALETTE.tsv(根目录, 不改); v12 在这里按 PALETTE_V12.tsv 的 species / classD 行覆盖同名同键的色值(键与键序不变, 只换 hex)。
# 判据与检查: 05_scripts/check_redesign22.py(四种视觉下同变量内两两 CIEDE2000; 旧色板必须判不过)。
for _v in ("species", "classD", "element"):                  # v23: element 只覆盖 ICE 一行(S8 a 的 ICE 底带 alpha 0.45 合成后是灰蓝, 被 FIG-GATE 记作灰)
    for _lv, _hx in _P11[_v].items():
        assert _lv in PAL[_v], (_v, _lv)
        PAL[_v][_lv] = _hx
UNASSIG = PAL["species"]["unassigned"]                      # sp_color 读本模块的 UNASSIG; 覆盖后要重取
CDS_COLOR = dict(_P11["cds"])                                # F3 c / S6 a 的基因色(一个 CDS 一个色)
DRUG_COLOR = dict(_P11["drug"])
DRUG_ORDER = ["BETA-LACTAM", "AMINOGLYCOSIDE", "QUINOLONE", "SULFONAMIDE", "TETRACYCLINE", "PHENICOL", "MACROLIDE", "Other drug classes"]
DRUG_LABEL = {"BETA-LACTAM": "Beta-lactam", "AMINOGLYCOSIDE": "Aminoglycoside", "QUINOLONE": "Quinolone", "SULFONAMIDE": "Sulfonamide",
              "TETRACYCLINE": "Tetracycline", "PHENICOL": "Phenicol", "MACROLIDE": "Macrolide", "Other drug classes": "Other classes"}


def drug_group(raw):
    """原始 drug_class 字符串 → 8 个显示组(MACROLIDE/STREPTOGRAMIN 并入 MACROLIDE, 其余并入 Other)。"""
    if raw in DRUG_COLOR:
        return raw
    if raw.startswith("MACROLIDE"):
        return "MACROLIDE"
    return "Other drug classes"


COUNT_COLOR = [_P11["count"]["bin%d" % i] for i in range(1, 6)]            # 国家计数 5 档序数蓝(0 = 白)
ASSEMBLY_ORDER = ["Complete Genome", "Chromosome", "Scaffold", "Contig"]
ASSEMBLY_COLOR = dict(_P11["assembly"])


COG_ORDER = ["Mobilome", "Replication/repair", "Transcription", "Secretion", "Defence", "Metabolism", "Other known", "Unknown"]
COG_COLOR = dict(_P11["cog"])
LOCUS_COLOR = dict(_P11["locus"])
CONTEXT_COLOR = dict(_P11["context"])


# ───────────────────────── COG 类别 → 8 个显示组(F3d / F4 / F5d 共用) ─────────────────────────
_METAB, _OTHERK = set("CEFGHIPQ"), set("DJMNOTWZABY")


def cog_group(letters):
    """多字母 COG 类别按优先级取一个: X 移动组 > L 复制/重组/修复 > K 转录 > U 分泌 > V 防御 > 代谢(C E F G H I P Q) > 其它已知 > 未知(S、无类别、无命中)。
    与 prep_f4.py 里的同名函数逐字母一致 —— 由 assert_cog_group_equals_f4 在各 prep 脚本里强制核对。"""
    if letters in (None, "", "-") or letters != letters:
        return "Unknown"
    L = set(letters)
    for key, g in (("X", "Mobilome"), ("L", "Replication/repair"), ("K", "Transcription"), ("U", "Secretion"), ("V", "Defence")):
        if key in L:
            return g
    if L & _METAB:
        return "Metabolism"
    if L & _OTHERK:
        return "Other known"
    return "Unknown"


def assert_cog_group_equals_f4(letter_strings):
    """取 prep_f4.py 里的 cog_group / METAB / OTHERK(AST 抽取, 不执行脚本其余部分), 在给定的全部字母串上逐一比对。"""
    import ast
    src = open(W + "/05_scripts/prep_f4.py", encoding="utf-8").read()

    def _names(a):
        out = []
        for t_ in a.targets:
            out += [e.id for e in (t_.elts if isinstance(t_, ast.Tuple) else [t_]) if isinstance(e, ast.Name)]
        return out

    keep = [n for n in ast.parse(src).body if (isinstance(n, ast.FunctionDef) and n.name == "cog_group") or (isinstance(n, ast.Assign) and set(_names(n)) & {"METAB", "OTHERK"})]
    assert len(keep) == 2, "没从 prep_f4.py 取到 cog_group 与 METAB/OTHERK 两段: %d" % len(keep)
    ns = {}
    exec(compile(ast.Module(body=keep, type_ignores=[]), "prep_f4_extract", "exec"), ns)
    letters = set(letter_strings) | {"", "-", "XL", "KL", "LV", "UK", "S", "E", "EG", None}
    diff = [x for x in letters if ns["cog_group"](x) != cog_group(x)]
    assert not diff, "cog_group 与 F4 不一致: %s" % diff[:5]
    return len(letters)


# 序列色阶(白灰 → 紫 → 深紫): F5 Dice 热图与 F1 国家×物种热图共用
from matplotlib.colors import LinearSegmentedColormap as _LSC
SEQ_CMAP = _LSC.from_list("seq_purple", [_P11["seq"]["lo"], _P11["seq"]["mid"], _P11["seq"]["hi"]])
OVL_CMAP = _LSC.from_list("ovl_blue", [_P11["ovl"]["lo"], _P11["ovl"]["mid"], _P11["ovl"]["hi"]])        # v23: 两两重叠 / 共现(Jaccard · 共享序列)的蓝色连续色阶; 紫色 SEQ 留给携带率 / 覆盖度

# v23: 统计量 / 同源带 / 计数条的色 —— 取代黑 / 石板灰(用户的 FIG-GATE 把它们记作灰阶; 规则: 计数 / 边栏条用调色板里的一个色相, 灰只给缺失 / 背景)
EFFECT_DARK, EFFECT_MID = _P11["effect"]["dark"], _P11["effect"]["mid"]        # band_tick_h 的颜色(淡带 = 同色 x alpha 0.40, 刻度 = 原色); MID = 同一套图式的第二组
COUNT_BAR = COUNT_COLOR[3]                                                      # 计数条 / 边栏条: count 序数蓝的第 4 档


def _hex_rgb(h_):
    return tuple(int(h_[i:i + 2], 16) / 255.0 for i in (1, 3, 5))


def tint(c_, a_):
    """颜色 c_(hex)在白底上按不透明度 a_ 合成后的 RGB 元组(给需要「同一色相的浅一档」又不想用 alpha 的填充用)。"""
    return tuple(a_ * x + (1.0 - a_) for x in _hex_rgb(c_))


_RIB_LO, _RIB_HI = _hex_rgb(_P11["ribbon"]["lo"]), _hex_rgb(_P11["ribbon"]["hi"])


def ribbon_rgb(pid, lo=80.0, hi=100.0):
    """同源带 / 对接带的颜色: identity lo→hi 线性对应 ribbon lo→hi(淡钢蓝单色相); 端点之外截断。图例色条用同一个函数。"""
    t = (min(max(float(pid), lo), hi) - lo) / (hi - lo)
    return tuple(a + (b - a) * t for a, b in zip(_RIB_LO, _RIB_HI))


# ───────────────────────── 形态出处声明(门 R: f_panel_ref_gate.py) ─────────────────────────
_DECL = []


def declare(element, form):
    """画完一个元素就在它的绘制代码旁声明一次(元素名, 形态名)。形态名须与 04_figures/PANEL_REFS.tsv 的 form 列逐字相同。
    write_stats(图号) 把它们写成 03_results/<图号>_stats.txt 里的 panel= 行; 门 R 据此逐元素核对「这个形态抄自哪张真图的哪个 panel」。"""
    assert "|" not in element + form and "\n" not in element + form, (element, form)
    assert element not in [e for e, _ in _DECL], "元素重复声明: %s" % element
    _DECL.append((element, form))


def write_stats(fig_id):
    p = W + "/03_results/%s_stats.txt" % fig_id
    with open(p, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("# %s 形态出处声明: 由 fig_%s.py 写出, 每个 vs.declare 紧跟在它所声明的元素的绘制代码之后; 门 R 读本文件\n" % (fig_id, fig_id.lower()))
        for e, f in _DECL:
            fh.write("panel=%s|%s\n" % (e, f))
    return p

# ───────────────────────── v12 追加: 分区 / 载体 / ICE 基因类别色 ─────────────────────────
PARTITION_COLOR = dict(_P11["partition"])         # PPanGGOLiN 三分区: persistent 最浅 · shell 琥珀 · cloud 暗酒红
PARTITION_ORDER = ["persistent", "shell", "cloud"]
VECTOR_COLOR = dict(_P11["vector"])               # 耐药岛载体 7 类(与 CONTEXT_COLOR 同义的三类复用其 hex)
VECTOR_ORDER = ["Plasmid IncC", "Plasmid other typed", "Plasmid untyped", "ICE/IME", "Integron", "IS-flanked", "No element"]
ICE_GENE_COLOR = dict(_P11["ice_gene"])           # ICE 基因图里松弛酶色(T4SS 用 _pal cargo Conjugation, 整合酶用 INK)

# ───────────────────────── v13 追加: 质粒宿主目(F6 a) ─────────────────────────
HOST_ORDER_COLOR = dict(_P11["host_order"])


# ───────────────────────── v22 追加: 座位基因图的按基因着色 + 按真实字宽排列的图例 ─────────────────────────
from matplotlib.textpath import TextPath as _TextPath
from matplotlib.font_manager import FontProperties as _FontProperties
_FPROP = _FontProperties(family="Arial")


def text_w(s_, size=None):
    """真实字宽(mm): TextPath 量, 不按字符数估(feedback_gene_label_layout_measure_text)"""
    return _TextPath((0, 0), s_, size=size or FS, prop=_FPROP).get_extents().width / 72.0 * 25.4


def locus_gene_color(g):
    """座位基因图里一个 CDS 一个颜色(genes.tsv 的一行): 焦点基因(OXA)墨色, 可动元件深青, 其余按基因名取 CDS_COLOR, 没有名字的 CDS 浅灰(NA)。"""
    if g["cls"] == "OXA":
        return INK
    if g["typ"] == "IS" or g["cls"] in ("MGE", "IS"):
        return CDS_COLOR["mobile element"]
    lab = g["label"]
    if lab.startswith("Alkaline phosphatase"):
        lab = "Alkaline phosphatase"
    return CDS_COLOR.get(lab, NA)


def legend_cols(ax, x, y, title, cols, sw=2.3, gap=1.0, pad=3.4, row_h=3.0, tgap=1.25):
    """按每列最长标签的真实宽度排列的图例(色块 + 名字); cols = [[(标签, 颜色), ...], ...]; 返回(底边 y, 右端 x)"""
    ax.text(x, y, title, fontsize=FS, fontweight="bold", ha="left", va="top")
    y0, cx = y + row_h * tgap, x
    for items in cols:
        for r_, (lab, c_) in enumerate(items):
            cy = y0 + r_ * row_h
            ax.add_patch(Rectangle((cx, cy - sw / 2.0 + 0.2), sw, sw, fc=c_, ec="none", clip_on=False))
            ax.text(cx + sw + gap, cy + 0.2, lab, fontsize=FS, ha="left", va="center")
        cx += sw + gap + max(text_w(l_) for l_, _ in items) + pad
    return y0 + max(len(i_) for i_ in cols) * row_h, cx - pad


# 座位基因图的基因图例(F3 c 与 S6 a 共用): 骨架 6 个 · OXA · 碱性磷酸酶 · 货舱 5 个 · 可动元件 · 其它 CDS; 每列两行
LOCUS_GENE_LEGEND = [[("gshB", "gshB"), ("rsmE", "rsmE")], [("endA", "endA"), ("sprT", "sprT")], [("pcp", "pcp"), ("OXA", None)],
                     [("regulator", "regulator"), ("Alk. phosphatase", "Alkaline phosphatase")], [("Fis regulator", "Fis regulator"), ("Adhesin", "adhesin")],
                     [("C39 peptidase", "C39 peptidase"), ("Curlin-associated", "curlin-assoc.")], [("Transporter", "transporter"), ("Mobile element", "mobile element")], [("accADCB", "accADCB"), ("Other CDS", "NA")]]


def locus_gene_legend_cols():
    out = []
    for col_ in LOCUS_GENE_LEGEND:
        items = []
        for lab, key in col_:
            c_ = INK if key is None else (NA if key == "NA" else CDS_COLOR[key])
            items.append((lab, c_))
        out.append(items)
    return out


# ───────────────────────── v25 追加: F4 b 来源方格(单色相, 来源由列位置编码)· F4 c 质粒骨架模块三色 ─────────────────────────
SOURCE_COLOR = _P11["source"]["present"]
ORIGIN_COLOR = dict(_P11["origin"])                 # v26 F4 c: Other genera · Shewanella only · No match(hex 复用 host_order 的 Enterobacterales / Shewanella / Unclassified; v25 的骨架三色撤掉)
