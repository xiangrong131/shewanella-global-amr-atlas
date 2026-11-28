#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
F2 (v17; v20 b 右侧加一列「树上状态改变数 / 随机」) · 耐药组的两层结构: 固有层(D 类酶 · qnrA)随宿主谱系, 获得性层零散成簇, 且集中在少数 BioProject。
a  192 个完整基因组的宿主树 + 对齐色条(物种 · D 类酶谱系 · 座位等位 · 六个耐药性状 · 获得性药物类别数)         ← 40813371 Fig. 3 a(版式)+ 39658567 Fig. 5 a(标尺)
b  决定子 × 物种组方格热表(1,319 个 PASS 基因组): 格色 = 该物种组基因组中携带该决定子的百分比(紫色连续色阶, 0 为浅灰), 格内印百分比('<1' = 有携带但舍入为 0),
   行首药物类色带, 右侧与底部印基因组 / 采样单元合计          ← 40382325 Fig. 3 D(连续值热表)+ 40108131 Fig. 2 b(格内数字)+ 40312516 Fig. 4 b(合计)+ 41183222 Fig. 3 h(药物类色带)
c  获得性决定子两两共现矩阵(v23 取代原来的 BioProject 排名条): 23 个获得性决定子, 下三角, 格 = 两个决定子的携带单元(BioProject × 物种)的 Jaccard 指数, 决定子名写在对角线右侧, 按共现聚类排序
   ← 36008617 Fig. 3 a(变异 × 变异的 LD 热矩阵: 单位 = 位点对)· 36759752 Fig. 4 b(只画下三角的两两热矩阵)
INPUT : 03_results/f2/{tree_nodes,tips,cooccur,cooccur_order}.tsv · 03_results/f1r/{traits,genomes,bubble_rows,bubble_cells,stats}.tsv|json · 03_results/f3locus/sv/sv_windows.tsv · 03_results/f_gains/gains.tsv(v20)
OUTPUT: 04_figures/F2.pdf|png(DEV13=1 时写到 _dev13/)
三个面板两个分母: a = 192 个完整基因组; b、c = 1,319 个 PASS 基因组(b 的格色用基因组百分比, 右侧 / 底部印基因组数; c 的单位是采样单元 = BioProject × 物种, 单位数与基因组数并列在图注 / 台账)。
v23(用户: 『去除主图多余的文字』『2c 不好, 不讲 BioProject』): b 不再印『Units』行 / 列, 去掉 Host species 图例(b 的列头色片已是物种色键), c 换成共现矩阵。
"""
import collections, csv, json, math, os
import numpy as np
from matplotlib.patches import Rectangle, Circle
import vstyle as vs
from vstyle import INK, INK2, GREY, NA, PAL, col, OTHER, UNASSIG, UNKNOWN, ax_mm, letter, legend_block, sp_color, DRUG_COLOR, DRUG_LABEL, SEQ_CMAP, OVL_CMAP

DEV = os.environ.get("DEV13") == "1"
PROJ, PW = vs.W, vs.W_MM
R2, RR = PROJ + "/03_results/f2", PROJ + "/03_results/f1r"
H_MM = 187.0


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


nodes, tips = tsv(R2 + "/tree_nodes.tsv"), tsv(R2 + "/tips.tsv")
traits = {r["accession"]: r for r in tsv(RR + "/traits.tsv")}
brows, bcells, gen = tsv(RR + "/bubble_rows.tsv"), tsv(RR + "/bubble_cells.tsv"), tsv(RR + "/genomes.tsv")
st = json.load(open(RR + "/stats.json"))
gains = {r["trait"]: r for r in tsv(PROJ + "/03_results/f_gains/gains.tsv") if r["level"] == "unit"}      # v20: 单元级树(558 个采样单元)上每行的最少状态改变数 vs 保持携带者个数的标签置换
assert set(gains) == {r["key"] for r in brows} and len(gains) == 28, sorted(set(gains) ^ {r["key"] for r in brows})
for r_ in brows:                                                                                         # 与 b 右侧「Units」列同一把尺子: 携带者 tip 数 == 携带的采样单元数
    assert int(gains[r_["key"]]["n_carrier_tips"]) == int(r_["n_units"]), (r_["key"], gains[r_["key"]]["n_carrier_tips"], r_["n_units"])
groups, NICHES = st["groups"], st["niche_order"]
allele = {r["accession"]: r["allele"] for r in tsv(PROJ + "/03_results/f3locus/sv/sv_windows.tsv")}
for t in tips:
    t["allele"] = allele.get(t["accession"], "No call")
    t.update({k: traits[t["accession"]][k] for k in ("qnrA", "NDM", "mcr", "floR", "sul1", "tetA", "bin")})
fig = vs.fig_mm(H_MM)
BINC = [("0", SEQ_CMAP(0.0), "0 classes"), ("1-2", SEQ_CMAP(0.55), "1–2 classes"), ("3+", SEQ_CMAP(1.0), "≥3 classes")]
BINCOL = {k: c for k, c, _ in BINC}
EPI = {"unassigned": "unassigned", "Other species": "other species"}
epi = lambda g: EPI.get(g, g.replace("Shewanella ", ""))

# ═════════════════════ a: 宿主树 + 色条 ═════════════════════
TX, TY, TW, TH = 5.0, 28.0, 28.0, 119.0
axt = ax_mm(fig, TX, TY, TW, TH)
nid = {n["node"]: n for n in nodes}
kids = collections.defaultdict(list)
for n in nodes:
    if n["parent"] != n["node"]:
        kids[n["parent"]].append(n)
xmax = max(float(n["x"]) for n in nodes)
for n in nodes:
    if n["parent"] == n["node"]:
        continue
    p = nid[n["parent"]]
    axt.plot([float(p["x"]), float(n["x"])], [float(n["y"])] * 2, color=INK, lw=0.3, solid_capstyle="butt")
for pnode, ch in kids.items():
    p = nid[pnode]
    ys = [float(c["y"]) for c in ch]
    axt.plot([float(p["x"])] * 2, [min(ys), max(ys)], color=INK, lw=0.3, solid_capstyle="butt")
NT = len(tips)
axt.set_xlim(0, xmax * 1.01)
axt.set_ylim(NT + 0.5, 0.5)
axt.axis("off")
sb = 0.1
axt.plot([0, sb], [NT + 5.0, NT + 5.0], color=INK, lw=0.8, clip_on=False, solid_capstyle="butt")
axt.text(sb / 2.0, NT + 6.5, "0.1", ha="center", va="top", fontsize=vs.FS, clip_on=False)
vs.declare("a_scale", "single branch-length scale bar")
CLD = {"OXA-55": col("classD", "OXA-55fam"), "OXA-48": col("classD", "OXA-48fam"), "OXA-548": col("classD", "OXA-548fam"),
       "Other class D": OTHER, "Multiple": INK2, "No call": NA}
ALC = {"OXA": INK, "OXA+adhesin": INK, "adhesin": vs.LOCUS_COLOR["alt cargo"], "empty": col("grey", "Unknown"), "other": INK2, "No call": NA}
TRAITS = [("qnrA", "qnrA", DRUG_COLOR["QUINOLONE"]), ("NDM", "blaNDM-1", DRUG_COLOR["BETA-LACTAM"]), ("mcr", "mcr-4/-4.3", DRUG_COLOR["Other drug classes"]),
          ("floR", "floR", DRUG_COLOR["PHENICOL"]), ("sul1", "sul1", DRUG_COLOR["SULFONAMIDE"]), ("tetA", "tet(A)", DRUG_COLOR["TETRACYCLINE"])]
CW, CG = 2.7, 0.55
cx = TX + TW + 2.0
specs = [("Species", lambda t: sp_color(t["group"]) if t["group"] != "Other species" else OTHER), ("Class D", lambda t: CLD[t["classD"]]), ("Locus allele", lambda t: ALC[t["allele"]])]
axes_cols = []
for head, f in specs:
    ax = ax_mm(fig, cx, TY, CW, TH)
    ax.set_xlim(0, 1); ax.set_ylim(NT + 0.5, 0.5); ax.axis("off")
    for t in tips:
        ax.add_patch(Rectangle((0, float(t["y"]) - 0.5), 1, 1.0, fc=f(t), ec="none", lw=0))
    axes_cols.append((ax, head))
    cx += CW + CG
cx += 1.0
for key, head, c in TRAITS:
    ax = ax_mm(fig, cx, TY, CW, TH)
    ax.set_xlim(0, 1); ax.set_ylim(NT + 0.5, 0.5); ax.axis("off")
    ax.add_patch(Rectangle((0, 0.5), 1, NT, fc=NA, ec="none", lw=0, zorder=0))
    for t in tips:
        if t[key] == "1":
            ax.add_patch(Rectangle((0, float(t["y"]) - 0.5), 1, 1.0, fc=c, ec="none", lw=0, zorder=2))
    axes_cols.append((ax, head))
    cx += CW + CG
cx += 1.0
ax = ax_mm(fig, cx, TY, CW, TH)                       # 获得性药物类别数: 三档(与 c、F6 a 同一把标尺)
ax.set_xlim(0, 1); ax.set_ylim(NT + 0.5, 0.5); ax.axis("off")
for t in tips:
    ax.add_patch(Rectangle((0, float(t["y"]) - 0.5), 1, 1.0, fc=BINCOL[t["bin"]], ec="none", lw=0))
axes_cols.append((ax, "Acquired classes"))
cx += CW
for ax, head in axes_cols:
    ax.text(0.5, 1.004, head, rotation=90, ha="center", va="bottom", fontsize=vs.FS, transform=ax.transAxes, clip_on=False)
axt._mm = (TX, TY, TW, TH)
letter(axt, "a", dx=-5.0, dy=TY - 5.0)
vs.declare("a", "rectangular host tree with colour strips and binary trait tiles")
vs.declare("a_enc", "tile fill = trait colour when present, neutral grey when absent")
HERO_R = cx

# ═════════════════════ b: 决定子 × 物种组 携带率热图(v17: 原气泡矩阵改成方格热图 + 格内数字 + 右侧两列计数; 与 F1 b 同一套行列语法) ═════════════════════
NG, NR = len(groups), len(brows)
X0B, CWB, BY0, PYB = 97.0, 4.4, 28.0, 3.0           # v20: 格宽 5.4 → 4.4 mm, 腾出右侧一列「状态改变数」的位置
CWB_C = 5.4                                             # c 的横条轴仍按原宽(与 b 的格宽脱钩)
LAB_R = 95.2                                           # 行名右缘
MAT_R = X0B + CWB * NG                                 # b 热表的右缘
WALL_R = X0B + CWB_C * NG                               # c 轴的右缘 / 右侧计数列的参照(v19 以前与 b 的右缘相同)
RP_X0 = MAT_R + 2.2                                     # 「状态改变数」带 + 刻度列
RP_W = WALL_R - RP_X0
RXN = WALL_R + 5.6                                     # 右侧一列计数的右缘(基因组数; v23: 不再印采样单元数)
axb = ax_mm(fig, X0B, BY0, CWB * NG, PYB * NR)
axb.set_xlim(0, NG)
axb.set_ylim(NR, 0)
axb.axis("off")
cell = {(int(r["row"]), r["group"]): r for r in bcells}
LIFT = 0.12


def heat_v(p):
    """携带率 p(0–1)→ 序列色阶位置: 有携带者的格从 LIFT 起(和「0」格的浅灰分得开), 线性到 1。"""
    return LIFT + (1.0 - LIFT) * p


for i in range(NR):
    for j, g in enumerate(groups):
        c = cell[(i, g)]
        n, p = int(c["n_carriers"]), float(c["genome_prev"])
        axb.add_patch(Rectangle((j, i), 1, 1, fc=SEQ_CMAP(heat_v(p)) if n > 0 else SEQ_CMAP(0.0), ec="white", lw=0.4, zorder=2))
        if n > 0:
            pct = int(round(100.0 * p))
            axb.text(j + 0.5, i + 0.56, "<1" if pct == 0 else str(pct), fontsize=vs.FS, ha="center", va="center", color="white" if heat_v(p) > 0.6 else INK, zorder=3)
vs.declare("b_cells", "square heat matrix: determinant by species group")
vs.declare("b_enc", "cell fill = percentage of the group's genomes on a sequential scale, zero cells pale grey")
vs.declare("b_values", "percentage printed in each heat cell")
axb._mm = (X0B, BY0, CWB * NG, PYB * NR)
letter(axb, "b", dx=-X0B + 72.5, dy=BY0 - 5.0)

# 覆盖全页的叠加层: 行名 · 药物类色带 · 每行两列计数 · 物种色片与物种名 · 每组分母(页面毫米坐标)
axo = ax_mm(fig, 0, 0, PW, H_MM)
axo.set_xlim(0, PW)
axo.set_ylim(H_MM, 0)
axo.axis("off")
axo.set_zorder(-1)
for j, g in enumerate(groups):
    xc_ = X0B + (j + 0.5) * CWB
    axo.add_patch(Rectangle((xc_ - CWB / 2.0 + 0.5, BY0 - 2.7), CWB - 1.0, 2.0, fc=(OTHER if g == "Other species" else sp_color(g)), ec="none", clip_on=False))
    axo.text(xc_, BY0 - 3.4, epi(g), rotation=90, ha="center", va="bottom", fontsize=vs.FS, style="italic" if g not in EPI else "normal")
    c0 = next(c for c in bcells if c["group"] == g)
    axo.text(xc_, BY0 + PYB * NR + 0.5, c0["n_genomes"], ha="center", va="top", fontsize=vs.FS, color=INK2)
axo.text(X0B - 0.8, BY0 + PYB * NR + 0.5, "Genomes", ha="right", va="top", fontsize=vs.FS, color=INK2)
vs.declare("b_counts", "totals printed beside the heat matrix")
y_of = lambda i: BY0 + (i + 0.5) * PYB
run_start = 0
for i in range(NR + 1):
    cur = (brows[i]["kind"], brows[i]["drug"]) if i < NR else None
    prev = (brows[i - 1]["kind"], brows[i - 1]["drug"]) if i > 0 else None
    if i == NR or (i > 0 and cur != prev):
        y0, y1 = BY0 + run_start * PYB + 0.25, BY0 + i * PYB - 0.25
        axo.add_patch(Rectangle((74.4, y0), 1.2, y1 - y0, fc=DRUG_COLOR[brows[run_start]["drug"]], ec="none"))
        run_start = i
vs.declare("b_ribbon", "drug-class colour ribbon beside the row names")
for i, r in enumerate(brows):
    gene_like = not r["display"].startswith("OXA-")
    axo.text(LAB_R, y_of(i), r["display"], ha="right", va="center", fontsize=vs.FS, style="italic" if gene_like else "normal")
    axo.text(RXN, y_of(i), r["n_genomes"], ha="right", va="center", fontsize=vs.FS, color=INK2)
n_int = sum(1 for r in brows if r["kind"] == "intrinsic")
for lab, ra, rb in (("Intrinsic", 0, n_int), ("Acquired", n_int, NR)):
    axo.text(72.0, BY0 + (ra + rb) / 2.0 * PYB, lab, rotation=90, ha="center", va="center", fontsize=vs.FS)
axo.plot([73.4, RXN + 0.2], [BY0 + n_int * PYB] * 2, color=INK, lw=0.4)
for x_, h_ in ((RXN, "Genomes"),):
    axo.text(x_ - 0.2, BY0 - 1.0, h_, rotation=90, ha="right", va="bottom", fontsize=vs.FS, color=INK2)

# v20 · b 右侧加一列「树上状态改变数 / 随机」: 同一行的性状在 558 个采样单元的树上最少要换几次状态, 除以保持携带者个数的标签置换均值(9,999 次);
#   淡带 = 置换的 2.5–97.5% 范围(除以均值), 竖刻度 = 观测; 虚竖线 = 1(与随机排布无异)。内源行的刻度贴近 0(跟着谱系走), 获得性行落在 0.6–1.0(零散)。
axr = ax_mm(fig, RP_X0, BY0, RP_W, PYB * NR)
RMAX = 1.12
axr.set_xlim(0, RMAX)
axr.set_ylim(NR, 0)
for s_ in ("top", "right", "left"):
    axr.spines[s_].set_visible(False)
axr.spines["bottom"].set_linewidth(0.4)
axr.set_yticks([])
axr.set_xticks([0, 0.5, 1])
axr.set_xticklabels(["0", "", "1"])
axr.tick_params(axis="x", length=1.4, pad=0.8, width=0.4)
axr.axvline(1.0, color=INK, lw=0.4, alpha=0.55, zorder=1)
n_changes_drawn = 0
for i, r in enumerate(brows):
    g_ = gains[r["key"]]
    nm_ = float(g_["null_mean"])
    assert nm_ > 0
    vs.band_tick_h(axr, i + 0.5, float(g_["null_lo"]) / nm_, float(g_["null_hi"]) / nm_, float(g_["obs_changes"]) / nm_, vs.EFFECT_DARK, h=1.7 / PYB, tick_h=2.5 / PYB, alpha=0.40, lw=1.1)
    n_changes_drawn += 1
assert n_changes_drawn == NR
axr._mm = (RP_X0, BY0, RP_W, PYB * NR)
axo.text(RP_X0 + RP_W / 2.0 + 1.0, BY0 - 1.0, "Changes vs random", rotation=90, ha="center", va="bottom", fontsize=vs.FS, color=INK2)
vs.declare("b_changes", "pale band = permutation range, tick = observed state changes on the tree, divided by the permutation mean, one row per determinant")

# ═════════════════════ c: 获得性决定子两两共现矩阵(下三角, 名字写在对角线右侧) ═════════════════════
co_ord = tsv(R2 + "/cooccur_order.tsv")
co = {}
for r in tsv(R2 + "/cooccur.tsv"):
    co[(r["a"], r["b"])] = co[(r["b"], r["a"])] = float(r["jaccard_units"])
CK = [r["key"] for r in co_ord]
NC = len(CK)
assert NC == 23 and set(CK) == {r["key"] for r in brows if r["kind"] == "acquired"}, "c 的 23 个决定子必须就是 b 里的获得性行"
CS = 2.55                                              # 格边长(mm): 对角线上的名字 7 pt, 行距 2.55 mm
C_X0 = 77.0
CY0 = BY0 + PYB * NR + 10.0
axc = ax_mm(fig, C_X0, CY0, CS * NC, CS * NC)
axc.set_xlim(0, NC)
axc.set_ylim(NC, 0)
axc.axis("off")
n_cells = 0
for i in range(NC):
    for j in range(i + 1):
        if i == j:
            axc.add_patch(Rectangle((j, i), 1, 1, fc=OVL_CMAP(1.0), ec="white", lw=0.3, zorder=2))
            continue
        v = co[(CK[i], CK[j])]
        axc.add_patch(Rectangle((j, i), 1, 1, fc=OVL_CMAP(v), ec="white", lw=0.3, zorder=2))
        n_cells += 1
assert n_cells == NC * (NC - 1) // 2 == 253
for i, r in enumerate(co_ord):
    nm = r["display"]
    axo.text(C_X0 + (i + 1) * CS + 0.9, CY0 + (i + 0.5) * CS, nm, ha="left", va="center", fontsize=vs.FS, style="italic" if not nm.startswith("OXA-") else "normal")
vs.declare("c", "lower-triangle pairwise co-occurrence matrix of determinants, names on the diagonal")
vs.declare("c_enc", "cell fill = Jaccard index of the sampling units that carry both determinants on a linear sequential blue scale, zero cells pale grey")
axc._mm = (C_X0, CY0, CS * NC, CS * NC)
letter(axc, "c", dx=-C_X0 + 72.5, dy=-3.5)
# c 的色标: 「0」格(浅灰)+ 有共现的格(渐变 → 1), 放在三角右上方的空白处
KX, KY = C_X0 + CS * NC * 0.60, CY0 + 2.0
axo.text(KX, KY, "Co-occurrence", fontsize=vs.FS, fontweight="bold", ha="left", va="top")
for k in range(40):
    axo.add_patch(Rectangle((KX + k * 0.5, KY + 4.4), 0.55, 2.2, fc=OVL_CMAP(k / 39.0), ec="none"))
axo.text(KX, KY + 8.6, "0", ha="left", va="center", fontsize=vs.FS)
axo.text(KX + 20.0, KY + 8.6, "1", ha="right", va="center", fontsize=vs.FS)
vs.declare("c_legend", "continuous colour bar from zero to one")
WALL_B = CY0 + CS * NC

# ═════════════════════ 图例 ═════════════════════
# b 的色标: 「0」格(浅灰)+ 有携带者的格(渐变, 1 → 100)放在 b 左上空白处
CBX, CBY = 74.0, 9.0
axo.text(CBX, CBY, "Carriers (%)", fontsize=vs.FS, fontweight="bold", ha="left", va="top")
axo.add_patch(Rectangle((CBX, CBY + 4.4), 2.6, 2.2, fc=SEQ_CMAP(0.0), ec="none"))
axo.text(CBX + 1.3, CBY + 8.6, "0", ha="center", va="center", fontsize=vs.FS)
for k in range(40):
    axo.add_patch(Rectangle((CBX + 4.6 + k * 0.5, CBY + 4.4), 0.55, 2.2, fc=SEQ_CMAP(heat_v(k / 39.0)), ec="none"))
axo.text(CBX + 4.6, CBY + 8.6, "1", ha="left", va="center", fontsize=vs.FS)
axo.text(CBX + 4.6 + 20.0, CBY + 8.6, "100", ha="right", va="center", fontsize=vs.FS)
vs.declare("b_legend", "colour bar with a separate zero swatch")
LYL = TY + TH + 12.0                                   # 左半(a 之下)
legend_block(axo, 5.0, LYL, "Class D group", [("OXA-55", CLD["OXA-55"]), ("OXA-48", CLD["OXA-48"]), ("OXA-548", CLD["OXA-548"]), ("Other class D", CLD["Other class D"]), ("Multiple groups", CLD["Multiple"]), ("No call", CLD["No call"])], ncol=3, col_w=22.0, row_h=3.0, tgap=1.25)
legend_block(axo, 5.0, LYL + 11.0, "Locus allele", [("OXA", ALC["OXA"]), ("Adhesin cluster", ALC["adhesin"]), ("Empty site", ALC["empty"]), ("Other / no call", ALC["other"])], ncol=2, col_w=30.0, row_h=3.0, tgap=1.25)
legend_block(axo, 5.0, LYL + 22.0, "Acquired classes (a)", [(lab, c) for _, c, lab in BINC], ncol=3, col_w=22.0, row_h=3.0, tgap=1.25)

legend_block(axo, 7.0, 0.8, "Drug class (a, b)", [(DRUG_LABEL[d_], DRUG_COLOR[d_]) for d_ in vs.DRUG_ORDER], ncol=1, col_w=30.0, row_h=2.75, tgap=1.2)   # 色条与 b 的行首色带共用的药物类色键
out = vs.save(fig, "F2" if not DEV else "F2dev", outdir=None if not DEV else PROJ + "/_dev13")
if not DEV:
    vs.write_stats("F2")
print("saved", out, "hero 右缘 %.1f mm; b x %.1f..%.1f mm, c 底 %.1f mm, 左图例底 %.1f mm (页高 %.1f)" % (HERO_R, X0B, WALL_R, WALL_B, LYL + 22.0 + 3.75 + 1.8, H_MM))
assert WALL_B <= H_MM - 2.0 and LYL + 22.0 + 3.75 + 1.8 <= H_MM            # v23: 左图例底 = 末行文字底(量过 PDF: 186.1 mm)+ 留白; 原估计多留 1.2 mm
