#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
S7 · 可动系统相关区域: 目录与蛋白共享(v30 合并: 原 S2 的 a + 原 S3 的 a、c → 现 a、b、c; 原 S2 的 b、c 与原 S3 的 b、d 删去, 它们的数字留在图注里)。
hero = a: 99 个区域的逐行轨道图(行 = 区域 = 分析单元); b: 99 × 99 Dice 热图(蛋白级共享); c: 同复制子类型内外共享的差(观测对条件零模型)。
INPUT : 03_results/f4/*(prep_f4.py)· 03_results/f5/*(prep_f5.py)· v10 evidence/mobile/all99/matrix_dice.tsv
OUTPUT: 04_figures/S7.pdf|png

形态出处(开过图; 登记见 PANEL_REFS.tsv; 元素名随合并改了字母, 形态与出处不变):
  a 逐行对齐的轨道栈: 复制子类别带 + 长度条(从 0 起) + ΔGC 发散条(两态填色)+ 行内 COG 构成 100% 堆叠, 左侧按系统类型分块括号   ← 36864029 Fig. 4 a(发散条 + 类别带; 不抄黑底矩阵与点列)+ 39915809 Fig.
  b 热图 + 顶部树 + 左类别条, 多数格浅色                                                      ← 41507221 Fig. 2 a
  c 观测对条件零模型: 淡带(零模型 95% 范围)+ 饱和竖刻度(观测)                                   ← SCI_FIGURE_RULES L0.3 明文替代字形(source=rule)
"""
import collections, csv, json
import numpy as np
from scipy.cluster.hierarchy import linkage, dendrogram, optimal_leaf_ordering
from scipy.spatial.distance import squareform
from matplotlib.patches import Rectangle
import vstyle as vs
from vstyle import INK, INK2, GREY, NA, SYS_ORDER, SYS_LABEL, SYS_COLOR, COMP_COLOR, COMP_LABEL, COG_ORDER, COG_COLOR, ax_mm, letter, band_tick_h, legend_block, sp_color, OTHER

PROJ, PW = vs.W, vs.W_MM
R4 = PROJ + "/03_results/f4"
R5 = PROJ + "/03_results/f5"
V = vs.G + "/GigaScience_revision_v10_20260930/evidence/mobile/all99"
H_MM = 171.0


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


rows = tsv(R4 + "/atlas_rows.tsv")
cogr = {r["element"]: r for r in tsv(R4 + "/atlas_cog.tsv")}
NR = len(rows)
fig = vs.fig_mm(H_MM)

# ───────── a: 区域图谱(原 S2 a; 三条轨缩窄, 右边让给 b / c) ─────────
AY = 9.0
RH, GAPG = 1.12, 3.9
ypos, y, prev = [], 0.0, None
grp_span = collections.OrderedDict()
for i, r in enumerate(rows):
    if prev is not None and r["model"] != prev:
        y += GAPG
    ypos.append(y)
    grp_span.setdefault(r["model"], [y, y])[1] = y + RH
    y += RH
    prev = r["model"]
AH = y
X_COMP, W_COMP = 11.0, 2.2
X_LEN, W_LEN = 15.5, 21.0
X_GC, W_GC = 40.0, 22.0
X_COG, W_COG = 66.0, 30.0


def lane(x, w):
    ax = ax_mm(fig, x, AY, w, AH)
    ax.set_ylim(AH, 0)
    ax.patch.set_visible(False)         # 透明底: 组名文字挂在最左一条轨上, 会越过它自己的宽度, 不能被后画的轨盖住
    return ax


axc_ = lane(X_COMP, W_COMP)
axc_.set_xlim(0, 1)
for i, r in enumerate(rows):
    axc_.add_patch(Rectangle((0, ypos[i]), 1, RH * 0.92, fc=COMP_COLOR[r["location"]], ec="none", lw=0))
axc_.axis("off")
axl = lane(X_LEN, W_LEN)
for i, r in enumerate(rows):
    axl.add_patch(Rectangle((0, ypos[i]), int(r["bound_bp"]) / 1000.0, RH * 0.92, fc=vs.COUNT_BAR, ec="none", lw=0))
axl.set_xlim(0, 130)
axl.set_yticks([])
axl.set_xticks([0, 50, 100])
vs.clean(axl, left=False)
axl.set_xlabel("Length (kb)", labelpad=1.0)
axg = lane(X_GC, W_GC)
for i, r in enumerate(rows):
    d = float(r["gc_delta_pp"])
    axg.add_patch(Rectangle((min(0, d), ypos[i]), abs(d), RH * 0.92, fc=vs.EFFECT_DARK if r["gc_flag"] != "within" else vs.tint(vs.EFFECT_MID, 0.45), ec="none", lw=0))
axg.axvline(0, color=INK, lw=0.4, zorder=3)
axg.set_xlim(-15, 12)
axg.set_yticks([])
axg.set_xticks([-10, 0, 10])
vs.clean(axg, left=False)
axg.set_xlabel("ΔGC (pp)", labelpad=1.0)
axo = lane(X_COG, W_COG)
for i, r in enumerate(rows):
    left = 0.0
    c = cogr[r["element"]]
    for g in COG_ORDER:
        w = float(c[g])
        if w > 0:
            axo.add_patch(Rectangle((left, ypos[i]), w, RH * 0.92, fc=COG_COLOR[g], ec="none", lw=0))
        left += w
axo.set_xlim(0, 1)
axo.set_yticks([])
axo.set_xticks([0, 0.5, 1])
axo.set_xticklabels(["0", "50", "100"])
vs.clean(axo, left=False)
axo.set_xlabel("CDS (%)", labelpad=1.0)
prev_end_ = -1e9
for m, (a_, b_) in grp_span.items():
    axc_.plot([-1.6, -1.6], [a_ + 0.2, b_ - 0.2], color=INK, lw=0.6, clip_on=False, solid_capstyle="butt")
    L_ = vs.text_w(SYS_LABEL[m], vs.FS)
    st_ = max((a_ + b_) / 2.0 - L_ / 2.0, prev_end_ + 1.0)                        # 居中; 小块的名字比块还长, 与上一个名字相撞就顺延到它下方
    axc_.text(-2.7, st_, SYS_LABEL[m], rotation=90, ha="center", va="top", fontsize=vs.FS, clip_on=False)
    prev_end_ = st_ + L_
assert prev_end_ <= AH + 12.0, "块名排出了面板"
axc_._mm = (X_COMP, AY, W_COMP, AH)
letter(axc_, "a", dx=-11.0, dy=5.5)
vs.declare("a", "row-aligned track stack, one row per region")
vs.declare("a_lane", "thin category lane aligned to the rows")
vs.declare("a_len", "length bars from zero")
vs.declare("a_dgc", "diverging bar from zero for the GC offset")
vs.declare("a_dgc_enc", "two-state fill: outside the null range dark, within pale")
vs.declare("a_group", "system-type blocks with bracket and rotated name")
vs.declare("a_cog", "per-row 100% stacked COG composition")
vs.declare("a_cog_enc", "COG group colours, unknown drawn light grey")

# ───────── b: Dice 热图(原 S3 a; 缩到右栏) ─────────
order = tsv(R5 + "/order.tsv")
st = json.load(open(R5 + "/F5_stats.json"))
nulls = tsv(R5 + "/null_rows.tsv")
with open(V + "/matrix_dice.tsv", encoding="utf-8") as fh:
    rd = list(csv.reader(fh, delimiter="\t"))
lab = rd[0][1:]
M0 = np.array([[float(x) for x in r[1:]] for r in rd[1:]])
idx = {e: i for i, e in enumerate(lab)}
ordr = [idx[r["element"]] for r in order]
M = M0[np.ix_(ordr, ordr)]
n = len(order)
assert n == 99 == NR
D = 1.0 - M0
np.fill_diagonal(D, 0.0)
Z = optimal_leaf_ordering(linkage(squareform(D, checks=False), "average"), squareform(D, checks=False))
dd = dendrogram(Z, no_plot=True)
assert [lab[i] for i in dd["leaves"]] == [r["element"] for r in order], "叶序与 order.tsv 不一致"
HX, HY, HS = 114.0, 21.0, 54.0
axh = ax_mm(fig, HX, HY, HS, HS)
cmap = vs.SEQ_CMAP                       # 白灰 → 紫 → 深紫, 见 PALETTE_V12.tsv 的 seq
axh.pcolormesh(np.arange(n + 1), np.arange(n + 1), M, cmap=cmap, vmin=0, vmax=1, shading="flat", antialiased=False, linewidth=0, rasterized=False)
axh.set_xlim(0, n)
axh.set_ylim(n, 0)
axh.set_xticks([])
axh.set_yticks([])
for s in axh.spines.values():
    s.set_linewidth(0.4)
axd = ax_mm(fig, HX, 9.0, HS, 10.0)
for ic, dc in zip(dd["icoord"], dd["dcoord"]):
    axd.plot([(v - 5.0) / 10.0 + 0.5 for v in ic], dc, color=INK, lw=0.4, solid_capstyle="butt")
axd.set_xlim(0, n)
axd.set_ylim(0, 1.0)
axd.axis("off")
axd._mm = (HX - 12.0, 9.0, HS, 10.0)
letter(axd, "b", dx=-0.0, dy=0.0)
vs.declare("b", "Dice heatmap with top dendrogram and left category strips")
sp_top = [s for s in st["top_species"]]
bars = [("location", {k: COMP_COLOR[k] for k in COMP_COLOR}),
        ("model", SYS_COLOR),
        ("species_group", {**{s: sp_color(s) for s in sp_top}, "Other species": OTHER})]
bx = HX - 10.8
for key, cmapd in bars:
    axb_ = ax_mm(fig, bx, HY, 2.4, HS)
    for k, r in enumerate(order):
        axb_.add_patch(Rectangle((0, k), 1, 1, fc=cmapd[r[key]], ec="none", lw=0))
    axb_.set_xlim(0, 1)
    axb_.set_ylim(n, 0)
    axb_.axis("off")
    bx += 3.0
axc_b = ax_mm(fig, HX, HY + HS + 3.0, 24.0, 2.4)
axc_b.imshow(np.linspace(0, 1, 256)[None, :], aspect="auto", cmap=cmap, extent=[0, 1, 0, 1])
axc_b.set_yticks([])
axc_b.set_xticks([0, 0.5, 1])
axc_b.set_xticklabels(["0", "0.5", "1"])
axc_b.tick_params(length=1.6, pad=1.0)
for s in axc_b.spines.values():
    s.set_linewidth(0.4)
axc_b.set_xlabel("Dice similarity", labelpad=1.0)
vs.declare("b_enc", "sequential fill, light = low, dark = high")

# ───────── c: 观测对条件零模型(淡带 + 竖刻度; 原 S3 c) ─────────
CQY = HY + HS + 18.0
axq = ax_mm(fig, 132.0, CQY, 34.0, 14.0)
rows_ = [r for r in nulls]
ylab = []
for k, r in enumerate(rows_):
    nlo, nhi, nm = float(r["null_lo"]), float(r["null_hi"]), float(r["null_median"])
    band_tick_h(axq, k, nlo, nhi, nm, vs.EFFECT_MID, h=0.50, tick_h=0.62, alpha=0.40, lw=0.8)
    band_tick_h(axq, k, float(r["obs_lo"]), float(r["obs_hi"]), float(r["obs_median"]), vs.EFFECT_DARK, h=0.50, tick_h=0.82, alpha=0.40, lw=1.2)
    ylab.append(r["identity"] + "%")
axq.set_ylim(len(rows_) - 0.5, -0.5)
axq.set_xlim(-0.1, 0.45)
axq.set_yticks(range(len(rows_)))
axq.set_yticklabels(ylab)
axq.set_xticks([0, 0.2, 0.4])
axq.tick_params(axis="x", pad=1.0)
axq.axvline(0, color=INK, lw=0.3, zorder=0)
vs.clean(axq)
axq.set_xlabel("Within − between Dice", labelpad=1.0, x=0.4)
axq.set_ylabel("Identity", labelpad=1.0)
letter(axq, "c", dx=-18.0, dy=2.0)
vs.declare("c", "band+tick, observed against conditional null")

# ───────── 图例 ─────────
axg_ = ax_mm(fig, 0, 0, PW, H_MM)
axg_.set_xlim(0, PW)
axg_.set_ylim(H_MM, 0)
axg_.axis("off")
axg_.set_zorder(-1)
ly = AY + AH + 12.0
legend_block(axg_, 11.0, ly, "Replicon", [(COMP_LABEL[k], COMP_COLOR[k]) for k in ("chromosome", "plasmid")], ncol=1, col_w=24)
legend_block(axg_, 40.0, ly, "ΔGC vs same-length windows", [("Outside 95% range", vs.EFFECT_DARK), ("Within", vs.tint(vs.EFFECT_MID, 0.45))], ncol=1, col_w=24)
legend_block(axg_, 11.0, ly + 11.0, "COG group", [(g if g != "Unknown" else "Unknown / none", COG_COLOR[g]) for g in COG_ORDER], ncol=4, col_w=30.0, row_h=3.1)
LGY = CQY + 14.0 + 12.0
legend_block(axg_, 104.0, LGY, "System", [(SYS_LABEL[k], SYS_COLOR[k]) for k in SYS_ORDER], ncol=2, col_w=24.0)
legend_block(axg_, 104.0, LGY + 14.0, "Host species", [(s.replace("Shewanella ", "S. "), sp_color(s)) for s in sp_top] + [("Other species", OTHER)], ncol=2, col_w=24.0)

out = vs.save(fig, "S7")
vs.write_stats("S7")
print("saved", out, "图谱高 %.1f mm H=%.1f" % (AH, H_MM))
