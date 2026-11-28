#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
S1 · 全队列耐药特征携带(v11 的 F6)。hero = 1,431 基因组 × 28 个获得性特征的有无光栅(逐观测)。
INPUT : 03_results/f6/*(prep_f6.py)
OUTPUT: 04_figures/S1.pdf|png

形态出处(开过图; 登记见 PANEL_REFS.tsv):
  a 行=特征(按药物类别成块, 左类别色条)、列=基因组(按物种分组)、右侧流行率条    ← 35999570 Fig. 4 a(版式)+ 40382325 Fig. 3 B(行类别色条)+ 36759752 Fig. 4 a(块间留白)
  b 与热图列对齐的轨道: 每个物种组一根「淡带(BioProject 聚类自举 95% 区间)+ 饱和竖刻度」    ← SCI_FIGURE_RULES L0.3(source=rule); 对齐轨道语法同 a
  c 100% 堆叠条, 一行一个装配等级, 行尾标 n                                       ← 40133255 Fig. 1 c
  d UpSet: 下=点阵 ← 41327441 Fig. 3 a-genotype; 上=恰好该组合的基因组数条, 条上标计数 ← 36470885 Fig. 1 c(top intersection-size bars; 左侧 set-size 条不画)
缺失格画中性浅灰(多数态浅色, 规则 6)。物种颜色: 没有专属色的物种并入 Other species, 不落到 unassigned 色。
"""
import collections, csv, json
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
import vstyle as vs
from vstyle import INK, INK2, GREY, NA, PAL, col, OTHER, UNASSIG, ax_mm, letter, band_tick_h, legend_block, DRUG_COLOR, DRUG_ORDER, DRUG_LABEL, sp_color

PROJ, PW = vs.W, vs.W_MM
R = PROJ + "/03_results/f6"
H_MM = 176.0


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


rows = tsv(R + "/matrix_rows.tsv")
colsd = tsv(R + "/matrix_cols.tsv")
cells = tsv(R + "/matrix_cells.tsv")
sprows = {r["group"]: r for r in tsv(R + "/species_rows.tsv")}
lvl = tsv(R + "/level_rows.tsv")
combo = tsv(R + "/combo_rows.tsv")
cfeat = tsv(R + "/combo_features.tsv")
st = json.load(open(R + "/F6_stats.json"))
N = len(colsd)
NRW = len(rows)
fig = vs.fig_mm(H_MM)

# ───────── a: 矩阵 ─────────
MX, MY, MW = 29.0, 25.0, 72.0
RH, GAPR = 3.0, 1.3
blocks = []                                   # (drug, first_row, last_row)
ypos = []
y = 0.0
prev = None
for r in rows:
    if prev is not None and r["drug"] != prev:
        y += GAPR
    if not blocks or blocks[-1][0] != r["drug"]:
        blocks.append([r["drug"], int(r["row"]), int(r["row"])])
    blocks[-1][2] = int(r["row"])
    ypos.append(y)
    y += RH
    prev = r["drug"]
MH = y
axm = ax_mm(fig, MX, MY, MW, MH)
axm.set_xlim(0, N)
axm.set_ylim(MH, 0)
axm.axis("off")
for i, r in enumerate(rows):
    axm.add_patch(Rectangle((0, ypos[i] + 0.2), N, RH - 0.4, fc=NA, ec="none", lw=0, zorder=0))
for c in cells:
    i, j = int(c["row"]), int(c["col"])
    axm.add_patch(Rectangle((j - 0.35, ypos[i] + 0.2), 1.7, RH - 0.4, fc=DRUG_COLOR[c["drug"]], ec="none", lw=0, zorder=2))
# 行名 + 左类别条
for i, r in enumerate(rows):
    axm.text(-1.0 / MW * N * 3.2, ypos[i] + RH / 2, r["symbol"], ha="right", va="center", fontsize=vs.FS, style="italic", clip_on=False)
    axm.add_patch(Rectangle((-2.6 / MW * N, ypos[i] + 0.2), 2.0 / MW * N, RH - 0.4, fc=DRUG_COLOR[r["drug"]], ec="none", lw=0, clip_on=False))
# 右侧流行率条
axp = ax_mm(fig, MX + MW + 1.5, MY, 8.0, MH)
axp.set_ylim(MH, 0)
pm = max(float(r["prevalence_frac"]) for r in rows) * 100
for i, r in enumerate(rows):
    axp.add_patch(Rectangle((0, ypos[i] + 0.2), float(r["prevalence_frac"]) * 100, RH - 0.4, fc=vs.COUNT_BAR, ec="none", lw=0))
axp.set_xlim(0, pm * 1.02)
axp.set_yticks([])
axp.set_xticks([0, 5])
vs.clean(axp, left=False)
axp.set_xlabel("%", labelpad=1.0)
# 顶部物种组条 + 组名
axs = ax_mm(fig, MX, MY - 4.0, MW, 3.0)
axs.set_xlim(0, N)
axs.set_ylim(1, 0)
axs.axis("off")
gx = {}
x0 = 0
for g in st["groups"]:
    n = st["group_sizes"][g]
    axs.add_patch(Rectangle((x0, 0), n, 1, fc=sp_color(g) if g != "Other species" else OTHER, ec="none", lw=0))
    gx[g] = (x0, x0 + n)
    x0 += n
assert x0 == N
for g in st["groups"]:
    a_, b_ = gx[g]
    if st["group_sizes"][g] >= 85:
        axs.text((a_ + b_) / 2.0 - N * 0.012, -0.35, ("Unassigned" if g == "unassigned" else g.replace("Shewanella ", "S. ")), rotation=40, rotation_mode="anchor", ha="left", va="bottom", fontsize=vs.FS, style="italic" if g not in ("unassigned", "Other species") else "normal", clip_on=False)
axs._mm = (MX, MY - 4.0, MW, 3.0)
letter(axs, "a", dx=-MX + 1.0, dy=2.5)
vs.declare("a", "binary presence raster, features in rows and genomes in columns")
vs.declare("a_enc", "tile fill = drug-class colour when present, neutral grey when absent")
vs.declare("a_bar", "right marginal prevalence bar per row")
vs.declare("a_group", "genome columns grouped by species")
vs.declare("a_strip", "left category colour strip by drug class")
vs.declare("a_block", "feature rows in class blocks separated by gaps")

# ───────── b: 与列对齐的物种组携带率轨道(淡带 + 刻度) ─────────
BY, BHh = MY + MH + 4.0, 20.0
axb = ax_mm(fig, MX, BY, MW, BHh)
axb.set_xlim(0, N)
axb.set_ylim(0, 1.0)
for g in st["groups"]:
    if g not in sprows:
        continue
    r = sprows[g]
    a_, b_ = gx[g]
    xc = (a_ + b_) / 2.0
    wd = max((b_ - a_) * 0.62, N * 1.3 / MW)
    c = sp_color(g) if g != "Other species" else OTHER
    axb.add_patch(Rectangle((xc - wd / 2, float(r["lo"])), wd, max(float(r["hi"]) - float(r["lo"]), 1e-9), fc=c, ec="none", alpha=0.40, zorder=2))
    axb.plot([xc - wd / 2 * 1.05, xc + wd / 2 * 1.05], [float(r["estimate"])] * 2, color=c, lw=1.4, solid_capstyle="butt", zorder=3)
axb.set_xticks([])
axb.set_yticks([0, 0.5, 1.0])
axb.set_yticklabels(["0", "50", "100"])
vs.clean(axb, bottom=False)
axb.set_ylabel("Carriers (%)", labelpad=1.0)
axb._mm = (MX, BY, MW, BHh)
letter(axb, "b", dx=-MX + 1.0, dy=0.5)
vs.declare("b", "band+tick per species group: light band = interval, tick = estimate")

# ───────── c: 装配等级 × 获得性特征数(100% 堆叠) ─────────
CX0, CY0, CW, CHh = 128.0, 25.0, 26.0, 26.0
axc = ax_mm(fig, CX0, CY0, CW, CHh)
cmapc = [vs.SEQ_CMAP(0.0), vs.SEQ_CMAP(0.5), vs.SEQ_CMAP(1.0)]            # 0 / 1–2 / ≥3 个特征 = 序列色阶的三个端点(PALETTE_V12 的 seq)
LAB = {"Complete Genome": "Complete", "Chromosome": "Chromosome", "Scaffold": "Scaffold", "Contig": "Contig"}
for k, r in enumerate(lvl):
    n = int(r["n"])
    parts = [int(r["zero"]), int(r["one_two"]), int(r["three_plus"])]
    left = 0.0
    for p, c in zip(parts, cmapc):
        axc.add_patch(Rectangle((left, k - 0.36), p / n, 0.72, fc=c, ec="none", lw=0))
        left += p / n
axc.set_xlim(0, 1)
axc.set_ylim(len(lvl) - 0.5, -0.5)
axc.set_yticks(range(len(lvl)))
axc.set_yticklabels([LAB[r["level"]] for r in lvl])
axc.set_xticks([0, 0.5, 1])
axc.set_xticklabels(["0", "50", "100"])
axc.tick_params(axis="y", length=0, pad=1.0)
vs.clean(axc)
axc.set_xlabel("Genomes (%)", labelpad=1.0)
for k, r in enumerate(lvl):
    axc.text(1.04, k, str(r["n"]), ha="left", va="center", fontsize=vs.FS, clip_on=False)
letter(axc, "c", dx=-15.0, dy=3.0)
vs.declare("c", "100% stacked bars by assembly level")
vs.declare("c_enc", "ordinal segment colours, 0 features lightest")

# ───────── d: UpSet(恰好该组合) ─────────
nC = len(combo)
feats = [r["symbol"] for r in cfeat]
UX, UY, UW = 128.0, 86.0, 38.0
colw = UW / nC
BARH = 24.0
axu = ax_mm(fig, UX, UY, UW, BARH)
mx = max(int(r["n_genomes"]) for r in combo)
for k, r in enumerate(combo):
    axu.add_patch(Rectangle((k + 0.12, 0), 0.76, int(r["n_genomes"]), fc=vs.COUNT_BAR, ec="none", lw=0))
axu.set_xlim(0, nC)
axu.set_ylim(0, mx * 1.05)
axu.set_xticks([])
vs.clean(axu)
axu.set_yticks([0, mx // 2 // 10 * 10, mx // 10 * 10] if mx >= 20 else [0, mx])
axu.set_ylabel("Genomes", labelpad=1.0)
for k, r in enumerate(combo):
    if int(r["n_genomes"]) >= 1:
        axu.text(k + 0.5, int(r["n_genomes"]) + mx * 0.015, r["n_genomes"], ha="center", va="bottom", fontsize=vs.FS - 0.0, clip_on=False)
axu._mm = (UX, UY, UW, BARH)
letter(axu, "d", dx=-15.0, dy=4.0)
vs.declare("d_top", "top bars = genomes with exactly that combination")
DOTH = 3.0
axg = ax_mm(fig, UX, UY + BARH + 1.5, UW, DOTH * len(feats))
axg.set_xlim(0, nC)
axg.set_ylim(len(feats), 0)
axg.axis("off")
for i, f in enumerate(feats):
    if i % 2 == 0:
        axg.add_patch(Rectangle((0, i), nC, 1, fc=NA, ec="none", lw=0, alpha=0.6, zorder=0))
    axg.text(-0.25, i + 0.5, DRUG_LABEL[f], ha="right", va="center", fontsize=vs.FS, clip_on=False)
for k, r in enumerate(combo):
    fs = r["features"].split(";")
    ii = [feats.index(f) for f in fs]
    if len(ii) > 1:
        axg.plot([k + 0.5, k + 0.5], [min(ii) + 0.5, max(ii) + 0.5], color=INK, lw=0.8, zorder=2, solid_capstyle="butt")
    for i in range(len(feats)):
        on = i in ii
        axg.plot([k + 0.5], [i + 0.5], marker="o", ms=2.8, mfc=DRUG_COLOR[feats[i]] if on else GREY, mec="none", ls="none", alpha=1.0 if on else 0.35, zorder=3)

vs.declare("d", "UpSet combination matrix with connected dots")
vs.declare("d_enc", "dot filled = present, light grey = absent")
# ───────── 图例 ─────────
axl = ax_mm(fig, 0, 0, PW, H_MM)
axl.set_xlim(0, PW)
axl.set_ylim(H_MM, 0)
axl.axis("off")
axl.set_zorder(-1)
ly = BY + BHh + 6.0
legend_block(axl, 4.0, ly, "Host species", [((g.replace("Shewanella ", "S. ") if g not in ("unassigned", "Other species") else ("Unassigned" if g == "unassigned" else g)), sp_color(g) if g != "Other species" else OTHER) for g in st["groups"]], ncol=4, col_w=30.0, row_h=3.1)
legend_block(axl, 128.0, 61.0, "Features per genome", [("0", cmapc[0]), ("1–2", cmapc[1]), ("3 or more", cmapc[2])], ncol=1, col_w=22.0, row_h=3.1)
legend_block(axl, 4.0, ly + 19.0, "Drug class (rows)", [(DRUG_LABEL[k], DRUG_COLOR[k]) for k in DRUG_ORDER], ncol=4, col_w=30.0, row_h=3.1)

out = vs.save(fig, "S1")
vs.write_stats("S1")
print("saved", out, "矩阵高 %.1f mm; 总高 %.1f" % (MH, H_MM))
