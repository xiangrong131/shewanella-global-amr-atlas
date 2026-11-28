#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
S2 · 队列的取样与来源(v30 合并: 原 S13 的 a、b + 原 S14 的 a → 现 a、b、c)。a 逐年堆叠条(段 = 装配等级), b 物种累积曲线, c 样本来源 × 物种组的携带率方格热表。
原 S13 · 采集年份与装配等级(v15 由主图 F1 的 c 降为补充图; v23 主图 F1 的 c 换成「样本来源 × 物种组」堆叠条, 原来的物种累积曲线降到这里作 b)。
原 S14 · 获得性耐药决定子的携带率: 来源 × 物种组(旧 F2 c 的「来源 × 物种单元图」换成标准的方格热表, v17 起放在补充图)。
INPUT : 03_results/f1/year_bars.tsv · accumulation.tsv(prep_f1.py)· 03_results/f1r/{niche_cells.tsv, genomes.tsv, stats.json}(prep_resistome_landscape.py)
OUTPUT: 04_figures/S2.pdf|png
分母(c): 1,319 个 PASS 基因组(与 Fig. 2 b 同一批)。来源 = NCBI 元数据映射 + 7 个显式改判(见图注)。

形态出处(开过图; 登记见 PANEL_REFS.tsv; 元素名随合并改了字母, 形态与出处不变):
  a 逐年堆叠条(段 = 装配等级), 无年份与 <1990 各占独立槽位, 不静默丢弃                    ← 35750070 Figure 1 B(未知年份槽位借 41507221 Fig. 1 B; <1990 合并槽位借 39658567 Fig. 1 b)
  b 物种累积曲线 + 重抽样带, 每条止于真实 n(横轴线性), 不画渐近线 / Chao 线; 另一条 = 每个 BioProject 只取一条的对照      ← 42049772 Fig. 5 D
  c 方格热表, 格内印分子 / 分母, 行 = 来源(8 组), 列 = 物种组(与 Fig. 2 b 同序), 右侧两列 = 该来源的基因组数与 BioProject 数          ← 40382325 Fig. 3 D + 40108131 Fig. 2 b
"""
import collections, csv, json
import numpy as np
from matplotlib.patches import Rectangle
import vstyle as vs
from vstyle import INK, INK2, OTHER, UNKNOWN, SEQ_CMAP, ax_mm, letter, sp_color, ASSEMBLY_ORDER, ASSEMBLY_COLOR

PROJ, PW = vs.W, vs.W_MM
R = PROJ + "/03_results/f1"
RR = PROJ + "/03_results/f1r"
H_TOP = 51.0                                   # 原 S13 的页高: a · b 占上面这一条
YOFF = 46.0                                    # 原 S14 整体下移的量(c)
H_MM = YOFF + 74.0                             # 原 S14 的页高 74 mm


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


slots = tsv(R + "/year_bars.tsv")
fig = vs.fig_mm(H_MM)
axl = ax_mm(fig, 0, 0, PW, H_MM)                       # 全页图例层(毫米坐标; a 的图例与 c 的行列标注共用)
axl.set_xlim(0, PW)
axl.set_ylim(H_MM, 0)
axl.axis("off")
axl.set_zorder(-1)

# ═════════════════════════ a · 逐年堆叠条 ═════════════════════════
A_X, A_Y, A_W, A_H = 15.0, 6.0, 100.0, 36.0                      # v23: 年份条 150 → 100 mm 宽, 右边让给 b
axa = ax_mm(fig, A_X, A_Y, A_W, A_H)
labels_ = [r["year"] for r in slots]
assert labels_[0] in ("NA", "") and labels_[1] == "<1990", labels_[:3]
xs, x_ = [], 0.0
for k_, r in enumerate(slots):
    if k_ == 2:
        x_ += 2.2
    xs.append(x_)
    x_ += 1.0
    if k_ == 0:
        x_ += 2.4
YMAX = 235
assert max(int(r["total"]) for r in slots) < YMAX, "最高的一根条超出纵轴上限 %d" % YMAX
bottom = np.zeros(len(slots))
for a in ASSEMBLY_ORDER:
    v = np.array([int(r[a]) for r in slots], dtype=float)
    axa.bar(xs, v, width=0.82, bottom=bottom, color=ASSEMBLY_COLOR[a], lw=0, align="center", zorder=2)
    bottom += v
assert (bottom == np.array([int(r["total"]) for r in slots])).all()
vs.declare("a", "yearly stacked bars by assembly level")
vs.declare("a_unknown", "separate slot for unknown year")
vs.declare("a_early", "pooled early-years slot")
axa.set_xlim(-0.8, xs[-1] + 0.8)
axa.set_ylim(0, YMAX)
vs.clean(axa)
YEAR_TICKS = [str(y) for y in range(1990, 2030, 5)]
pos = {r["year"]: xs[k_] for k_, r in enumerate(slots)}
yt = [y for y in YEAR_TICKS if y in pos]
assert len(yt) == 8 and yt[0] == "1990" and yt[-1] == "2025", yt
axa.set_xticks([pos[y] for y in yt] + [xs[0], xs[1]])
axa.set_xticklabels(yt + ["NA", "<1990"])
axa.set_yticks([0, 100, 200])
axa.set_ylabel("Genomes", labelpad=1.0)
axa.set_xlabel("Collection year", labelpad=1.0, x=0.575)
# 图例: 一行, 放在年份靠前的空白处(那里的条都很矮)
lx, ly = A_X + 6.0, A_Y + 0.6
for a in ASSEMBLY_ORDER:
    nm = a.replace("Complete Genome", "Complete")
    axl.add_patch(Rectangle((lx, ly), 2.3, 2.3, fc=ASSEMBLY_COLOR[a], ec="none"))
    axl.text(lx + 3.3, ly + 1.15, nm, fontsize=vs.FS, ha="left", va="center")
    lx += 3.3 + 1.35 * len(nm) + 2.2
letter(axa, "a", dx=-13.0, dy=1.5)

# ═════════════════════════ b · 物种累积曲线 ═════════════════════════
ac = tsv(R + "/accumulation.tsv")
B_X, B_Y, B_W, B_H = 128.0, 6.0, 40.0, 36.0
axb = ax_mm(fig, B_X, B_Y, B_W, B_H)
ser = {}
for r in ac:
    ser.setdefault(r["series"], []).append((int(r["n"]), float(r["mean"]), float(r["lo"]), float(r["hi"])))
STY = {"all": (vs.EFFECT_DARK, "All genomes"), "one_per_project": (vs.EFFECT_MID, "By project")}
for key, (c, nm) in STY.items():
    a = np.array(ser[key])
    axb.fill_between(a[:, 0], a[:, 2], a[:, 3], color=c, alpha=0.40, lw=0, zorder=2)
    axb.plot(a[:, 0], a[:, 1], color=c, lw=0.9, solid_capstyle="butt", zorder=3)
vs.declare("b", "accumulation curves with resampling ribbons")
vs.declare("b_end", "each curve ends at its true n, no reference line")
axb.set_xlim(0, 1450)
axb.set_ylim(0, 118)
vs.clean(axb)
axb.set_xticks([0, 500, 1000])
axb.set_xticklabels(["0", "500", "1,000"])
axb.set_yticks([0, 50, 100])
axb.set_xlabel("Genomes sampled", labelpad=1.0)
axb.set_ylabel("Named species", labelpad=1.0)
a_all, a_one = np.array(ser["all"]), np.array(ser["one_per_project"])
axb.text(a_all[-1, 0], 20.0, STY["all"][1], fontsize=vs.FS, ha="right", va="center", color=STY["all"][0])
axb.text(30, 118.0, STY["one_per_project"][1], fontsize=vs.FS, ha="left", va="top", color=STY["one_per_project"][0])
axb.text(a_one[-1, 0] + 22, a_one[-1, 1], "%d" % round(a_one[-1, 1]), fontsize=vs.FS, ha="left", va="center", color=STY["one_per_project"][0])
axb.text(a_all[-1, 0], a_all[-1, 1] + 6.0, "%d" % round(a_all[-1, 1]), fontsize=vs.FS, ha="right", va="center", color=STY["all"][0])
letter(axb, "b", dx=-13.0, dy=1.5)

# ═════════════════════════ c · 来源 × 物种组的携带率方格热表(原 S14 a) ═════════════════════════
st = json.load(open(RR + "/stats.json"))
groups, NICHES = st["groups"], st["niche_order"]
cells = {(r["niche_group"], r["group"]): r for r in tsv(RR + "/niche_cells.tsv")}
gen = tsv(RR + "/genomes.tsv")
assert len(gen) == 1319
EPI = {"unassigned": "unassigned", "Other species": "other species"}
epi = lambda g: EPI.get(g, g.replace("Shewanella ", ""))
LIFT = 0.12
heat_v = lambda p: LIFT + (1.0 - LIFT) * p
X0, CW, Y0_, PY = 30.0, 10.8, 30.0, 4.0                      # Y0_ = 原 S14 的版面值; 本图整体下移 YOFF
Y0 = Y0_ + YOFF
NG, NR = len(groups), len(NICHES)
axh = ax_mm(fig, X0, Y0, CW * NG, PY * NR)
axh.set_xlim(0, NG)
axh.set_ylim(NR, 0)
axh.axis("off")
tot_n = 0
for i, nich in enumerate(NICHES):
    for j, g in enumerate(groups):
        c = cells.get((nich, g))
        nn, kk = (int(c["n_genomes"]), int(c["n_carriers"])) if c else (0, 0)
        tot_n += nn
        if nn == 0:
            axh.add_patch(Rectangle((j, i), 1, 1, fc="white", ec=UNKNOWN, lw=0.3, zorder=1))
            continue
        p = kk / float(nn)
        axh.add_patch(Rectangle((j, i), 1, 1, fc=SEQ_CMAP(heat_v(p)) if kk > 0 else SEQ_CMAP(0.0), ec="white", lw=0.4, zorder=2))
        axh.text(j + 0.5, i + 0.56, "%d/%d" % (kk, nn), fontsize=vs.FS, ha="center", va="center", color="white" if (kk > 0 and heat_v(p) > 0.6) else INK, zorder=3)
assert tot_n == 1319, tot_n
vs.declare("c", "square heat matrix with the count printed in each cell: isolation source by species group")
vs.declare("c_enc", "cell fill = percentage of genomes carrying an acquired determinant on a sequential scale, empty cells blank")
vs.declare("c_values", "carrier and genome counts printed in each heat cell")
axh._mm = (X0, Y0, CW * NG, PY * NR)
letter(axh, "c", dx=-X0 + 1.0, dy=Y0_ - 4.0)
bp_of = collections.defaultdict(set)
n_of = collections.Counter()
for r in gen:
    bp_of[r["niche_group"]].add(r["bioproject"])
    n_of[r["niche_group"]] += 1
RXN, RXB = X0 + CW * NG + 6.0, X0 + CW * NG + 13.0
for j, g in enumerate(groups):
    xc = X0 + (j + 0.5) * CW
    axl.add_patch(Rectangle((xc - CW / 2.0 + 0.6, Y0 - 2.7), CW - 1.2, 2.0, fc=(OTHER if g == "Other species" else sp_color(g)), ec="none"))
    axl.text(xc, Y0 - 3.4, epi(g), rotation=90, ha="center", va="bottom", fontsize=vs.FS, style="italic" if g not in EPI else "normal")
    ng_ = sum(int(cells[(nn_, g)]["n_genomes"]) for nn_ in NICHES if (nn_, g) in cells)
    axl.text(xc, Y0 + PY * NR + 0.6, str(ng_), ha="center", va="top", fontsize=vs.FS, color=INK2)
axl.text(X0 - 0.8, Y0 + PY * NR + 0.6, "Genomes", ha="right", va="top", fontsize=vs.FS, color=INK2)
for i, nich in enumerate(NICHES):
    axl.text(X0 - 0.8, Y0 + (i + 0.5) * PY, nich, ha="right", va="center", fontsize=vs.FS)
    axl.text(RXN, Y0 + (i + 0.5) * PY, str(n_of[nich]), ha="right", va="center", fontsize=vs.FS, color=INK2)
    axl.text(RXB, Y0 + (i + 0.5) * PY, str(len(bp_of[nich])), ha="right", va="center", fontsize=vs.FS, color=INK2)
assert [n_of[k] for k in NICHES] == [st["niche_sizes"][k] for k in NICHES]
for x_, h_ in ((RXN, "Genomes"), (RXB, "BioProjects")):
    axl.text(x_ - 0.2, Y0 - 1.0, h_, rotation=90, ha="right", va="bottom", fontsize=vs.FS, color=INK2)
vs.declare("c_counts", "totals printed beside the heat matrix")
# 色标(「0」格浅灰 + 有携带者的格渐变 1 → 100), 放在表下方
CBY = Y0 + PY * NR + 8.0
axl.text(X0, CBY, "Carriers (%)", fontsize=vs.FS, fontweight="bold", ha="left", va="top")
axl.add_patch(Rectangle((X0 + 22.0, CBY + 0.2), 2.6, 2.2, fc=SEQ_CMAP(0.0), ec="none"))
axl.text(X0 + 25.6, CBY + 1.3, "0", ha="left", va="center", fontsize=vs.FS)
for k in range(40):
    axl.add_patch(Rectangle((X0 + 31.0 + k * 0.5, CBY + 0.2), 0.55, 2.2, fc=SEQ_CMAP(heat_v(k / 39.0)), ec="none"))
axl.text(X0 + 30.4, CBY + 1.3, "1", ha="right", va="center", fontsize=vs.FS)
axl.text(X0 + 51.6, CBY + 1.3, "100", ha="left", va="center", fontsize=vs.FS)
vs.declare("c_legend", "colour bar with a separate zero swatch")

out = vs.save(fig, "S2")
vs.write_stats("S2")
print("saved", out, "H=%.1f" % H_MM)
