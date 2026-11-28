#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
S8 · 获得性耐药基因的基因组背景(v30 合并: 原 S8 的 a b c + 原 S7 的 b c → 现 a b c d e; 原 S7 的 a(逐基因的复制子 / 元件类别 / 物种表)删去 —— 与 d 同一批基因, 数字在图注里)。
a  带获得性耐药基因的 44 个复制子(24 质粒 + 20 染色体)各一行, 淡色底带 = 已界定的 ICE / IME / dCONJ 区域, 刻度 = 每个耐药 CDS          ← 35146465 Figure 4 a(染色体 painting 栅格)
b  分组 × 复制子类型的「淡带(项目自举 95% 区间)+ 饱和竖刻度(项目平衡均值)」                                                         ← SCI_FIGURE_RULES L0.3 明文替代字形(source=rule)
c  观测累积折线 + 零模型淡带(95% 范围), 一个复制子类型一个小格                                                                    ← 35641522 Fig. 3 e + 规则 L0.3 淡带
d  每类基因一行、每个检验一列: 淡带 = 随机放置零模型 95% 范围, 饱和竖刻度 = 观测(原 S7 b; 颜色改用与 b 同一套: 质粒深 / 染色体浅)       ← SCI_FIGURE_RULES L0.3(source=rule)
e  结构类型数按频率排序的累积覆盖阶梯线(座位窗口 vs 耐药岛)(原 S7 c)                                                                ← 40675954 Fig. 3 b(step-line ECDF 形态)
INPUT : 03_results/f5fig/{rows, ticks, bands}.tsv(prep_f5_maps.py) · 03_results/f7/{density_rows, packing_rows}.tsv + F7_stats.json(prep_f7.py) · 03_results/f4fig/{null_rows, struct_curves}.tsv(prep_f4_acq.py)
OUTPUT: 04_figures/S8.pdf|png
颜色: 药物类别走 PALETTE_V12.tsv(Okabe-Ito); 元件范围底带走 element 调色板(ICE · IME · dCONJ); 本属 D 类酶谱系刻度用墨色。
"""
import collections, csv, json
import numpy as np
from matplotlib.patches import Rectangle
import vstyle as vs
from vstyle import INK, INK2, GREY, NA, PAL, col, ax_mm, letter, band_tick_h, legend_block, DRUG_COLOR, DRUG_ORDER, DRUG_LABEL, COMP_COLOR

PROJ, PW = vs.W, vs.W_MM
R7 = PROJ + "/03_results/f7"
R5 = PROJ + "/03_results/f5fig"
RQ = PROJ + "/03_results/f4fig"
H_MM = 178.0


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


rows = tsv(R5 + "/rows.tsv")
ticks = tsv(R5 + "/ticks.tsv")
bands = tsv(R5 + "/bands.tsv")
dens = tsv(R7 + "/density_rows.tsv")
pack = tsv(PROJ + "/03_results/f5ctx/packing_acq.tsv")          # 只含获得性耐药基因(other AMR; prep_packing_acq.py)
st5 = json.load(open(R5 + "/stats.json"))
NR = len(rows)
fig = vs.fig_mm(H_MM)
EL_COLOR = {"ICE": col("element", "ICE"), "IME": col("element", "IME"), "dCONJ": col("element", "dCONJ")}
BAND_ALPHA = 0.45                 # 元件底带的透明度: 淡到不盖住上面的刻度; 图例色块用同一透明度

# ───────── a: 复制子位置光栅 + 元件底带 ─────────
AX, AY, AW, AH = 8.0, 7.0, 88.0, 100.0
axa = ax_mm(fig, AX, AY, AW, AH)
axa.set_xlim(0, 100)
axa.set_ylim(NR, 0)
rowh = 0.80
for i in range(NR):
    axa.add_patch(Rectangle((0, i + (1 - rowh) / 2.0), 100, rowh, fc=NA, ec="none", lw=0, zorder=0))
for b in bands:
    i = int(b["row"])
    x0, x1 = float(b["x0"]) * 100.0, float(b["x1"]) * 100.0
    axa.add_patch(Rectangle((x0, i + (1 - rowh) / 2.0 - 0.06), max(x1 - x0, 0.45), rowh + 0.12, fc=EL_COLOR[b["type"]], ec="none", lw=0, zorder=1, alpha=BAND_ALPHA))
vs.declare("a_band", "pale background band = bounded element region on the replicon")
for t in ticks:
    i, x = int(t["row"]), float(t["relpos"]) * 100.0
    c = INK if t["cls"] == "Class D intrinsic" else DRUG_COLOR[t["cls"]]
    axa.add_patch(Rectangle((x - 0.28, i + 0.04), 0.56, 0.92, fc=c, ec="none", lw=0, zorder=3))
n_pl = sum(1 for r in rows if r["location"] == "plasmid")
axa.axhline(n_pl, color=INK, lw=0.4, zorder=4)
axa.set_yticks([])
axa.set_xticks([0, 50, 100])
axa.set_xlabel("Position along replicon (%)", labelpad=1.0)
vs.clean(axa, left=False)
for lab, r0, r1 in (("Plasmid  %d" % n_pl, 0, n_pl), ("Chromosome  %d" % (NR - n_pl), n_pl, NR)):
    axa.plot([-2.2, -2.2], [r0 + 0.3, r1 - 0.3], color=INK, lw=0.6, clip_on=False, solid_capstyle="butt")
    axa.text(-3.6, (r0 + r1) / 2.0, lab, rotation=90, ha="right", va="center", fontsize=vs.FS)
letter(axa, "a", dx=-7.5, dy=0.0)
vs.declare("a", "replicon x position raster of AMR gene marks")
vs.declare("a_enc", "mark colour = category of that segment")
vs.declare("a_group", "left group bracket (plasmid, chromosome)")
# 右侧: 每个复制子的获得性耐药 CDS 数(条从 0 起)
axn = ax_mm(fig, AX + AW + 1.5, AY, 7.0, AH)
axn.barh(np.arange(NR) + 0.5, [int(r["n_acq"]) for r in rows], height=rowh, color=vs.COUNT_BAR, lw=0)
axn.set_ylim(NR, 0)
axn.set_xlim(0, max(int(r["n_acq"]) for r in rows))
axn.set_yticks([])
axn.set_xticks([20])
vs.clean(axn, left=False)
axn.set_xlabel("CDS", labelpad=1.0)
vs.declare("a_count", "right count bar per row, from zero")

# ───────── b: 密度(带 + 刻度) ─────────
GRP = [("All AMR", "All"), ("Major OXA", "Major OXA"), ("qnrA", "qnrA"), ("Other class D", "Other D"), ("Other AMR", "Other AMR")]
BX, BY, BW, BH = 142.0, 9.0, 24.0, 38.0
axb = ax_mm(fig, BX, BY, BW, BH)
D = {(r["group"], r["compartment"]): r for r in dens}
sub = []
for g, gl in GRP:
    for comp in ("chromosome", "plasmid"):
        sub.append((g, gl, comp))
for k, (g, gl, comp) in enumerate(sub):
    r = D[(g, comp)]
    c = vs.EFFECT_DARK if comp == "plasmid" else vs.EFFECT_MID
    est, lo, hi = float(r["estimate"]), float(r["lo"]), float(r["hi"])
    band_tick_h(axb, k + (0.12 if comp == "plasmid" else -0.12), lo, hi, est, c, h=0.62, tick_h=0.84, alpha=0.40, lw=1.1)
    if est == 0.0 and hi == 0.0:                                  # 零值落在轴上只剩一根发丝, 读起来像漏画: 明写出来(独立审阅)
        axb.text(0.025, k, "none", transform=axb.get_yaxis_transform(), ha="left", va="center", fontsize=vs.FS, color=c)
axb.set_xscale("symlog", linthresh=0.1, linscale=0.9)
axb.set_xlim(0, 40)
axb.set_ylim(len(sub) - 0.5, -0.5)
axb.set_yticks(range(len(sub)))
axb.set_yticklabels(["Pl" if s[2] == "plasmid" else "Chr" for s in sub])
axb.set_xticks([0, 0.1, 1, 10])
axb.set_xticklabels(["0", "0.1", "1", "10"])
axb.tick_params(axis="y", length=0, pad=1.0)
vs.clean(axb)
axb.set_xlabel("AMR CDS per 1,000 CDS", labelpad=1.0)
for gi, (g, gl) in enumerate(GRP):
    axb.text(-0.30, gi * 2 + 0.5, gl, transform=axb.get_yaxis_transform(), ha="right", va="center", fontsize=vs.FS)
letter(axb, "b", dx=-30.0, dy=0.0)
vs.declare("b", "band+tick per group and replicon type: light band = interval, tick = estimate")

# ───────── c: 物理邻近 观测 vs 零模型 ─────────
TH = sorted({int(r["threshold_CDS"]) for r in pack})
CX, CW, CH = 142.0, 24.0, 21.0                                 # 右端 166 mm: 留出 100 的刻度字
cax = {}
for loc, y0, lab in (("plasmid", 59.0, "Plasmid"), ("chromosome", 87.0, "Chromosome")):
    ax = ax_mm(fig, CX, y0, CW, CH)
    rr = {int(r["threshold_CDS"]): r for r in pack if r["location"] == loc}
    xs = np.arange(len(TH))
    lo = np.array([float(rr[t]["null_lo"]) * 100 for t in TH])
    hi = np.array([float(rr[t]["null_hi"]) * 100 for t in TH])
    ob = np.array([float(rr[t]["observed"]) * 100 for t in TH])
    ax.fill_between(xs, lo, hi, color=vs.EFFECT_MID, alpha=0.40, lw=0, zorder=1)
    ax.plot(xs, ob, color=vs.EFFECT_DARK, lw=1.1, zorder=3)
    ax.set_xlim(0, len(TH) - 1)
    ax.set_ylim(0, 100)
    ax.set_yticks([0, 50, 100])
    ax.set_xticks(xs[::2])
    ax.set_xticklabels([str(TH[i]) for i in xs[::2]])
    vs.clean(ax)
    cax[loc] = ax
nrep = {"plasmid": sum(1 for r in rows if r["location"] == "plasmid"), "chromosome": sum(1 for r in rows if r["location"] == "chromosome")}
st7 = json.load(open(R7 + "/F7_stats.json"))
npk = {loc_: int([r for r in pack if r["location"] == loc_][0]["n_replicons"]) for loc_ in ("plasmid", "chromosome")}      # 邻近检验的复制子数(至少 2 个获得性耐药 CDS 的复制子, 是 a 的行集的子集)
for loc, lab in (("plasmid", "Plasmid"), ("chromosome", "Chromosome")):
    cax[loc].set_title("%s  %d" % (lab, npk[loc]), loc="left", fontsize=vs.FS, pad=1.5)
cax["chromosome"].set_xlabel("Max. intervening CDS", labelpad=1.0)
cax["plasmid"].text(-0.34, -0.55, "Hits with a neighbour (%)", rotation=90, transform=cax["plasmid"].transAxes, ha="center", va="center", fontsize=vs.FS)
letter(cax["plasmid"], "c", dx=-30.0, dy=0.5)
vs.declare("c", "cumulative curve: share of hits with a neighbour")
vs.declare("c_null", "null band behind the observed curve")

# ───────── 图例 ─────────
axl = ax_mm(fig, 0, 0, PW, H_MM)
axl.set_xlim(0, PW)
axl.set_ylim(H_MM, 0)
axl.axis("off")
axl.set_zorder(-1)
LY = AY + AH + 11.0
dr = [(DRUG_LABEL[k], DRUG_COLOR[k]) for k in DRUG_ORDER] + [("Class D intrinsic", INK)]
legend_block(axl, 1.5, LY, "AMR gene mark", dr, ncol=3, col_w=40.0, row_h=3.0)               # v30: 3 列 × 3 行, 元件底带图例放到右边(省一行)
BY_ = LY
axl.text(128.0, BY_, "Element region (band)", fontsize=vs.FS, fontweight="bold", ha="left", va="top")
for k, (lab, key) in enumerate((("ICE", "ICE"), ("IME", "IME"), ("Degenerate (dCONJ)", "dCONJ"))):
    cx, cy = 128.0, BY_ + 3.0 * 1.05 + 3.0 * k
    axl.add_patch(Rectangle((cx, cy - 1.15 + 0.2), 2.3, 2.3, fc=NA, ec="none", clip_on=False))
    axl.add_patch(Rectangle((cx, cy - 1.15 + 0.2), 2.3, 2.3, fc=EL_COLOR[key], ec="none", alpha=BAND_ALPHA, clip_on=False))
    axl.text(cx + 3.3, cy + 0.2, lab, fontsize=vs.FS, ha="left", va="center")


# ═════════════════════ b ═════════════════════
B_Y = 143.5                                   # 原 S7 的 b 行(现 d): 放在 a–c 与图例之下
GROUPS = [("Class D intrinsic", "chromosome", "Class D"), ("qnrA", "chromosome", "qnrA"), ("Other AMR", "chromosome", "Other AMR"), ("Other AMR", "plasmid", "Other AMR"),
          ("Acquired-type class D", "plasmid", "Acquired D")]
TESTS = [("IS within 1 kb", "IS ≤1 kb"), ("ICE/IME/dCONJ", "ICE/IME"), ("integron", "Integron"), ("Atypical signature", "Atypical composition")]
BXL, FW, FG = 26.0, 19.0, 4.0
RHb = 5.0
axs = []
nul = tsv(RQ + "/null_rows.tsv")
sc = tsv(RQ + "/struct_curves.tsv")
for t, (tk, tl) in enumerate(TESTS):
    ax = ax_mm(fig, BXL + t * (FW + FG), B_Y, FW, RHb * len(GROUPS))
    ax.set_xlim(0, 1)
    ax.set_ylim(len(GROUPS) - 0.5, -0.5)
    for gi, (g, loc, lab) in enumerate(GROUPS):
        r = [x for x in nul if x["group"] == g and x["location"] == loc and x["test"] == tk][0]
        c = vs.EFFECT_DARK if loc == "plasmid" else vs.EFFECT_MID                      # 与 b 同一套: 质粒深 / 染色体浅
        band_tick_h(ax, gi, float(r["null_lo"]), float(r["null_hi"]), float(r["obs_frac"]), c, h=0.56, tick_h=0.82, alpha=0.40, lw=1.2)
    ax.set_yticks([])
    ax.set_xticks([0, 0.5, 1])
    ax.set_xticklabels(["0", "50", "100"])
    ax.tick_params(axis="x", length=2.0, pad=1.0)
    vs.clean(ax, left=False)
    ax.set_xlabel("Genes (%)", labelpad=1.0)
    ax.text(0.5, -0.9, tl, fontsize=vs.FS, ha="center", va="bottom", color=INK, fontweight="bold", clip_on=False)
    ax._mm = (BXL + t * (FW + FG), B_Y, FW, RHb * len(GROUPS))
    axs.append(ax)
for gi, (g, loc, lab) in enumerate(GROUPS):
    r0 = [x for x in nul if x["group"] == g and x["location"] == loc and x["test"] == "integron"][0]      # n = 有元件调用的基因数(IS 一栏少几个: 缺 ISEScan 结果的基因组不计)
    axl.text(BXL - 1.5, B_Y + gi * RHb + RHb / 2.0, "%s, %s" % (lab, "Pl" if loc == "plasmid" else "Chr"), fontsize=vs.FS, ha="right", va="center", color=INK)
    axl.text(BXL + len(TESTS) * (FW + FG) - FG + 1.5, B_Y + gi * RHb + RHb / 2.0, "n=%d" % int(r0["n"]), fontsize=vs.FS, ha="left", va="center", color=INK2)
vs.declare("d", "pale null band with saturated observed tick per gene class")
vs.declare("d_null", "pale band = null 95 per cent range")
letter(axs[0], "d", dx=-BXL + 0.5, dy=7.0)

# ═════════════════════ c ═════════════════════
CXL, CYT, CWD, CHT = 134.0, B_Y, 33.0, RHb * len(GROUPS)
axc = ax_mm(fig, CXL, CYT, CWD, CHT)
for lab, c, lw, ls in (("OXA locus windows", INK, 1.0, "-"), ("ARG islands", col("classD", "acquired"), 1.0, "-"), ("OXA locus windows (sampled)", INK, 0.8, (0, (3.0, 1.6)))):
    s = [x for x in sc if x["group"] == lab]
    xs = [0] + [int(x["rank"]) for x in s]
    ys = [0.0] + [float(x["cum"]) for x in s]
    axc.step(xs, ys, where="post", color=c, lw=lw, ls=ls, zorder=3)
vs.declare("e", "step-line cumulative coverage by ranked structure type")
axc.set_xscale("log")
axc.set_xlim(1, 70)
axc.set_ylim(0, 1.02)
axc.set_xticks([1, 10, 60])
axc.set_xticklabels(["1", "10", "60"])
axc.set_yticks([0, 0.5, 1.0])
axc.set_yticklabels(["0", "50", "100"])
axc.minorticks_off()
vs.clean(axc)
axc.set_xlabel("Structure types, ranked", labelpad=1.0)
axc.set_ylabel("Units covered (%)", labelpad=1.0)
nloc = [x for x in sc if x["group"] == "OXA locus windows"][0]
nisl = [x for x in sc if x["group"] == "ARG islands"][0]
nsmp = [x for x in sc if x["group"] == "OXA locus windows (sampled)"][0]
for k, (lab, c, ls_, txt) in enumerate((("Islands", col("classD", "acquired"), "-", "Islands, %s types" % nisl["n_types"]), ("Locus", INK, "-", "Locus, %s types" % nloc["n_types"]),
                                         ("Sampled", INK, (0, (3.0, 1.6)), "Locus, %s windows" % nsmp["n_units"]))):
    yy = CYT - 10.2 + 3.2 * k
    fig.add_artist(__import__("matplotlib").lines.Line2D([CXL / PW, (CXL + 4.0) / PW], [1 - yy / H_MM, 1 - yy / H_MM], color=c, lw=1.0, ls=ls_, transform=fig.transFigure))
    fig.text((CXL + 5.5) / PW, 1 - yy / H_MM, txt, fontsize=vs.FS, color=INK, ha="left", va="center")
axc._mm = (CXL, CYT, CWD, CHT)
letter(axc, "e", dx=-11.0, dy=7.0)

out = vs.save(fig, "S8")
vs.write_stats("S8")
print("saved", out, "rows=%d (质粒 %d / 染色体 %d)" % (NR, n_pl, NR - n_pl))
