#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
S3 · 耐药性状对宿主谱系的依赖(v30: 原 S9; 内容与版面不变, 只改图号)(旧 F2 的 b、c 两个汇总面板, v13 起移到补充图; 主图 F2 改为逐基因组的树 + 气泡矩阵 + 来源单元图)。
a  每个性状: 淡带(置换零模型 95% 范围 / 项目自举 95% 区间)+ 饱和竖刻度(观测 / 估计)  ← SCI_FIGURE_RULES L0.3 明文替代字形(source=rule)
b  逐性状的载体按物种组的 100% 堆叠条, 与 a 同行序                                      ← 37963868 Fig. 1 b(行对齐 100% 堆叠条)
INPUT : 03_results/f2/{trait_rows,carrier_rows}.tsv(prep_f2.py)
OUTPUT: 04_figures/S3.pdf|png(DEV13=1 时写到 _dev13/)
分母: a 左 = 192 个宿主; a 右 = 1,054 个基因组(留出整个 BioProject 的物种预测); b = 1,319 个 PASS 基因组的载体。
"""
import collections, csv, json, os
import numpy as np
from matplotlib.patches import Rectangle
import vstyle as vs
from vstyle import INK, INK2, GREY, NA, PAL, col, OTHER, UNASSIG, ax_mm, letter, legend_block, sp_color, DRUG_COLOR, SYS_COLOR

PROJ, PW = vs.W, vs.W_MM
R = PROJ + "/03_results/f2"
H_MM = 143.0


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


trows = tsv(R + "/trait_rows.tsv")
crows = tsv(R + "/carrier_rows.tsv")
st = json.load(open(R + "/F2_stats.json"))
trows = [r for r in trows if r["kind"] == "AMR"]               # 区域性状(T4SS region · MOB region · Complete T4SS · Provirus)是可动系统的性状, 不在本图
fig = vs.fig_mm(H_MM)

# ───────── b / c 右块 ─────────
RX = 6.0
labw = 17.0
b1x, b1w = RX + labw + 1.0, 20.0
b2x, b2w = b1x + b1w + 3.0, 15.0
NCOL_W = 5.5                                                  # 载体数(每行)的列宽; c 的右端收到 165.5 mm, 免得 100 的刻度字压到页边
cxx, cw = b2x + b2w + 3.0 + NCOL_W, 165.5 - (b2x + b2w + 3.0 + NCOL_W)
ROWH = 7.2
RY = 22.0
nr = len(trows)
AM = sum(1 for r in trows if r["kind"] == "AMR")
H_B = nr * ROWH
H_C = AM * ROWH


def mk(x, w, h):
    ax = ax_mm(fig, x, RY, w, h)
    return ax


# b1: 观测改变数 vs 零模型范围
ax1 = mk(b1x, b1w, H_B)
xm = max(float(r["null_hi"]) for r in trows) * 1.08
for k, r in enumerate(trows):
    lo, hi, ob = float(r["null_lo"]), float(r["null_hi"]), float(r["obs_changes"])
    vs.band_tick_h(ax1, k, lo, hi, ob, vs.EFFECT_DARK, h=0.56, tick_h=0.84, alpha=0.40, lw=1.2)          # v29: 与 F2 b / S1 b / S2 b 同一个 band + tick(效应蓝); 原为灰带 + 黑刻度
ax1.set_xlim(0, xm)
ax1.set_ylim(nr - 0.5, -0.5)
ax1.set_yticks(range(nr))
ax1.set_yticklabels([r["trait"] for r in trows])
for tl_, r in zip(ax1.get_yticklabels(), trows):
    if r["kind"] == "AMR" and not r["trait"].startswith("OXA"):
        tl_.set_style("italic")
ax1.tick_params(axis="y", length=0, pad=1.5)
ax1.set_xticks([0, 30, 60])
vs.clean(ax1)
ax1.set_xlabel("Min. changes", labelpad=1.0)
b1ax = ax1

# b2: 留出整个 BioProject 的物种预测(淡带 = 项目自举区间, 刻度 = 估计)
ax2 = mk(b2x, b2w, H_C)
for k, r in enumerate(trows[:AM]):
    lo, hi, est = float(r["skill_lo"]), float(r["skill_hi"]), float(r["skill"])
    vs.band_tick_h(ax2, k, lo, hi, est, vs.EFFECT_DARK, h=0.56, tick_h=0.84, alpha=0.40, lw=1.2)
SK_LO = min(-0.05, float(np.floor((min(float(r["skill_lo"]) for r in trows[:AM]) - 0.005) * 100.0)) / 100.0)      # v29: 轴下界由数据定(原写死 -0.05, 4 个性状的 95% 区间下端 -0.06 ~ -0.12 被轴框截断)
assert all(float(r["skill_lo"]) >= SK_LO and float(r["skill_hi"]) <= 1.02 for r in trows[:AM]), "Brier skill 的 95% 区间被轴框裁掉"
ax2.set_xlim(SK_LO, 1.02)
ax2.set_ylim(AM - 0.5, -0.5)
ax2.set_yticks([])
ax2.set_xticks([0, 0.5, 1])
ax2.set_xticklabels(["0", "0.5", "1"])
vs.clean(ax2, left=False)
ax2.axvline(0, color=INK, lw=0.3, zorder=0)
ax2.set_xlabel("Brier skill", labelpad=1.0)

# c: 载体按物种组的 100% 堆叠
EXTRA = 1.9                                                   # 顶上留给「全部基因组」参照条的行数
ax3 = ax_mm(fig, cxx, RY - EXTRA * ROWH, cw, H_C + EXTRA * ROWH)
groups = ["Shewanella algae", "unassigned", "Shewanella xiamenensis", "Shewanella baltica", "Shewanella oncorhynchi", "Shewanella chilikensis", "Shewanella vesiculosa",
          "Shewanella indica", "Shewanella frigidimarina", "Shewanella putrefaciens", "Other species"]
cr = collections.defaultdict(dict)
for r in crows:
    cr[r["trait"]][r["group"]] = int(r["n_carriers"])
_bub = {r_["key"]: int(r_["n_genomes"]) for r_ in tsv(PROJ + "/03_results/f1r/bubble_rows.tsv")}
for _tr, _d in cr.items():                                    # v29: 载体构成每行的合计 = F2 b 右列的载体数(prep_f2.py 里对应的断言是 `... or True`, 恒真)
    if _tr != "All genomes":
        assert sum(_d.values()) == _bub[_tr], ("S3 b 的载体数与 F2 b 右列不一致", _tr, sum(_d.values()), _bub[_tr])
REFK = -1.35                                                  # 参照条的行位置(与第一个性状行之间留约 0.6 行的空隙)
for k, tr in [(REFK, "All genomes")] + [(k_, r_["trait"]) for k_, r_ in enumerate(trows[:AM])]:
    tot = sum(cr[tr].values())
    left = 0.0
    for g in groups:
        w = cr[tr].get(g, 0) / float(tot)
        if w > 0:
            ax3.add_patch(Rectangle((left, k - 0.36), w, 0.72, fc=sp_color(g) if g != "Other species" else OTHER, ec="none", lw=0))
        left += w
    ax3.text(-0.025, k, format(tot, ","), transform=ax3.get_yaxis_transform(), ha="right", va="center", fontsize=vs.FS, color=INK2)
ax3.text(0.0, -0.5 - EXTRA + 0.35, "All %s genomes" % format(sum(cr["All genomes"].values()), ","), transform=ax3.get_yaxis_transform(), ha="left", va="center", fontsize=vs.FS, color=INK)
ax3.set_xlim(0, 1)
ax3.set_ylim(AM - 0.5, -0.5 - EXTRA)
ax3.set_yticks([])
ax3.set_xticks([0, 0.5, 1])
ax3.set_xticklabels(["0", "50", "100"])
vs.clean(ax3, left=False)
ax3.set_xlabel("Share of carriers (%)", labelpad=1.0)
b1ax._mm = (b1x, RY, b1w, H_B)
ax3._mm = (cxx, RY - EXTRA * ROWH, cw, H_C + EXTRA * ROWH)
letter(b1ax, "a", dx=-labw - 5.0, dy=6.0)
letter(ax3, "b", dx=-1.0, dy=4.0)
vs.declare("a", "band+tick per trait: light band = null or interval, vertical tick = estimate")
vs.declare("b", "row-aligned 100% stacked bars")
# 三个面板的分母(<=5 词的纯数字标注, 写在各自的面板上方)
for ax, txt in ((ax1, "192 hosts"), (ax2, "1,054 genomes"), (ax3, "1,319 genomes")):
    ax.text(0.0 if ax is not ax1 else -0.0, 1.0 + 1.2 / (ax._mm[3] if hasattr(ax, "_mm") else H_C), txt, transform=ax.transAxes, ha="left", va="bottom", fontsize=vs.FS) if False else None
ax1.text(0.0, 1.02, "192 hosts", transform=ax1.transAxes, ha="left", va="bottom", fontsize=vs.FS)
ax2.text(-0.05 / 1.07, 1.02, "1,054 genomes", transform=ax2.transAxes, ha="left", va="bottom", fontsize=vs.FS)

# ───────── 图例 ─────────
axl = ax_mm(fig, 0, 0, PW, H_MM)
axl.set_xlim(0, PW)
axl.set_ylim(H_MM, 0)
axl.axis("off")
axl.set_zorder(-1)
ly = RY + H_B + 17.0
legend_block(axl, 5.0, ly, "Host species", [((g.replace("Shewanella ", "S. ") if g not in ("unassigned", "Other species") else ("Unassigned" if g == "unassigned" else g)), sp_color(g) if g != "Other species" else OTHER) for g in groups], ncol=3, col_w=33.0, row_h=3.1)

DEV = os.environ.get("DEV13") == "1"
out = vs.save(fig, "S3" if not DEV else "S3dev", outdir=None if not DEV else PROJ + "/_dev13")
if not DEV:
    vs.write_stats("S3")
print("saved", out)
