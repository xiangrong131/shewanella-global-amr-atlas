#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
S5 · OXA 座位在泛基因组里的位置(v30 合并: 原 S11 的 a + 原 S15 的 a → 现 a、b; 原 S11 的 b(宿主树 ↔ OXA 基因树对接, 767 个窗口)删去 —— 与 S4 c 同一个问题, 数字留在 S4 的图注里)。
a  座位邻域(±8 个基因)× 基因组的泛基因组分区矩阵(90 个座位逐行; 按分区着色, RGP 描边)                      ← 40593598 Fig. 5 A-matrix
b  四个物种各一条染色体: 灰带 = 每 50 kb 窗口里 persistent 基因的占比 · 条 = RGP · 刻度 = 耐药基因 · 三角 = OXA(色 = 谱系; 白 = 获得型)(同一比例尺 5.3 Mb)   ← 39885543 Fig. 4 B/C(沿参考染色体的基因组位置图)
INPUT : 03_results/f3asr/{tree_rooted.nwk}(叶序)· 03_results/f3pan/{locus_nbr, atlas_ref, atlas_win, atlas_rgp, atlas_arg}.tsv
OUTPUT: 04_figures/S5.pdf|png
元素名: a 的 a_cells / a_rgp / a_genes / a_labels 沿用原 S11; b 的 b_band / b_rgp / b_args 是原 S15 的 a_band / a_rgp / a_args 改字母(形态与出处不变)。
"""
import collections, csv, re
from matplotlib.patches import Rectangle, Polygon
from ete3 import Tree
import vstyle as vs
from vstyle import INK, INK2, NA, ax_mm, letter, legend_block, PARTITION_COLOR
from _pal import col

PROJ, PW = vs.W, vs.W_MM
R3, RP = PROJ + "/03_results/f3asr", PROJ + "/03_results/f3pan"
H_MM = 126.0


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


fig = vs.fig_mm(H_MM)
t = Tree(R3 + "/tree_rooted.nwk", format=1)
leaves = t.get_leaves()
leaf_order = {lf.name: i for i, lf in enumerate(leaves)}

# ═════════════════════ a: 座位邻域的泛基因组分区矩阵(原 S11 a) ═════════════════════
A_Y, A_W, A_H = 5.0, 100.0, 96.0
B_X, B_W = 3.0, 67.0
axa = ax_mm(fig, B_X, A_Y, B_W, A_H)
axa.set_xlim(0, B_W)
axa.set_ylim(A_H, 0)
axa.axis("off")
nbr = tsv(RP + "/locus_nbr.tsv")
by = collections.defaultdict(dict)
meta = {}
for r in nbr:
    k = (r["species"], r["accession"], r["focal"])
    by[k][int(r["offset"])] = r
    meta[k] = r
BLOCKS = [("Shewanella algae", "intrinsic"), ("Shewanella baltica", "intrinsic"), ("Shewanella putrefaciens", "intrinsic"), ("Shewanella xiamenensis", "intrinsic"), (None, "acquired")]
rows_by_block = []
for sp, kind in BLOCKS:
    ks = [k for k in by if (kind == "acquired") == meta[k]["group"].startswith("class D (acquired") and (sp is None or k[0] == sp)]
    ks.sort(key=lambda k: (leaf_order.get(k[1], 10 ** 6), k[2]))
    rows_by_block.append(ks)
assert sum(len(b) for b in rows_by_block) == len(by) == 90, (sum(len(b) for b in rows_by_block), len(by))
NB = 8
CW, RH, BGAP = 2.6, 0.86, 1.5
MX0, MY0 = 22.0, 12.0
y = MY0
block_y = []
for ks in rows_by_block:
    block_y.append((y, y + RH * len(ks)))
    y += RH * len(ks) + BGAP
Y_END = y - BGAP
rgp_cells, tot = [], collections.Counter()
for bi, ks in enumerate(rows_by_block):
    for ri, k in enumerate(ks):
        yy = block_y[bi][0] + ri * RH
        for off in range(-NB, NB + 1):
            r = by[k].get(off)
            if r is None:
                continue
            xx = MX0 + (off + NB) * CW
            axa.add_patch(Rectangle((xx, yy), CW, RH, fc=PARTITION_COLOR[r["partition"]] if r["partition"] in PARTITION_COLOR else NA, ec="none", zorder=2))
            if r["in_rgp"] == "1":
                rgp_cells.append((xx, yy))
            if bi < 4:
                tot[r["partition"]] += 1
for xx, yy in rgp_cells:
    axa.add_patch(Rectangle((xx, yy), CW, RH, fc="none", ec=INK, lw=0.3, zorder=4))
vs.declare("a_cells", "gene-neighbourhood by genome matrix coloured by pangenome partition")
vs.declare("a_rgp", "outline on cells inside predicted regions of genomic plasticity")
axa.add_patch(Rectangle((MX0 + NB * CW, MY0 - 0.6), CW, Y_END - MY0 + 1.2, fc="none", ec=INK, lw=0.5, zorder=5))
# 基因名(竖排在列上方): 名字由数据核对, 不手填 —— 该偏移上最常见的产物名在 >= 80% 的内在 D 类行里必须匹配
GENE_AT = {-5: ("gshB", r"^Glutathione synthetase"), -4: ("rsmE", r"^Ribosomal RNA small subunit methyltransferase E$"), -3: ("endA", r"deoxyribonuclease"), -2: ("sprT", r"SprT"),
           -1: ("pcp", r"^Peptidase C15"), 0: ("OXA", r"OXA|beta-lactamase")}
intr = [k for k in by if meta[k]["group"].startswith("class D (intrinsic")]
for off, (nm, pat) in GENE_AT.items():
    hit = sum(1 for k in intr if off in by[k] and re.search(pat, by[k][off]["product"]))
    assert hit >= 0.8 * len(intr), (off, nm, hit, len(intr))
    axa.text(MX0 + (off + NB + 0.5) * CW, MY0 - 1.4, nm, fontsize=vs.FS, rotation=90, ha="center", va="bottom", color=INK, style="italic" if nm != "OXA" else "normal")
vs.declare("a_genes", "conserved flank gene names above their columns")
for off in (-NB, -4, 4, NB):
    axa.text(MX0 + (off + NB + 0.5) * CW, Y_END + 1.6, "%+d" % off if off else "0", fontsize=vs.FS, ha="center", va="top", color=INK)
axa.text(MX0 + (NB + 0.5) * CW, Y_END + 5.0, "Gene position", fontsize=vs.FS, ha="center", va="top", color=INK)
SPN = {"Shewanella algae": "S. algae", "Shewanella baltica": "S. baltica", "Shewanella putrefaciens": "S. putrefaciens", "Shewanella xiamenensis": "S. xiamenensis"}
for bi, ((sp, kind), ks) in enumerate(zip(BLOCKS, rows_by_block)):
    yc = (block_y[bi][0] + block_y[bi][1]) / 2.0
    if sp:
        axa.text(MX0 - 1.2, yc - 1.4, SPN[sp], fontsize=vs.FS, ha="right", va="center", color=INK, style="italic")
        axa.text(MX0 - 1.2, yc + 1.6, "n = %d" % len(ks), fontsize=vs.FS, ha="right", va="center", color=INK2)
    else:
        axa.text(MX0 - 1.2, yc - 1.4, "Acquired OXA", fontsize=vs.FS, ha="right", va="center", color=INK)
        axa.text(MX0 - 1.2, yc + 1.6, "n = %d" % len(ks), fontsize=vs.FS, ha="right", va="center", color=INK2)
vs.declare("a_labels", "block labels with genome counts")
flank_c = collections.Counter()
for ks in rows_by_block[:4]:
    for k in ks:
        for off in range(-NB, NB + 1):
            if off != 0 and off in by[k]:
                flank_c[by[k][off]["partition"]] += 1
pers_frac = flank_c["persistent"] / float(sum(flank_c.values()))
axa._mm = (B_X, A_Y, B_W, A_H)
letter(axa, "a", dx=-1.0, dy=-1.0)

# ═════════════════════ b: 四个物种各一条染色体(原 S15 a; 版面缩到右侧 90 mm) ═════════════════════
LCOL = {"OXA-48-like": col("classD", "OXA-48fam"), "OXA-55-like": col("classD", "OXA-55fam"), "OXA-548-like": col("classD", "OXA-548fam"), "OXA-900-like": col("classD", "putrefaciens")}
LIN_OF = {"Shewanella algae": "OXA-55-like", "Shewanella baltica": "OXA-548-like", "Shewanella putrefaciens": "OXA-900-like", "Shewanella xiamenensis": "OXA-48-like"}
BX0, BW_, BA_Y, BA_H = 74.0, 96.0, A_Y, A_H
axb = ax_mm(fig, BX0, BA_Y, BW_, BA_H)
axb.set_xlim(BX0, BX0 + BW_)
axb.set_ylim(BA_H, 0)
axb.axis("off")
aref = {r["species"]: r for r in tsv(RP + "/atlas_ref.tsv")}
awin = collections.defaultdict(list)
for r in tsv(RP + "/atlas_win.tsv"):
    awin[r["species"]].append(r)
argp = collections.defaultdict(list)
for r in tsv(RP + "/atlas_rgp.tsv"):
    argp[r["species"]].append(r)
aarg = collections.defaultdict(list)
for r in tsv(RP + "/atlas_arg.tsv"):
    aarg[r["species"]].append(r)
LX0, LX1 = BX0 + 2.0, BX0 + BW_ - 2.0
MB = 5.3e6
scx = (LX1 - LX0) / MB
BH, BTOP = 22.0, 1.5
n_tri = n_tick = n_rgp = 0
for bi, sp in enumerate(["Shewanella algae", "Shewanella baltica", "Shewanella putrefaciens", "Shewanella xiamenensis"]):
    y0 = BTOP + bi * BH
    L = int(aref[sp]["length"])
    axb.text(LX0, y0 + 1.4, SPN[sp], fontsize=vs.FS, ha="left", va="center", color=INK, style="italic")
    base = y0 + 14.0
    xs_, hs_ = [], []
    for w in awin[sp]:
        x0, x1 = LX0 + int(w["start"]) * scx, LX0 + int(w["end"]) * scx
        xs_ += [x0, x1]
        hs_ += [float(w["frac_persistent"])] * 2
    axb.fill_between(xs_, [base] * len(xs_), [base - 4.6 * h for h in hs_], color=PARTITION_COLOR["persistent"], lw=0, zorder=1)
    axb.plot([LX0, LX0 + L * scx], [base, base], color=INK, lw=0.5, zorder=3, solid_capstyle="butt")
    for r in argp[sp]:
        x0, x1 = LX0 + int(r["start"]) * scx, LX0 + int(r["stop"]) * scx
        axb.add_patch(Rectangle((x0, base + 0.6), max(x1 - x0, 0.25), 2.2, fc=PARTITION_COLOR["shell"], ec="none", zorder=3))
        n_rgp += 1
    for r in aarg[sp]:
        xc = LX0 + (int(r["start"]) + int(r["stop"])) / 2.0 * scx
        if r["group"].startswith("class D"):
            lin = LCOL[LIN_OF[sp]] if r["group"].startswith("class D (intrinsic") else "white"
            axb.add_patch(Polygon([(xc, base - 0.2), (xc - 1.5, base - 4.2), (xc + 1.5, base - 4.2)], closed=True, fc=lin, ec=INK, lw=0.4, zorder=5))
            n_tri += 1
        else:
            axb.plot([xc, xc], [base - 0.1, base - 4.6], color=INK, lw=0.6, zorder=4)
            n_tick += 1
vs.declare("b_band", "persistent-gene fraction band along each chromosome")
vs.declare("b_rgp", "predicted regions of genomic plasticity as bars under the chromosome")
vs.declare("b_args", "resistance genes as ticks and the OXA gene as a triangle")
ybar = BTOP + 4 * BH + 0.4
axb.plot([LX0, LX0 + 1e6 * scx], [ybar, ybar], color=INK, lw=0.8, solid_capstyle="butt")
axb.text(LX0 + 0.5e6 * scx, ybar + 0.8, "1 Mb", fontsize=vs.FS, ha="center", va="top")
axb._mm = (BX0, BA_Y, BW_, BA_H)
letter(axb, "b", dx=0.5, dy=-1.0)
print("S5 b: %d 个 RGP, %d 个耐药基因刻度, %d 个 D 类三角" % (n_rgp, n_tick, n_tri))

# ═════════════════════ 图例 ═════════════════════
LEG_Y = 110.0
axl = ax_mm(fig, 0, LEG_Y, PW, H_MM - LEG_Y)
axl.set_xlim(0, PW)
axl.set_ylim(H_MM - LEG_Y, 0)
axl.axis("off")
axl.set_zorder(-1)
legend_block(axl, 1.5, 0.0, "Partition (a)", [("Persistent", PARTITION_COLOR["persistent"]), ("Shell", PARTITION_COLOR["shell"]), ("Cloud", PARTITION_COLOR["cloud"])], ncol=1, col_w=14.0, row_h=3.0)
yy = 3.1 + 3.0 * 3 + 0.2
axl.add_patch(Rectangle((1.5, yy - 1.0), 2.3, 2.3, fc="none", ec=INK, lw=0.3))
axl.text(1.5 + 3.3, yy + 0.2, "In RGP", fontsize=vs.FS, ha="left", va="center")
legend_block(axl, 50.0, 0.0, "Track (b)", [("Persistent fraction", PARTITION_COLOR["persistent"]), ("RGP", PARTITION_COLOR["shell"])], ncol=1, col_w=40.0, row_h=3.0, tgap=1.25)
legend_block(axl, 100.0, 0.0, "Genes (b)", [("OXA, intrinsic", LCOL["OXA-55-like"], "^"), ("OXA, acquired-type", "white", "^"), ("Other resistance gene", INK, "|")], ncol=1, col_w=40.0, row_h=3.0, tgap=1.25)

out = vs.save(fig, "S5")
vs.write_stats("S5")
print("saved", out, "H=%.1f" % H_MM)
