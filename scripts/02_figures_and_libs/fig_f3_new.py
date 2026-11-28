#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
F3 · D 类酶(OXA)座位是垂直遗传的核心位点, 不在岛上: 全队列树上的等位演化 · 座位邻域的泛基因组分区 · 宿主树与 OXA 基因树的对接 · 染色体上的 RGP 与耐药基因。
INPUT : 03_results/f3asr/{tree_rooted.nwk, tip_states.tsv, asr_changes.tsv, asr_summary.json}(prep_cohort_asr.py) · 03_results/f6/matrix_cols.tsv(每个基因组获得性耐药数)
        03_results/f3pan/{locus_nbr, atlas_ref, atlas_win, atlas_rgp, atlas_arg, arg_pan_null}.tsv · pan_summary.json(prep_panrgp_parse.py)
        03_results/f3cophylo/{tangle_host_segs, tangle_gene_segs, tangle_tips}.tsv · tangle_summary.json · gene_congruence.tsv(prep_cophylo_tangle.py, prep_locus_cophylo.py)

形态出处(开过图; 登记见 PANEL_REFS.tsv):
  a 圆形系统发育树 + 同心环(物种 / 位点等位 / 获得性耐药数)+ 祖先状态重建的改变点    ← 40610423 Fig. 1(圆形树 + 同心环)· 祖先状态改变点 ← 登记的 ASR 来源
  b 基因邻域 × 基因组的泛基因组分区矩阵(按分区着色, RGP 描边)                       ← 泛基因组 tile plot / 邻域矩阵 ← 登记的 pangenome 来源
  c 宿主树 ↔ 基因树对接图(tanglegram, 物种着色连线)                                   ← 登记的 co-phylogeny 来源
  d 染色体基因组图谱: persistent 占比带 + RGP 条 + 耐药基因刻度                         ← 登记的 genome-atlas 来源
"""
import collections, csv, json, math
import numpy as np
from matplotlib.collections import LineCollection, PatchCollection
from matplotlib.patches import Wedge, Rectangle, Polygon
import matplotlib.patheffects as pe
from ete3 import Tree
import vstyle as vs
from vstyle import INK, INK2, GREY, NA, ax_mm, letter, legend_block, sp_color, OTHER, UNASSIG, LOCUS_COLOR, PARTITION_COLOR
from _pal import PAL, col

PROJ, PW = vs.W, vs.W_MM
R3, RC, RP = PROJ + "/03_results/f3asr", PROJ + "/03_results/f3cophylo", PROJ + "/03_results/f3pan"
H_MM = 194.0
HALO = [pe.withStroke(linewidth=1.6, foreground="white")]


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


fig = vs.fig_mm(H_MM)
asr = json.load(open(R3 + "/asr_summary.json"))
ST_COLOR = {"OXA-55-like": col("classD", "OXA-55fam"), "OXA-48-like": col("classD", "OXA-48fam"), "OXA-548-like": col("classD", "OXA-548fam"), "OXA-900-like": col("classD", "putrefaciens"),
            "adhesin": LOCUS_COLOR["alt cargo"], "empty": col("grey", "Unknown"), "other": INK2, "untyped": "white"}
ST_LABEL = {"OXA-55-like": "OXA-55-like", "OXA-48-like": "OXA-48-like", "OXA-548-like": "OXA-548-like", "OXA-900-like": "OXA-900-like", "adhesin": "Adhesin", "empty": "Empty site", "other": "Other",
            "untyped": "Not typed"}
ST_ORDER = ["OXA-55-like", "OXA-48-like", "OXA-548-like", "OXA-900-like", "adhesin", "empty", "other", "untyped"]

# ═════════════════════ a: 全队列圆形树 ═════════════════════
A_Y, A_W, A_H = 5.0, 100.0, 96.0
axa = ax_mm(fig, 0, A_Y, A_W, A_H)
axa.set_xlim(0, A_W)
axa.set_ylim(0, A_H)
axa.set_aspect("equal")
axa.axis("off")
CX, CY = 50.0, 47.5
t = Tree(R3 + "/tree_rooted.nwk", format=1)
tips = {r["accession"]: r for r in tsv(R3 + "/tip_states.tsv")}
chg = tsv(R3 + "/asr_changes.tsv")
leaves = t.get_leaves()
n = len(leaves)
leaf_order = {lf.name: i for i, lf in enumerate(leaves)}
GAP = 44.0
ang = {}
for i, lf in enumerate(leaves):
    ang[lf] = math.radians(90.0 + GAP / 2.0 + (360.0 - GAP) * (i + 0.5) / n)
for nd in t.traverse("postorder"):
    if not nd.is_leaf():
        ang[nd] = 0.5 * (ang[nd.children[0]] + ang[nd.children[-1]])
height = {}
for nd in t.traverse("postorder"):
    height[nd] = 0.0 if nd.is_leaf() else max(height[c] + c.dist for c in nd.children)
Hroot = height[t]
R_TIP = 29.0
rad = {nd: R_TIP * (1.0 - (height[nd] / Hroot) ** 0.45) for nd in t.traverse()}
segs = []
for nd in t.traverse():
    if nd.is_leaf():
        continue
    a0, a1 = ang[nd.children[0]], ang[nd.children[-1]]
    th = np.linspace(a0, a1, max(2, int(abs(a1 - a0) / 0.02) + 2))
    segs.append(np.column_stack([CX + rad[nd] * np.cos(th), CY + rad[nd] * np.sin(th)]))
    for c in nd.children:
        segs.append(np.array([[CX + rad[nd] * np.cos(ang[c]), CY + rad[nd] * np.sin(ang[c])], [CX + rad[c] * np.cos(ang[c]), CY + rad[c] * np.sin(ang[c])]]))
axa.add_collection(LineCollection(segs, colors=INK, linewidths=0.25, capstyle="butt", zorder=2))
vs.declare("a_tree", "circular phylogeny with concentric annotation rings")


def species_group(s):
    return s if s in PAL["species"] and s != "unassigned" else ("unassigned" if s == "unassigned" else "Other species")


acq = {r["accession"]: int(r["n_acquired"]) for r in tsv(PROJ + "/03_results/f6/matrix_cols.tsv")}
LOAD_BINS = [("0", 0, 0), ("1–2", 1, 2), ("3–5", 3, 5), ("≥6", 6, 10 ** 6)]
LOAD_COLOR = [vs.SEQ_CMAP(0.0), vs.SEQ_CMAP(0.45), vs.SEQ_CMAP(0.75), vs.SEQ_CMAP(1.0)]


def load_color(a):
    k = acq.get(a, 0)
    for (lab, lo, hi), c in zip(LOAD_BINS, LOAD_COLOR):
        if lo <= k <= hi:
            return c


RING_W, RING_GAP = 2.4, 0.4
r0 = R_TIP + 1.2
rings = [("Species", lambda a: sp_color(species_group(tips[a]["species"]))), ("Locus allele", lambda a: ST_COLOR[tips[a]["state"]]), ("Acquired ARGs", load_color)]
d_half = (360.0 - GAP) / n / 2.0
for k, (nm, fn) in enumerate(rings):
    r_in = r0 + k * (RING_W + RING_GAP)
    patches, colors = [], []
    for lf in leaves:
        th = math.degrees(ang[lf])
        patches.append(Wedge((CX, CY), r_in + RING_W, th - d_half, th + d_half, width=RING_W))
        colors.append(fn(lf.name))
    axa.add_collection(PatchCollection(patches, facecolors=colors, edgecolors=colors, linewidths=0.25, zorder=3))
    axa.text(CX, CY + r_in + RING_W / 2.0, nm, fontsize=vs.FS, ha="center", va="center", color=INK, zorder=6)
vs.declare("a_rings", "three concentric rings: species, locus allele, acquired resistance genes")
# 祖先状态重建的改变点: 新状态的最近共同祖先节点处一个点, 颜色 = 变到的状态; 大点 = 该枝下 >= 20 个 tip
for r in chg:
    nd = t.get_common_ancestor(r["tip_a"], r["tip_b"]) if r["tip_a"] != r["tip_b"] else (t & r["tip_a"])
    big = int(r["n_tips_below"]) >= 20
    axa.scatter([CX + rad[nd] * math.cos(ang[nd])], [CY + rad[nd] * math.sin(ang[nd])], s=(15 if big else 5), color=ST_COLOR[r["to"]], edgecolors=INK, linewidths=0.4, zorder=5)
vs.declare("a_asr", "ancestral-state change points on the tree")
# 图例: 改变点大小
lx, ly = 77.0, 9.0
axa.text(lx, ly + 7.0, "Allele changes", fontsize=vs.FS, fontweight="bold", ha="left", va="center")
axa.scatter([lx + 1.2], [ly + 3.6], s=15, color="white", edgecolors=INK, linewidths=0.4, zorder=5)
axa.text(lx + 3.6, ly + 3.6, "Clade ≥ 20 tips", fontsize=vs.FS, ha="left", va="center")
axa.scatter([lx + 1.2], [ly + 0.6], s=5, color="white", edgecolors=INK, linewidths=0.4, zorder=5)
axa.text(lx + 3.6, ly + 0.6, "Clade < 20 tips", fontsize=vs.FS, ha="left", va="center")
tot_changes = asr["observed_changes"]
axa.text(1.0, 8.0, "%d changes in %s genomes" % (tot_changes, format(asr["n_typed"], ",")), fontsize=vs.FS, ha="left", va="center")
axa.text(1.0, 4.6, "Shuffled tips: %d–%d" % (asr["null_lo"], asr["null_hi"]), fontsize=vs.FS, ha="left", va="center")
axa._mm = (0, A_Y, A_W, A_H)
letter(axa, "a", dx=0.5, dy=-1.0)

# ═════════════════════ b: 座位邻域的泛基因组分区矩阵 ═════════════════════
B_X, B_W = 103.0, 67.0
axb = ax_mm(fig, B_X, A_Y, B_W, A_H)
axb.set_xlim(0, B_W)
axb.set_ylim(A_H, 0)
axb.axis("off")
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
            axb.add_patch(Rectangle((xx, yy), CW, RH, fc=PARTITION_COLOR[r["partition"]] if r["partition"] in PARTITION_COLOR else NA, ec="none", zorder=2))
            if r["in_rgp"] == "1":
                rgp_cells.append((xx, yy))
            if bi < 4:
                tot[r["partition"]] += 1
for xx, yy in rgp_cells:
    axb.add_patch(Rectangle((xx, yy), CW, RH, fc="none", ec=INK, lw=0.3, zorder=4))
vs.declare("b_cells", "gene-neighbourhood by genome matrix coloured by pangenome partition")
vs.declare("b_rgp", "outline on cells inside predicted regions of genomic plasticity")
axb.add_patch(Rectangle((MX0 + NB * CW, MY0 - 0.6), CW, Y_END - MY0 + 1.2, fc="none", ec=INK, lw=0.5, zorder=5))
# 基因名(竖排在列上方): 名字由数据核对, 不手填 —— 该偏移上最常见的产物名在 >= 80% 的内在 D 类行里必须匹配
import re
GENE_AT = {-5: ("gshB", r"^Glutathione synthetase"), -4: ("rsmE", r"^Ribosomal RNA small subunit methyltransferase"), -3: ("endA", r"deoxyribonuclease"), -2: ("sprT", r"SprT"),
           -1: ("pcp", r"^Peptidase C15"), 0: ("OXA", r"OXA|beta-lactamase")}
intr = [k for k in by if meta[k]["group"].startswith("class D (intrinsic")]
for off, (nm, pat) in GENE_AT.items():
    hit = sum(1 for k in intr if off in by[k] and re.search(pat, by[k][off]["product"]))
    assert hit >= 0.8 * len(intr), (off, nm, hit, len(intr))
    axb.text(MX0 + (off + NB + 0.5) * CW, MY0 - 1.4, nm, fontsize=vs.FS, rotation=90, ha="center", va="bottom", color=INK, style="italic" if nm != "OXA" else "normal")
vs.declare("b_genes", "conserved flank gene names above their columns")
for off in (-NB, -4, 4, NB):
    axb.text(MX0 + (off + NB + 0.5) * CW, Y_END + 1.6, "%+d" % off if off else "0", fontsize=vs.FS, ha="center", va="top", color=INK)
axb.text(MX0 + (NB + 0.5) * CW, Y_END + 5.0, "Gene position", fontsize=vs.FS, ha="center", va="top", color=INK)
SPN = {"Shewanella algae": "S. algae", "Shewanella baltica": "S. baltica", "Shewanella putrefaciens": "S. putrefaciens", "Shewanella xiamenensis": "S. xiamenensis"}
for bi, ((sp, kind), ks) in enumerate(zip(BLOCKS, rows_by_block)):
    yc = (block_y[bi][0] + block_y[bi][1]) / 2.0
    if sp:
        axb.text(MX0 - 1.2, yc - 1.4, SPN[sp], fontsize=vs.FS, ha="right", va="center", color=INK, style="italic")
        axb.text(MX0 - 1.2, yc + 1.6, "n = %d" % len(ks), fontsize=vs.FS, ha="right", va="center", color=INK2)
    else:
        axb.text(MX0 - 1.2, yc - 1.4, "Acquired OXA", fontsize=vs.FS, ha="right", va="center", color=INK)
        axb.text(MX0 - 1.2, yc + 1.6, "n = %d" % len(ks), fontsize=vs.FS, ha="right", va="center", color=INK2)
vs.declare("b_labels", "block labels with genome counts")
pers_frac = tot["persistent"] / float(sum(tot.values()))
axb.text(B_W - 0.2, 1.2, "%.0f%% persistent cells" % (100 * pers_frac), fontsize=vs.FS, ha="right", va="center", color=INK)
axb._mm = (B_X, A_Y, B_W, A_H)
letter(axb, "b", dx=-1.0, dy=-1.0)

# ═════════════════════ c: 宿主树 ↔ OXA 基因树对接 ═════════════════════
C_Y, C_W, C_H = 108.0, 104.0, 64.0
axc = ax_mm(fig, 0, C_Y, C_W, C_H)
axc.set_xlim(0, C_W)
axc.set_ylim(C_H, 0)
axc.axis("off")
hseg = tsv(RC + "/tangle_host_segs.tsv")
gseg = tsv(RC + "/tangle_gene_segs.tsv")
ttips = tsv(RC + "/tangle_tips.tsv")
NT = len(ttips)
TOPM, YSPAN = 1.5, 57.0
yscale = YSPAN / (NT - 1)
HX0, HX1 = 1.0, 27.0
GX0, GX1 = 83.0, 57.0                                              # 基因树镜像: 根在右, tip 在左(x = 57)
hs, gs = [], []
for r in hseg:
    x0, y0, x1, y1 = float(r["x0"]), float(r["y0"]), float(r["x1"]), float(r["y1"])
    hs.append([(HX0 + x0 * (HX1 - HX0), TOPM + y0 * yscale), (HX0 + x1 * (HX1 - HX0), TOPM + y1 * yscale)])
for r in gseg:
    x0, y0, x1, y1 = float(r["x0"]), float(r["y0"]), float(r["x1"]), float(r["y1"])
    gs.append([(GX0 + x0 * (GX1 - GX0), TOPM + y0 * yscale), (GX0 + x1 * (GX1 - GX0), TOPM + y1 * yscale)])
axc.add_collection(LineCollection(hs, colors=INK2, linewidths=0.25, capstyle="butt", zorder=2))
axc.add_collection(LineCollection(gs, colors=INK2, linewidths=0.25, capstyle="butt", zorder=2))
vs.declare("c_trees", "host tree and gene tree drawn as mirrored phylograms")
conn_ok, conn_bad = [], []
for r in ttips:
    seg = [(HX1, TOPM + int(r["y_host"]) * yscale), (GX1, TOPM + int(r["y_gene"]) * yscale)]
    (conn_bad if r["oxa_nn_discordant"] == "1" else conn_ok).append((seg, sp_color(species_group(r["species"]))))
axc.add_collection(LineCollection([s for s, _ in conn_ok], colors=[c for _, c in conn_ok], linewidths=0.25, zorder=3))
axc.add_collection(LineCollection([s for s, _ in conn_bad], colors=INK, linewidths=0.6, zorder=4))
vs.declare("c_links", "tip-to-tip connecting lines coloured by species; discordant tips in black")
tsum = json.load(open(RC + "/tangle_summary.json"))
gc = {r["gene"]: r for r in tsv(RC + "/gene_congruence.tsv")}
flank = [g for g in gc if g != "OXA"]
rho_lo, rho_hi = min(float(gc[g]["rho_all"]) for g in flank), max(float(gc[g]["rho_all"]) for g in flank)
cr = tsum["cross_by_gene"]
cr_lo, cr_hi = min(cr[g] for g in flank), max(cr[g] for g in flank)
axc.text(HX0, C_H - 1.0, "Host tree", fontsize=vs.FS, ha="left", va="bottom", color=INK, path_effects=HALO)
axc.text(GX0, C_H - 1.0, "OXA gene tree", fontsize=vs.FS, ha="right", va="bottom", color=INK, path_effects=HALO)
TX = 85.5
for k_, (tt, bold) in enumerate([("Host–OXA ρ", 1), ("%.2f" % float(gc["OXA"]["rho_all"]), 0), ("Flank genes ρ", 1), ("%.2f–%.2f" % (rho_lo, rho_hi), 0), ("Crossings (k)", 1),
                                 ("OXA %.1f" % (cr["OXA"] / 1000.0), 0), ("Flank %.1f–%.1f" % (cr_lo / 1000.0, cr_hi / 1000.0), 0), ("Discordant", 1), ("%d tips" % tsum["n_oxa_discordant"], 0),
                                 ("%d OXA-only" % tsum["n_oxa_only"], 0)]):
    axc.text(TX, 3.0 + 3.35 * k_ + sum(1.6 for j in (2, 4, 7) if k_ >= j), tt, fontsize=vs.FS, fontweight="bold" if bold else "normal", ha="left", va="center")
vs.declare("c_numbers", "numeric read-out beside the tanglegram")
axc._mm = (0, C_Y, C_W, C_H)
letter(axc, "c", dx=0.5, dy=-1.0)

# ═════════════════════ d: 染色体基因组图谱 ═════════════════════
D_X, D_W = 108.0, 62.0
axd = ax_mm(fig, D_X, C_Y, D_W, C_H)
axd.set_xlim(0, D_W)
axd.set_ylim(C_H, 0)
axd.axis("off")
aref = {r["species"]: r for r in tsv(RP + "/atlas_ref.tsv")}
awin = collections.defaultdict(list)
for r in tsv(RP + "/atlas_win.tsv"):
    awin[r["species"]].append(r)
argp = collections.defaultdict(list)
for r in tsv(RP + "/atlas_rgp.tsv"):
    argp[r["species"]].append(r)
aarg = collections.defaultdict(list)
LIN_OF = {"Shewanella algae": "OXA-55-like", "Shewanella baltica": "OXA-548-like", "Shewanella putrefaciens": "OXA-900-like", "Shewanella xiamenensis": "OXA-48-like"}
for r in tsv(RP + "/atlas_arg.tsv"):
    aarg[r["species"]].append(r)
LX0, LX1 = 1.0, 61.0
MB = 5.3e6
scx = (LX1 - LX0) / MB
BH, BTOP = 14.2, 1.5
for bi, sp in enumerate(["Shewanella algae", "Shewanella baltica", "Shewanella putrefaciens", "Shewanella xiamenensis"]):
    y0 = BTOP + bi * BH
    L = int(aref[sp]["length"])
    axd.text(LX0, y0 + 1.2, SPN[sp], fontsize=vs.FS, ha="left", va="center", color=INK, style="italic")
    base = y0 + 9.2
    # persistent 占比带: 高度 3.4 mm * 占比, 以基线为底
    xs_, hs_ = [], []
    for w in awin[sp]:
        x0, x1 = LX0 + int(w["start"]) * scx, LX0 + int(w["end"]) * scx
        xs_ += [x0, x1]
        hs_ += [float(w["frac_persistent"])] * 2
    axd.fill_between(xs_, [base] * len(xs_), [base - 3.4 * h for h in hs_], color=PARTITION_COLOR["persistent"], lw=0, zorder=1)
    axd.plot([LX0, LX0 + L * scx], [base, base], color=INK, lw=0.5, zorder=3, solid_capstyle="butt")
    for r in argp[sp]:
        x0, x1 = LX0 + int(r["start"]) * scx, LX0 + int(r["stop"]) * scx
        axd.add_patch(Rectangle((x0, base + 0.5), max(x1 - x0, 0.25), 1.6, fc=INK2, ec="none", zorder=3))
    for r in aarg[sp]:
        xc = LX0 + (int(r["start"]) + int(r["stop"])) / 2.0 * scx
        if r["group"].startswith("class D"):
            lin = ST_COLOR[LIN_OF[sp]] if r["group"].startswith("class D (intrinsic") else "white"
            axd.add_patch(Polygon([(xc, base - 0.2), (xc - 1.3, base - 3.2), (xc + 1.3, base - 3.2)], closed=True, fc=lin, ec=INK, lw=0.4, zorder=5))
        else:
            axd.plot([xc, xc], [base - 0.1, base - 3.4], color=INK, lw=0.6, zorder=4)
# 直接图例(第一行右侧的空白处)
ky = BTOP + 1.2
axd.add_patch(Polygon([(26.0, ky + 1.4), (24.7, ky - 1.4), (27.3, ky - 1.4)], closed=True, fc=ST_COLOR["OXA-55-like"], ec=INK, lw=0.4))
axd.text(28.4, ky, "OXA", fontsize=vs.FS, ha="left", va="center")
axd.add_patch(Polygon([(38.0, ky + 1.4), (36.7, ky - 1.4), (39.3, ky - 1.4)], closed=True, fc="white", ec=INK, lw=0.4))
axd.text(40.4, ky, "OXA acq.", fontsize=vs.FS, ha="left", va="center")
axd.plot([53.0, 53.0], [ky - 1.4, ky + 1.4], color=INK, lw=0.6)
axd.text(54.2, ky, "ARG", fontsize=vs.FS, ha="left", va="center")
axd.add_patch(Rectangle((42.0, BTOP + 4.0), 3.0, 1.2, fc=INK2, ec="none"))
axd.text(46.2, BTOP + 4.6, "RGP", fontsize=vs.FS, ha="left", va="center")
vs.declare("d_band", "persistent-gene fraction band along each chromosome")
vs.declare("d_rgp", "predicted regions of genomic plasticity as bars under the chromosome")
vs.declare("d_args", "resistance genes as ticks and the OXA gene as a triangle")
# 比例尺
ybar = BTOP + 4 * BH + 0.4
axd.plot([LX0, LX0 + 1e6 * scx], [ybar, ybar], color=INK, lw=0.8, solid_capstyle="butt")
axd.text(LX0 + 0.5e6 * scx, ybar + 0.8, "1 Mb", fontsize=vs.FS, ha="center", va="top")
nl = {(r["group"], r["location"]): r for r in tsv(RP + "/arg_pan_null.tsv")}
o = nl[("class D (intrinsic lineage)", "chromosome")]
a_ = nl[("other AMR", "chromosome")]
axd.text(LX1, ybar + 0.8, "OXA in RGP: %s/%s (exp. %.1f)" % (o["obs_in_rgp"], o["n"], float(o["exp_in_rgp"])), fontsize=vs.FS, ha="right", va="top", color=INK)
axd.text(LX1, ybar + 4.0, "ARGs in RGP: %s/%s (exp. %.1f)" % (a_["obs_in_rgp"], a_["n"], float(a_["exp_in_rgp"])), fontsize=vs.FS, ha="right", va="top", color=INK)
vs.declare("d_numbers", "observed versus matched-random counts in the panel")
axd._mm = (D_X, C_Y, D_W, C_H)
letter(axd, "d", dx=-1.0, dy=-1.0)

# ═════════════════════ 图例带 ═════════════════════
LEG_Y = 175.0
axl = ax_mm(fig, 0, LEG_Y, PW, H_MM - LEG_Y)
axl.set_xlim(0, PW)
axl.set_ylim(H_MM - LEG_Y, 0)
axl.axis("off")
axl.set_zorder(-1)
sp_present = collections.Counter(species_group(tips[a]["species"]) for a in tips)
sp_items = [(s.replace("Shewanella ", "S. "), sp_color(s)) for s in PAL["species"] if s != "unassigned" and sp_present.get(s)]
sp_items += [("Unassigned", UNASSIG), ("Other species", OTHER)]
legend_block(axl, 1.5, 0.0, "Species", sp_items, ncol=3, col_w=25.5, row_h=3.0)
legend_block(axl, 76.0, 0.0, "Locus allele (tips)", [("%s (%d)" % (ST_LABEL[s_], sum(1 for a in tips if tips[a]["state"] == s_)), ST_COLOR[s_]) for s_ in ST_ORDER], ncol=2, col_w=28.0, row_h=3.0)
legend_block(axl, 129.0, 0.0, "Acquired ARGs", [(lab, c) for (lab, _, _), c in zip(LOAD_BINS, LOAD_COLOR)], ncol=1, col_w=14.0, row_h=3.0)
legend_block(axl, 152.0, 0.0, "Partition", [("Persistent", PARTITION_COLOR["persistent"]), ("Shell", PARTITION_COLOR["shell"]), ("Cloud", PARTITION_COLOR["cloud"])], ncol=1, col_w=14.0, row_h=3.0)
axl.add_patch(Rectangle((104.0, 11.2), 2.3, 2.3, fc="none", ec=INK, lw=0.3))                   # 「未分型」白色色块补描边
yy = 3.1 + 3.0 * 3 + 0.2
axl.add_patch(Rectangle((152.0, yy - 1.0), 2.3, 2.3, fc="none", ec=INK, lw=0.3))
axl.text(152.0 + 3.3, yy + 0.2, "In RGP", fontsize=vs.FS, ha="left", va="center")
out = vs.save(fig, "F3")
vs.write_stats("F3")
print("saved", out, "H=%.1f" % H_MM)
