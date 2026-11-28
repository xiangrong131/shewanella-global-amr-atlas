#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
S10 (v30: 原 S17; v13 起为 F6, v20 起降为补充图; 内容与版面不变, 只改图号) · 耐药基因的载体是什么: IncC 质粒树(本属质粒与肠杆菌科 IncC 质粒的关系)· 质粒的接合/复制子/耐药特征 · 带耐药基因的接合元件(ICE 与质粒接合系统)的结构比较。
INPUT : 03_results/f5net/{pl_nodes, pl_features}.tsv · pl_stats.json · pl_features.json(prep_plasmid_net.py, prep_plasmid_features.py) · 03_results/f5net/incc/{tree.nwk, tips.tsv, stats.json}(prep_incc_tree.py)
        03_results/f5ice/{ice_rows, ice_genes, ice_links}.tsv · ice_stats.json(prep_ice_maps.py)

形态出处(开过图; 登记见 PANEL_REFS.tsv):
  a IncC 社区 156 条质粒的 Mash 邻接树(圆形)+ 两圈(宿主目 · 本队列耐药类别数)           ← 37872141 Fig. 2 a(圆形树 + 同心环)
  b 质粒 × 特征矩阵(复制子 / 松弛酶 / MPF / 耐药药物类), 行按 Mash 社区排序                 ← 39345727 Fig. 2 a
  c 接合元件基因图 + 相邻行同源带                                                          ← 40675954 Fig. 3 c
"""
import collections, csv, json, math
import numpy as np
from matplotlib.patches import Circle, Rectangle, Polygon
import matplotlib.patheffects as pe
import vstyle as vs
import genemap
from vstyle import INK, INK2, GREY, NA, ax_mm, letter, legend_block, DRUG_COLOR, DRUG_ORDER, DRUG_LABEL, CONTEXT_COLOR, COMP_COLOR
from _pal import PAL, col

PROJ, PW = vs.W, vs.W_MM
R = PROJ + "/03_results/f5net"
HALO = [pe.withStroke(linewidth=1.6, foreground="white")]


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


nodes = tsv(R + "/pl_nodes.tsv")
feat = tsv(R + "/pl_features.tsv")
pst = json.load(open(R + "/pl_stats.json"))
fst = json.load(open(R + "/pl_features.json"))
for r_ in feat:
    for k_ in list(r_):
        if k_ not in ("node", "accession", "species", "replicon"):
            r_[k_] = int(r_[k_])
assert len(feat) == fst["n"] == pst["n_ours"] == 78
H_MM = 190.5
fig = vs.fig_mm(H_MM)
SEQ = vs.SEQ_CMAP
ARG_BIN = [("0 classes", SEQ(0.0)), ("1–2 classes", SEQ(0.55)), ("≥3 classes", SEQ(1.0))]
SHEW_REF = col("genus", "Shewanella")


def arg_bin(k):
    return ARG_BIN[0 if k == 0 else (1 if k <= 2 else 2)][1]



# ═════════════════════ a: IncC 社区的质粒树(156 条: 本队列 12 + 参考 144) ═════════════════════
from matplotlib.collections import LineCollection, PatchCollection
from matplotlib.patches import Wedge
from ete3 import Tree
A_Y, A_W, A_H = 5.0, 104.0, 93.0
RI = PROJ + "/03_results/f5net/incc"
axa = ax_mm(fig, 0, A_Y, A_W, A_H)
axa.set_xlim(0, A_W)
axa.set_ylim(0, A_H)
axa.set_aspect("equal")
axa.axis("off")
tips_i = {r["node"]: r for r in tsv(RI + "/tips.tsv")}
ist = json.load(open(RI + "/stats.json"))
assert len(tips_i) == ist["n_tips"] and ist["n_tips"] + ist["n_removed"] == ist["n_full"]           # 去冗余后的集合(prep_incc_tree.py: 属内 Mash <= 0.001 合并)
t = Tree(RI + "/tree.nwk", format=1)
t.ladderize()
leaves = t.get_leaves()
n = len(leaves)
CX, CY = 52.0, 46.0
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
R_TIP = 31.0
rad = {nd: R_TIP * (1.0 - (height[nd] / Hroot) ** 0.5) for nd in t.traverse()}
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
HOC = vs.HOST_ORDER_COLOR
RING_W, RING_GAP = 2.6, 0.4
r0 = R_TIP + 1.2
d_half = (360.0 - GAP) / n / 2.0
rings = [("Host order", lambda a: HOC[tips_i[a]["group"]]), ("Acquired classes", lambda a: arg_bin(int(tips_i[a]["n_classes"])) if tips_i[a]["source"] == "ours" else "white")]
for k, (nm, fn) in enumerate(rings):
    r_in = r0 + k * (RING_W + RING_GAP)
    patches, colors = [], []
    for lf in leaves:
        th = math.degrees(ang[lf])
        patches.append(Wedge((CX, CY), r_in + RING_W, th - d_half, th + d_half, width=RING_W))
        colors.append(fn(lf.name))
    axa.add_collection(PatchCollection(patches, facecolors=colors, edgecolors=colors, linewidths=0.25, zorder=3))
    axa.text(CX, CY + r_in + RING_W / 2.0, nm, fontsize=vs.FS, ha="center", va="center", color=INK, zorder=6)
vs.declare("a_rings", "two concentric rings: host order of the plasmid, acquired resistance classes")
axa._mm = (0, A_Y, A_W, A_H)
letter(axa, "a", dx=0.5, dy=-1.0)
# ═════════════════════ b: 质粒 × 特征矩阵 ═════════════════════
B_X, B_W = 108.0, 62.0
axb = ax_mm(fig, B_X, A_Y, B_W, A_H)
axb.set_xlim(0, B_W)
axb.set_ylim(A_H, 0)
axb.axis("off")
comm_n = collections.Counter(r["community"] for r in feat)
big = [c for c, k in sorted(comm_n.items(), key=lambda kv: (-kv[1], kv[0])) if k >= 3 and c != 0]
BLK = [(str(c), [r for r in feat if r["community"] == c]) for c in big]
rest = [r for r in feat if r["community"] not in big]
BLK.append(("Other", rest))
for _, mem in BLK:
    mem.sort(key=lambda r: (-sum(r["d_%d" % i] for i in range(8)), -r["n_arg"], r["node"]))
assert sum(len(m) for _, m in BLK) == 78
COLS = [("IncC", "incc", INK), ("Other rep", "other_rep", INK2), ("MOBF", "mobf", INK2), ("MOBH", "mobh", INK2), ("MOBP", "mobp", INK2),
        ("MPF-F", "mpf_f", col("mpf", "MPF-F")), ("MPF-T", "mpf_t", col("mpf", "MPF-T")), ("MPF-G", "mpf_g", col("mpf", "MPF-G"))] + [(DRUG_LABEL[k], "d_%d" % i, DRUG_COLOR[k]) for i, k in enumerate(DRUG_ORDER)]
CWB, RHB, BG = 2.9, 0.84, 0.9
MXB, MYB = 10.0, 19.0
y = MYB
blk_y = []
for lab, mem in BLK:
    blk_y.append((y, y + RHB * len(mem)))
    y += RHB * len(mem) + BG
Y_ENDB = y - BG
for bi, (lab, mem) in enumerate(BLK):
    axb.add_patch(Rectangle((MXB, blk_y[bi][0]), CWB * len(COLS), RHB * len(mem), fc=NA, ec="none", alpha=0.35, zorder=1))
    for ri, r in enumerate(mem):
        yy = blk_y[bi][0] + ri * RHB
        for j, (nm, key, c) in enumerate(COLS):
            if r[key]:
                axb.add_patch(Rectangle((MXB + j * CWB + 0.2, yy), CWB - 0.4, RHB, fc=c, ec="none", zorder=3))
    axb.text(MXB - 1.2, (blk_y[bi][0] + blk_y[bi][1]) / 2.0, "IncC" if lab == "1" else (lab if lab == "Other" else "Com. " + lab), fontsize=vs.FS, ha="right", va="center", color=INK)
vs.declare("b_cells", "plasmid by feature matrix (replicon, relaxase, MPF, drug classes)")
for j, (nm, key, c) in enumerate(COLS):
    axb.text(MXB + (j + 0.5) * CWB, MYB - 1.0, nm, fontsize=vs.FS, rotation=90, ha="center", va="bottom", color=INK)
    axb.text(MXB + (j + 0.5) * CWB, Y_ENDB + 1.0, str(sum(r[key] for r in feat)), fontsize=vs.FS, ha="center", va="top", color=INK2)
axb.text(MXB - 1.2, Y_ENDB + 1.0, "n", fontsize=vs.FS, ha="right", va="top", color=INK2)
vs.declare("b_counts", "column totals under the matrix")
axb._mm = (B_X, A_Y, B_W, A_H)
letter(axb, "b", dx=-1.0, dy=-1.0)
# ═════════════════════ c: 接合元件基因图 ═════════════════════
C_Y = 100.5
rows_c, gby_c, links_c = genemap.load("f5ice", "ice_rows.tsv", "ice_genes.tsv", "ice_links.tsv", pick=[0, 2, 3, 4, 5])
# 行 0 与行 1 是两个组装里同一个 81,072 bp 元件(整段 100% 一致): 只画一行, 行 1 到行 2 的同源带转给行 0
ls = tsv(PROJ + "/03_results/f5ice/ice_links.tsv")
first = [l for l in ls if l["row_a"] == "0" and l["row_b"] == "1"][0]
assert float(first["pid"]) == 100.0 and int(first["length"]) == int([r for r in rows_c if r["row"] == "0"][0]["length"]) == 81072
links_c = [dict(l, row_a="0" if l["row_a"] == "1" else l["row_a"], row_b="0" if l["row_b"] == "1" else l["row_b"]) for l in ls if not (l["row_a"] == "0" and l["row_b"] == "1")]
links_c = [l for l in links_c if l["row_a"] != l["row_b"]]
plan_c = genemap.plan(rows_c, gby_c, x0=43.0, x1=167.0, lab_w=41.0, top=3.0)
C_H = plan_c["y_end"] + 6.0
axc = ax_mm(fig, 0, C_Y, PW, C_H)
axc.set_xlim(0, PW)
axc.set_ylim(C_H, 0)
axc.axis("off")


def ice_label(r):
    sp = r["species"].split(":")[0]
    mult = " ×2" if r["row"] == "0" else ""
    return sp + mult, "%.0f kb · %s" % (int(r["length"]) / 1000.0, r["system"])


genemap.draw(axc, rows_c, gby_c, links_c, plan_c, ice_label, decl_prefix="c")
axc._mm = (0, C_Y, PW, C_H)
letter(axc, "c", dx=0.5, dy=-1.0)
print("c 面板: y %.1f–%.1f" % (C_Y, C_Y + C_H))
# ═════════════════════ 图例带 ═════════════════════
LEG_Y = C_Y + C_H + 1.0
axl = ax_mm(fig, 0, LEG_Y, PW, H_MM - LEG_Y)
axl.set_xlim(0, PW)
axl.set_ylim(H_MM - LEG_Y, 0)
axl.axis("off")
axl.set_zorder(-1)
HOC = vs.HOST_ORDER_COLOR
legend_block(axl, 1.5, 0.0, "Host order (a)", [("Shewanella", HOC["Shewanella"]), ("Enterobacterales", HOC["Enterobacterales"]), ("Vibrionales/Aeromonadales", HOC["Vibrionales/Aeromonadales"]), ("Unclassified", HOC["Unclassified"])], ncol=1, col_w=36.0, row_h=3.0, tgap=1.25)
legend_block(axl, 40.0, 0.0, "Acquired classes (a, b)", [(lab, c) for lab, c in ARG_BIN], ncol=1, col_w=26.0, row_h=3.0, tgap=1.25)
legend_block(axl, 1.5, 15.9, "Replicon (c)", [("Chromosome", COMP_COLOR["chromosome"]), ("Plasmid", COMP_COLOR["plasmid"])], ncol=2, col_w=22.0, row_h=3.0, tgap=1.25)
ARGC = {k: DRUG_COLOR[k] for k in DRUG_ORDER}
items_g = [(DRUG_LABEL[k], ARGC[k]) for k in DRUG_ORDER] + [("Integrase", INK), ("Relaxase (MOB)", vs.ICE_GENE_COLOR["Relaxase"]), ("T4SS gene", col("cargo", "Conjugation")), ("Mobile element", col("cargo", "MGE")),
                                                             ("Integron intI", CONTEXT_COLOR["integron"]), ("Other CDS", NA)]
legend_block(axl, 74.0, 0.0, "Gene class (b, c)", items_g, ncol=3, col_w=33.0, row_h=3.0, tgap=1.25)
# 同源带色标
cb_x, cb_y, cb_w = 40.0, 14.2, 28.0
for k in range(60):
    axl.add_patch(Rectangle((cb_x + cb_w * k / 60.0, cb_y), cb_w / 60.0 + 0.05, 1.8, fc=vs.ribbon_rgb(80.0 + 20.0 * k / 59.0), ec="none"))
axl.text(cb_x, cb_y + 4.4, "Identity 80–100%", fontsize=vs.FS, ha="left", va="center")
import os
DEV = os.environ.get("DEV13") == "1"
out = vs.save(fig, "S10" if not DEV else "S10dev", outdir=None if not DEV else PROJ + "/_dev13")
if not DEV:
    vs.write_stats("S10")
print("saved", out, "H=%.1f 图例起 %.1f" % (H_MM, LEG_Y))

