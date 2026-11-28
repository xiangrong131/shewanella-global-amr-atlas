#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
F5 · 耐药基因的载体是什么: 本队列质粒落进跨属的已知质粒家族(IncC 云里就有多重耐药的 Shewanella 质粒); 质粒的接合/复制子/耐药特征; 带耐药基因的接合元件(ICE 与质粒接合系统)的结构比较。
INPUT : 03_results/f5net/{pl_nodes, pl_edges, pl_features}.tsv · pl_stats.json · pl_features.json(prep_plasmid_net.py, prep_plasmid_features.py)
        03_results/f5ice/{ice_rows, ice_genes, ice_links}.tsv · ice_stats.json(prep_ice_maps.py)

形态出处(开过图; 登记见 PANEL_REFS.tsv):
  a 质粒骨架 Mash 相似网络: 本队列质粒(大圆, 按耐药类别数着色)与 MOB-suite 参考质粒(小圆), 社区外壳    ← 质粒相似网络图形语法(登记的 plasmid_similarity_network 来源)
  b 质粒 × 特征矩阵(复制子 / 松弛酶 / MPF / 耐药药物类), 行按社区排序                              ← 登记的 plasmid typing 特征矩阵来源
  c 接合元件基因图 + 相邻行同源带                                                                  ← 40675954 Fig. 3 c(同源带线性同线性)
"""
import collections, csv, json
import numpy as np
from matplotlib.patches import Circle, Rectangle, Polygon
from scipy.spatial import ConvexHull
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
edges = tsv(R + "/pl_edges.tsv")
feat = tsv(R + "/pl_features.tsv")
pst = json.load(open(R + "/pl_stats.json"))
fst = json.load(open(R + "/pl_features.json"))
for r_ in feat:
    for k_ in list(r_):
        if k_ not in ("node", "accession", "species", "replicon"):
            r_[k_] = int(r_[k_])
assert len(feat) == fst["n"] == pst["n_ours"] == 78
H_MM = 192.0
fig = vs.fig_mm(H_MM)
SEQ = vs.SEQ_CMAP
ARG_BIN = [("0 classes", SEQ(0.0)), ("1–2 classes", SEQ(0.55)), ("≥3 classes", SEQ(1.0))]


def arg_bin(k):
    return ARG_BIN[0 if k == 0 else (1 if k <= 2 else 2)][1]


# ═════════════════════ a: 质粒 Mash 相似网络 ═════════════════════
A_Y, A_W, A_H = 5.0, 104.0, 93.0
axa = ax_mm(fig, 0, A_Y, A_W, A_H)
nid = {n["node"]: n for n in nodes}
conn = [n for n in nodes if n["community"] != "0"]
sing = [n for n in nodes if n["community"] == "0"]
assert all(n["source"] == "ours" for n in sing), "有参考质粒落成单点"
xs = np.array([float(n["x"]) for n in conn])
ys = np.array([float(n["y"]) for n in conn])
xm, ym = (xs.min() + xs.max()) / 2.0, (ys.min() + ys.max()) / 2.0
span_x, span_y = xs.max() - xs.min() + 0.22, ys.max() - ys.min() + 0.22
UNIT = min(A_W / span_x, (A_H - 12.0) / span_y)          # 等比例: 宽、高(留 12 mm 给底部一排单点)都放得下
axa.set_xlim(xm - A_W / UNIT / 2.0, xm + A_W / UNIT / 2.0)
ylo = ym - (A_H - 12.0) / UNIT / 2.0 - 8.0 / UNIT
axa.set_ylim(ylo, ylo + A_H / UNIT)
axa.axis("off")
for e in edges:
    a_, b_ = nid[e["a"]], nid[e["b"]]
    if a_["community"] == "0" or b_["community"] == "0":
        continue
    axa.plot([float(a_["x"]), float(b_["x"])], [float(a_["y"]), float(b_["y"])], color=GREY, lw=0.25, alpha=0.10, zorder=1, solid_capstyle="butt")
vs.declare("a_edges", "similarity edges between plasmids within Mash distance 0.05")
comm_ids = sorted({int(n["community"]) for n in conn})
for c in comm_ids:
    mem = [n for n in conn if int(n["community"]) == c]
    if len(mem) < 3:
        continue
    pts = []
    for n in mem:
        cx, cy, r = float(n["x"]), float(n["y"]), float(n["r"]) + 0.02
        for th in np.linspace(0, 2 * np.pi, 8, endpoint=False):
            pts.append((cx + r * np.cos(th), cy + r * np.sin(th)))
    pts = np.array(pts)
    hull = ConvexHull(pts)
    axa.add_patch(Polygon(pts[hull.vertices], closed=True, fc=GREY, ec="none", alpha=0.14, zorder=0))
vs.declare("a_hulls", "shaded community hulls around groups of plasmids")
SHEW_REF = col("genus", "Shewanella")
for n in conn:
    x, y, r = float(n["x"]), float(n["y"]), float(n["r"])
    if n["source"] == "ours":
        axa.add_patch(Circle((x, y), r * 1.15, fc=arg_bin(int(n["n_classes"])), ec=INK, lw=0.5, zorder=4))
    else:
        axa.add_patch(Circle((x, y), r * 0.8, fc=SHEW_REF if n["genus"] == "Shewanella" else GREY, ec="none", alpha=0.9, zorder=3))
vs.declare("a_nodes", "plasmid nodes: large = this cohort (fill = resistance classes), small = reference plasmids")
# 单点: 底部一排
x0 = xm - A_W / UNIT / 2.0 + 0.08
ys_ = ylo + 0.06
step = 0.052
for i, n in enumerate(sing):
    axa.add_patch(Circle((x0 + i * step, ys_), float(n["r"]) * 0.9, fc=arg_bin(int(n["n_classes"])), ec=INK, lw=0.4, zorder=4))
axa.text(x0 + len(sing) * step + 0.03, ys_, "%d unlinked plasmids" % len(sing), fontsize=vs.FS, ha="left", va="center", color=INK)
# 社区号(≥3 个成员的社区): 放在外壳上背离网络中心的一侧
mem_big = max(comm_ids, key=lambda c: sum(1 for n in conn if int(n["community"]) == c))
gx = np.mean([float(n["x"]) for n in conn if int(n["community"]) == mem_big])
gy = np.mean([float(n["y"]) for n in conn if int(n["community"]) == mem_big])
for c in comm_ids:
    mem = [n for n in conn if int(n["community"]) == c]
    if len(mem) < 3:
        continue
    cx_, cy_ = np.mean([float(n["x"]) for n in mem]), np.mean([float(n["y"]) for n in mem])
    if c == mem_big:
        far = max(mem, key=lambda n: float(n["y"]) + float(n["r"]))
        axa.text(float(far["x"]), float(far["y"]) + float(far["r"]) + 0.03, str(c), fontsize=vs.FS + 1, fontweight="bold", ha="center", va="bottom", color=INK, path_effects=HALO, zorder=6)
        continue
    dx, dy = cx_ - gx, cy_ - gy
    nrm = float(np.hypot(dx, dy)) or 1.0
    ux, uy = dx / nrm, dy / nrm
    ext = max((float(n["x"]) - cx_) * ux + (float(n["y"]) - cy_) * uy + float(n["r"]) for n in mem)
    axa.text(cx_ + ux * (ext + 0.035), cy_ + uy * (ext + 0.035), str(c), fontsize=vs.FS + 1, fontweight="bold", ha="center", va="center", color=INK, path_effects=HALO, zorder=6)


vs.declare("a_labels", "community numbers on the outer side of each hull, repeated as block labels in b")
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
        ("MPF-F", "mpf_f", col("mpf", "MPF-F")), ("MPF-T", "mpf_t", col("mpf", "MPF-T"))] + [(DRUG_LABEL[k], "d_%d" % i, DRUG_COLOR[k]) for i, k in enumerate(DRUG_ORDER)]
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
    axb.text(MXB - 1.2, (blk_y[bi][0] + blk_y[bi][1]) / 2.0, lab, fontsize=vs.FS, ha="right", va="center", color=INK)
vs.declare("b_cells", "plasmid by feature matrix (replicon, relaxase, MPF, drug classes)")
for j, (nm, key, c) in enumerate(COLS):
    axb.text(MXB + (j + 0.5) * CWB, MYB - 1.0, nm, fontsize=vs.FS, rotation=90, ha="center", va="bottom", color=INK)
    axb.text(MXB + (j + 0.5) * CWB, Y_ENDB + 1.0, str(sum(r[key] for r in feat)), fontsize=vs.FS, ha="center", va="top", color=INK2)
axb.text(MXB - 1.2, Y_ENDB + 1.0, "n", fontsize=vs.FS, ha="right", va="top", color=INK2)
vs.declare("b_counts", "column totals under the matrix")
axb._mm = (B_X, A_Y, B_W, A_H)
letter(axb, "b", dx=-1.0, dy=-1.0)

# ═════════════════════ c: 接合元件基因图 ═════════════════════
C_Y = 102.0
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
legend_block(axl, 1.5, 0.0, "Node (a) · replicon (c)", [(lab, c) for lab, c in ARG_BIN] + [("Reference", GREY), ("Reference, Shewanella", SHEW_REF), ("Chromosome", COMP_COLOR["chromosome"]), ("Plasmid", COMP_COLOR["plasmid"])],
             ncol=2, col_w=34.0, row_h=3.0)
ARGC = {k: DRUG_COLOR[k] for k in DRUG_ORDER}
items_g = [(DRUG_LABEL[k], ARGC[k]) for k in DRUG_ORDER] + [("Integrase", INK), ("Relaxase (MOB)", vs.ICE_GENE_COLOR["Relaxase"]), ("T4SS gene", col("cargo", "Conjugation")), ("Mobile element", col("cargo", "MGE")),
                                                             ("Integron intI", CONTEXT_COLOR["integron"]), ("Other CDS", NA)]
legend_block(axl, 72.0, 0.0, "Gene class (b, c)", items_g, ncol=3, col_w=33.0, row_h=3.0)
# 同源带色标
cb_x, cb_y, cb_w = 1.5, 17.6, 40.0
for k in range(60):
    g_ = 0.975 - 0.175 * (80.0 + 20.0 * k / 59.0 - 80.0) / 20.0
    axl.add_patch(Rectangle((cb_x + cb_w * k / 60.0, cb_y), cb_w / 60.0 + 0.05, 1.8, fc=(g_, g_, g_), ec="none"))
axl.text(cb_x + cb_w + 2.0, cb_y + 0.9, "Identity 80–100%", fontsize=vs.FS, ha="left", va="center")
out = vs.save(fig, "F5")
vs.write_stats("F5")
print("saved", out, "H=%.1f 图例起 %.1f" % (H_MM, LEG_Y))
