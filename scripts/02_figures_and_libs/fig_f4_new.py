#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
F4 · 获得性耐药基因成「岛」出行: 岛的序列家族跨复制子、跨物种, 并与其它属的质粒相同。
INPUT : 03_results/f4net/{isl_nodes, isl_pairs, arg_vectors, isl_genus}.tsv · net_stats.json · plsdb_stats.json(prep_island_net.py, prep_arg_vectors.py, prep_island_plsdb.py)
        03_results/f3pan/island_pan.tsv(prep_panrgp_parse.py)

形态出处(开过图; 登记见 PANEL_REFS.tsv):
  a 序列相似网络: 节点 = 耐药岛, 边 = 共享序列, 社区外壳, 节点形状 = 复制子类型、填色 = 物种        ← 质粒相似网络(Mash/BLAST 网络)的图形语法, 登记的 plasmid_similarity_network 来源
  b 家族 → 载体类别 的冲积图(Sankey)                                                              ← 登记的 mobile_resistome_reconstruction 来源
  c 岛家族 × 外部属 的气泡矩阵(气泡面积 = 家族内有该属匹配的岛的比例)                               ← 登记的 plasmid_similarity_network 来源
"""
import collections, csv, json
import numpy as np
from matplotlib.patches import Circle, Rectangle, Polygon, PathPatch
from matplotlib.path import Path
from scipy.spatial import ConvexHull
import matplotlib.patheffects as pe
import vstyle as vs
import genemap
from vstyle import INK, INK2, GREY, NA, ax_mm, letter, legend_block, sp_color, OTHER, UNASSIG, COUNT_COLOR, VECTOR_COLOR, DRUG_COLOR, DRUG_ORDER, DRUG_LABEL, CONTEXT_COLOR, COMP_COLOR
from _pal import PAL, col

PROJ, PW = vs.W, vs.W_MM
R = PROJ + "/03_results/f4net"
H_MM = 190.0
HALO = [pe.withStroke(linewidth=1.6, foreground="white")]


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


nodes = tsv(R + "/isl_nodes.tsv")
pairs = tsv(R + "/isl_pairs.tsv")
vec = tsv(R + "/arg_vectors.tsv")
gen = tsv(R + "/isl_genus.tsv")
st = json.load(open(R + "/net_stats.json"))
pst = json.load(open(R + "/plsdb_stats.json"))
fig = vs.fig_mm(H_MM)
assert len(nodes) == 72 == st["n_islands"]

# ═════════════════════ a: 岛序列相似网络 ═════════════════════
A_Y, A_W, A_H = 5.0, 106.0, 112.0
axa = ax_mm(fig, 0, A_Y, A_W, A_H)
nid = {n["node"]: n for n in nodes}
conn = [n for n in nodes if n["community"] != "0"]
sing = [n for n in nodes if n["community"] == "0"]
xs = np.array([float(n["x"]) for n in conn])
ys = np.array([float(n["y"]) for n in conn])
xm, ym = (xs.min() + xs.max()) / 2.0, (ys.min() + ys.max()) / 2.0
span = max(xs.max() - xs.min(), ys.max() - ys.min()) + 0.24
UNIT = A_W / span                                         # mm / 数据单位(等比例)
axa.set_xlim(xm - A_W / UNIT / 2.0, xm + A_W / UNIT / 2.0)
ylo = ym - (A_H - 16.0) / UNIT / 2.0 - 8.0 / UNIT
axa.set_ylim(ylo, ylo + A_H / UNIT)
axa.axis("off")
for p in pairs:
    a_, b_ = nid[p["a"]], nid[p["b"]]
    if int(p["shared_bp"]) < 5000 or a_["community"] == "0" or b_["community"] == "0":
        continue
    within = a_["community"] == b_["community"]
    axa.plot([float(a_["x"]), float(b_["x"])], [float(a_["y"]), float(b_["y"])], color=GREY if within else INK2, lw=0.25 if within else 0.4, alpha=0.30 if within else 0.60, zorder=1, solid_capstyle="butt")
vs.declare("a_edges", "similarity edges between islands sharing sequence")
comm_ids = sorted({int(n["community"]) for n in conn})
for c in comm_ids:
    mem = [n for n in conn if int(n["community"]) == c]
    pts = []
    for n in mem:
        cx, cy, r = float(n["x"]), float(n["y"]), float(n["r"]) + 0.03
        for th in np.linspace(0, 2 * np.pi, 10, endpoint=False):
            pts.append((cx + r * np.cos(th), cy + r * np.sin(th)))
    pts = np.array(pts)
    if len(mem) >= 2:
        try:
            hull = ConvexHull(pts)
            axa.add_patch(Polygon(pts[hull.vertices], closed=True, fc=GREY, ec="none", alpha=0.16, zorder=0))
        except Exception:
            pass
vs.declare("a_hulls", "shaded community hulls around groups of islands")
NODE_SCALE = 0.74
for n in conn:
    x, y, r = float(n["x"]), float(n["y"]), float(n["r"]) * NODE_SCALE
    fc = sp_color(n["species"])
    lw = 1.1 if n["in_element"] == "1" else 0.3
    if n["location"] == "plasmid":
        axa.add_patch(Circle((x, y), r, fc=fc, ec=INK, lw=lw, zorder=3))
    else:
        axa.add_patch(Rectangle((x - r, y - r), 2 * r, 2 * r, fc=fc, ec=INK, lw=lw, zorder=3))
vs.declare("a_nodes", "island nodes: shape = replicon type, fill = species, outline = inside an ICE/IME")
# 社区标签: 序号 + 标志性耐药基因(该社区里出现在最多岛上的前 3 个, 且至少占该社区岛数的 30%)
comm_genes = {}
for c in comm_ids:
    mem = [n for n in conn if int(n["community"]) == c]
    cnt = collections.Counter(g for n in mem for g in set(n["genes"].split(";")) if g)
    top = [g for g, k in cnt.most_common(3) if k >= 0.3 * len(mem)] or [g for g, _ in cnt.most_common(1)]
    comm_genes[c] = top
for c in comm_ids:
    mem = [n for n in conn if int(n["community"]) == c]
    left = min(mem, key=lambda n: float(n["x"]) - float(n["r"]))
    topn = max(mem, key=lambda n: float(n["y"]) + float(n["r"]))
    if c == 4:
        axa.text(np.mean([float(n["x"]) for n in mem]), float(topn["y"]) + 0.06, str(c), fontsize=vs.FS + 1, fontweight="bold", ha="center", va="bottom", color=INK, path_effects=HALO, zorder=6)
        continue
    bx, by_ = float(left["x"]) - float(left["r"]) - 0.045, float(topn["y"]) + 0.02
    axa.text(bx, by_, str(c), fontsize=vs.FS + 1, fontweight="bold", ha="right", va="bottom", color=INK, path_effects=HALO, zorder=6)
# 对照表(面板内右下角空白处): 社区号 · 岛数 · 标志性耐药基因
tx0 = xm + A_W / UNIT / 2.0 - 0.02
ty0 = ylo + (A_H - 16.0) / UNIT * 0.0 + 4.2 / UNIT * 0 + 0.60
for k_, c in enumerate(comm_ids):
    axa.text(tx0, ty0 - k_ * 3.3 / UNIT, "%d · %s" % (c, " ".join(comm_genes[c])), fontsize=vs.FS, ha="right", va="center", color=INK, style="italic")
vs.declare("a_labels", "community number and signature resistance genes")
# 单点: 底部一排
x0 = xm - A_W / UNIT / 2.0 + 0.1
ys_ = ylo + 0.1
for i, n in enumerate(sing):
    x, y, r = x0 + i * 0.16, ys_, float(n["r"]) * NODE_SCALE
    fc = sp_color(n["species"])
    if n["location"] == "plasmid":
        axa.add_patch(Circle((x, y), r, fc=fc, ec=INK, lw=0.3, zorder=3))
    else:
        axa.add_patch(Rectangle((x - r, y - r), 2 * r, 2 * r, fc=fc, ec=INK, lw=0.3, zorder=3))
axa.text(x0 + 5 * 0.16 + 0.15, ys_, "6 unlinked islands", fontsize=vs.FS, ha="left", va="center", color=INK)
axa._mm = (0, A_Y, A_W, A_H)
letter(axa, "a", dx=0.5, dy=-1.0)

# ═════════════════════ b: 家族 → 载体类别 冲积图 ═════════════════════
B_X, B_Y, B_W, B_H = 110.0, 5.0, 60.0, 56.0
axb = ax_mm(fig, B_X, B_Y, B_W, B_H)
axb.set_xlim(0, 1)
axb.set_ylim(1, 0)
axb.axis("off")
fam_of = lambda c: c if c in ("1", "2") else "3–7"
VEC = ["Plasmid IncC", "Plasmid, other typed", "Plasmid, untyped", "ICE/IME", "Integron", "IS-flanked", "No element"]
VKEY = {"Plasmid IncC": "Plasmid IncC", "Plasmid, other typed": "Plasmid other typed", "Plasmid, untyped": "Plasmid untyped", "ICE/IME": "ICE/IME", "Integron": "Integron", "IS-flanked": "IS-flanked", "No element": "No element"}
VLAB = {"Plasmid IncC": "IncC plasmid", "Plasmid, other typed": "Typed plasmid", "Plasmid, untyped": "Untyped plasmid", "ICE/IME": "ICE/IME", "Integron": "Integron", "IS-flanked": "IS-flanked", "No element": "No element"}
assert set(r["vector"] for r in vec) <= set(VEC), set(r["vector"] for r in vec) - set(VEC)
VC = {v: VECTOR_COLOR[VKEY[v]] for v in VEC}
cnt = collections.Counter((fam_of(r["community"]), r["vector"]) for r in vec)
fams = ["1", "2", "3–7"]
ftot = {f: sum(v for (a, b), v in cnt.items() if a == f) for f in fams}
vtot = {v: sum(x for (a, b), x in cnt.items() if b == v) for v in VEC}
N = float(sum(ftot.values()))
assert N == 340
gap = 0.018


def stack(items, tot):
    h = 1.0 - gap * (len(items) - 1)
    y, out = 0.0, {}
    for k in items:
        out[k] = (y, y + h * tot[k] / N)
        y += h * tot[k] / N + gap
    return out


L = stack(fams, ftot)
Rr = stack(VEC, vtot)
xl, xr, nw = 0.16, 0.49, 0.04
fy = {f: L[f][0] for f in fams}
vy = {v: Rr[v][0] for v in VEC}
for f in fams:
    for v in VEC:
        c = cnt.get((f, v), 0)
        if not c:
            continue
        h = (L[f][1] - L[f][0]) * c / ftot[f]
        y0a, y1a = fy[f], fy[f] + h
        hv = (Rr[v][1] - Rr[v][0]) * c / vtot[v]
        y0b, y1b = vy[v], vy[v] + hv
        fy[f] += h
        vy[v] += hv
        xa, xb = xl + nw, xr
        xm_ = (xa + xb) / 2.0
        verts = [(xa, y0a), (xm_, y0a), (xm_, y0b), (xb, y0b), (xb, y1b), (xm_, y1b), (xm_, y1a), (xa, y1a), (xa, y0a)]
        codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.CLOSEPOLY]
        axb.add_patch(PathPatch(Path(verts, codes), fc=VC[v], ec="none", alpha=0.60, zorder=1))
vs.declare("b_flows", "alluvial flows from island family to carrier class")
for f in fams:
    axb.add_patch(Rectangle((xl, L[f][0]), nw, L[f][1] - L[f][0], fc=INK2, ec="none", zorder=2))
    axb.text(xl - 0.02, (L[f][0] + L[f][1]) / 2.0, "%s  %d" % (f, ftot[f]), ha="right", va="center", fontsize=vs.FS, color=INK)
for v in VEC:
    axb.add_patch(Rectangle((xr, Rr[v][0]), nw, Rr[v][1] - Rr[v][0], fc=VC[v], ec="none", zorder=2))
    axb.text(xr + nw + 0.02, (Rr[v][0] + Rr[v][1]) / 2.0, "%s  %d" % (VLAB[v], vtot[v]), ha="left", va="center", fontsize=vs.FS, color=INK)
axb.text(xl, -0.02, "Island family", fontsize=vs.FS, fontweight="bold", ha="left", va="bottom")
axb.text(xr, -0.02, "Carrier (ARG CDS)", fontsize=vs.FS, fontweight="bold", ha="left", va="bottom")
vs.declare("b_nodes", "stacked node bars with counts at both ends")
axb._mm = (B_X, B_Y, B_W, B_H)
letter(axb, "b", dx=-1.0, dy=-1.0)

# ═════════════════════ c: 岛 × 外部属 覆盖度矩阵 ═════════════════════
C_X, C_Y, C_W, C_H = 121.0, 70.0, 49.0, 42.0
axc = ax_mm(fig, C_X, C_Y, C_W, C_H)
axc.set_xlim(0, C_W)
axc.set_ylim(C_H, 0)
axc.axis("off")
cov = {(g["node"], g["genus"]): float(g["best_cov"]) for g in gen}
gcount = collections.Counter()
for (nd, ge), c_ in cov.items():
    if c_ >= 0.5 and ge not in ("Shewanella", "unclassified"):
        gcount[ge] += 1
GEN = [g for g, _ in gcount.most_common(15)]
fam_rows = collections.defaultdict(list)
for n in nodes:
    fam_rows[int(n["community"])].append(n)
BLOCKS_C = [("1", [1]), ("2", [2]), ("3–7", [3, 4, 5, 6, 7]), ("–", [0])]
MXC, MYC, CWC, RHC, GAPC = 8.5, 1.0, 2.7, 0.50, 1.0
y = MYC
fam_y = {}
for lab, cs in BLOCKS_C:
    mem = [n for c in cs for n in sorted(fam_rows[c], key=lambda n: (-int(n["n_arg"]), n["node"]))]
    fam_y[lab] = (y, y + RHC * len(mem))
    for i, n in enumerate(mem):
        for j, g in enumerate(GEN):
            v = cov.get((n["node"], g), 0.0)
            if v >= 0.5:
                axc.add_patch(Rectangle((MXC + j * CWC, y + i * RHC), CWC, RHC, fc=vs.SEQ_CMAP((v - 0.5) / 0.5), ec="none", zorder=2))
    y += RHC * len(mem) + GAPC
Y_ENDC = y - GAPC
for lab, cs in BLOCKS_C:
    axc.add_patch(Rectangle((MXC, fam_y[lab][0]), CWC * len(GEN), fam_y[lab][1] - fam_y[lab][0], fc=NA, ec="none", alpha=0.45, zorder=1))
    axc.text(MXC - 1.0, (fam_y[lab][0] + fam_y[lab][1]) / 2.0, lab, fontsize=vs.FS, ha="right", va="center", color=INK)
for j, g in enumerate(GEN):
    axc.text(MXC + (j + 0.5) * CWC, Y_ENDC + 1.0, g, fontsize=vs.FS, rotation=90, ha="center", va="top", color=INK, style="italic")
vs.declare("c_matrix", "island by external genus coverage matrix with family blocks")
axc._mm = (C_X, C_Y, C_W, C_H)
letter(axc, "c", dx=-1.0, dy=-1.0)

# ═════════════════════ d: 代表性岛结构(基因图) ═════════════════════
D_Y = 127.0
rows_d, gby_d, links_d = genemap.load("f4fig", "isl_rows.tsv", "isl_genes.tsv", "isl_links.tsv", pick=[13, 6, 0])
# 行 → 岛家族: 同 accession + replicon + 同一组耐药基因的节点里最常见的社区
fam_of_row = {}
for r in rows_d:
    gs = set(r["genes"].split(";"))
    cs = collections.Counter(n["community"] for n in nodes if n["accession"] == r["accession"] and n["replicon"] == r["replicon"] and set(n["genes"].split(";")) == gs)
    assert cs, (r["row"], r["accession"], r["replicon"])
    fam_of_row[int(r["row"])] = cs.most_common(1)[0][0]
plan_d = genemap.plan(rows_d, gby_d, x0=34.0, x1=166.0, lab_w=32.0, top=3.0)
D_H = plan_d["y_end"] + 6.0
axd = ax_mm(fig, 0, D_Y, PW, D_H)
axd.set_xlim(0, PW)
axd.set_ylim(D_H, 0)
axd.axis("off")
genemap.draw(axd, rows_d, gby_d, links_d, plan_d, lambda r: (r["species"].split(":")[0], "Family %s · %.0f kb" % (fam_of_row[int(r["row"])], int(r["length"]) / 1000.0)), decl_prefix="d")
axd._mm = (0, D_Y, PW, D_H)
letter(axd, "d", dx=0.5, dy=-1.0)
print("d 面板: y %.1f–%.1f" % (D_Y, D_Y + D_H))

# ═════════════════════ 图例带 ═════════════════════
LEG_Y = D_Y + D_H + 2.0
axl = ax_mm(fig, 0, LEG_Y, PW, H_MM - LEG_Y)
axl.set_xlim(0, PW)
axl.set_ylim(H_MM - LEG_Y, 0)
axl.axis("off")
axl.set_zorder(-1)
sp_present = collections.Counter(n["species"] for n in nodes)
sp_items = []
for s in PAL["species"]:
    if s != "unassigned" and sp_present.get(s):
        sp_items.append(("%s (%d)" % (s.replace("Shewanella ", "S. "), sp_present[s]), sp_color(s)))
rest = sum(v for k, v in sp_present.items() if k not in PAL["species"])
if sp_present.get("unassigned"):
    sp_items.append(("Unassigned (%d)" % sp_present["unassigned"], UNASSIG))
if rest:
    sp_items.append(("Other species (%d)" % rest, OTHER))
legend_block(axl, 1.5, 0.0, "Species (islands)", sp_items, ncol=3, col_w=33.0, row_h=3.0)
ARGC = {k: DRUG_COLOR[k] for k in DRUG_ORDER}
items_g = [(DRUG_LABEL[k], ARGC[k]) for k in DRUG_ORDER] + [("Mobile element", col("cargo", "MGE")), ("Integron intI", CONTEXT_COLOR["integron"]), ("Biocide/metal", col("cargo", "Metal")), ("Other CDS", NA)]
legend_block(axl, 104.0, 0.0, "Gene class (d)", items_g, ncol=3, col_w=22.0, row_h=3.0)
# 节点/边图例: 放进 a 的右下空白处
axo = ax_mm(fig, 0, 0, PW, H_MM)
axo.set_xlim(0, PW)
axo.set_ylim(H_MM, 0)
axo.axis("off")
axo.set_zorder(-1)
legend_block(axo, 74.0, 93.0, "Island node", [("Plasmid", INK2, "o"), ("Chromosome", INK2, "s")], ncol=1, col_w=24.0, row_h=3.0)
axo.add_patch(Rectangle((74.0, 93.0 + 3.1 + 3.0 * 2 - 1.1 + 0.2), 2.3, 2.3, fc="white", ec=INK, lw=1.1))
axo.text(74.0 + 3.3, 93.0 + 3.1 + 3.0 * 2 + 0.2, "In ICE/IME", fontsize=vs.FS, ha="left", va="center")
axo.text(74.0 + 33.0, 93.0, "Edge (≥ 5 kb)", fontsize=vs.FS, fontweight="bold", ha="left", va="top")
axo.plot([74.0 + 33.0, 74.0 + 38.0], [93.0 + 5.2, 93.0 + 5.2], color=INK2, lw=0.4, alpha=0.6)
axo.text(74.0 + 39.0, 93.0 + 5.2, "Between", fontsize=vs.FS, ha="left", va="center")
axo.plot([74.0 + 33.0, 74.0 + 38.0], [93.0 + 8.2, 93.0 + 8.2], color=GREY, lw=0.25, alpha=0.5)
axo.text(74.0 + 39.0, 93.0 + 8.2, "Within", fontsize=vs.FS, ha="left", va="center")
# 覆盖度色条(b 与 c 之间一行)
cb_y, cb_h = 63.4, 2.0
axo.text(121.0, cb_y + cb_h / 2.0, "Coverage", fontsize=vs.FS, fontweight="bold", ha="left", va="center")
axo.text(139.5, cb_y + cb_h / 2.0, "50%", fontsize=vs.FS, ha="right", va="center")
for k in range(60):
    axo.add_patch(Rectangle((140.5 + 21.0 * k / 60.0, cb_y), 21.0 / 60.0 + 0.05, cb_h, fc=vs.SEQ_CMAP(k / 59.0), ec="none"))
axo.text(162.5, cb_y + cb_h / 2.0, "100%", fontsize=vs.FS, ha="left", va="center")
out = vs.save(fig, "F4")
vs.write_stats("F4")
print("saved", out, "H=%.1f" % H_MM)
