#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
S6 · D 类酶座位: 是不是在可动元件(ICE / 基因岛 / IS)上? hero = 座位结构变体(SV)行, 每行一种结构、标基因组数; 下面三个辅证。
INPUT : 03_results/f3fig/{rows, genes, links, occupancy, ecdf, gc}.tsv · stats.json(prep_f3_locus.py) · 03_results/f3locus/sv/sv_stats.json · f3ctx/{summary, is_density}.json

形态出处(开过图; 登记见 PANEL_REFS.tsv):
  a 多行基因箭头 + 相邻行同源带 + 每行 n + 焦点基因固定色 + 临床质粒参照行   ← 40675954 Fig. 3 c(同源带线性同线性)+ Fig. 3 a(每行 n=)+ 40610423 Fig. 2 a(焦点 ARG 固定色)
                                                                          + 36008821 Fig. 5 C(各行焦点基因后面的淡色竖带)+ 34373455 Fig. 2 c(IS 家族着色 + 参照行)
  b 物种 × 座位基因的检出比例热图, 上方挂座位参照基因箭头                  ← 34373455 Fig. 2 a(gene-detection-frequency heatmap + reference arrow track)
  c 到最近 IS 距离的 ECDF 阶梯线 + 随机放置零模型淡带                       ← 40675954 Fig. 3 b(step-line ECDF)+ SCI_FIGURE_RULES L0.3(淡带, source=rule)
  d 各谱系每个基因的 GC 百分位, 抖动点 + 箱                                 ← 41803129 Fig. 4 c(box-and-whisker + jittered dots)
"""
import collections, csv, json
import numpy as np
from matplotlib.patches import Rectangle, Polygon
import vstyle as vs
import matplotlib.patheffects as pe
HALO = [pe.withStroke(linewidth=1.6, foreground="white")]
from vstyle import INK, INK2, GREY, NA, ax_mm, letter, legend_block, UNKNOWN, LOCUS_COLOR, COUNT_COLOR, locus_gene_color, legend_cols, locus_gene_legend_cols
from _pal import PAL, col

PROJ, PW = vs.W, vs.W_MM
D = PROJ + "/03_results/f3fig"
H_MM = 190.8


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


rows = tsv(D + "/rows.tsv")
genes = tsv(D + "/genes.tsv")
links = tsv(D + "/links.tsv")
occ = tsv(D + "/occupancy.tsv")
ecdf = tsv(D + "/ecdf.tsv")
gc = tsv(D + "/gc.tsv")
st = json.load(open(D + "/stats.json"))
svs = json.load(open(PROJ + "/03_results/f3locus/sv/sv_stats.json"))
isd = json.load(open(PROJ + "/03_results/f3ctx/is_density.json"))
fig = vs.fig_mm(H_MM)

LINEAGE_COLOR = {"OXA-55-like": col("classD", "OXA-55fam"), "OXA-48-like": col("classD", "OXA-48fam"), "OXA-548-like": col("classD", "OXA-548fam"), "OXA-900-like": col("classD", "putrefaciens"),
                 "Acquired-type": col("classD", "acquired")}
MGE_COLOR = col("cargo", "MGE")

# ═════════════════════ a: 座位结构变体行 ═════════════════════
A_H = 122.0
axa = ax_mm(fig, 0, 0, PW, A_H)
axa.set_xlim(0, PW)
axa.set_ylim(A_H, 0)
axa.axis("off")
LAB_W = 54.0
X0, X1 = 57.0, 167.0
BP0, BP1 = -6000.0, 12500.0
SC = (X1 - X0) / (BP1 - BP0)


def X(bp):
    return X0 + (bp - BP0) * SC


RH, AH = 4.8, 2.2
TOP = 10.0
GAPB = 3.0
ypos = {}
y = TOP
prev_block = None
block_y = {}
RH_CL = 5.6                       # 临床行上方有 IS 家族标签、下方有 ISEScan 细条, 行距放大
for r in rows:
    if prev_block is not None and r["block"] != prev_block:
        y += GAPB
    if r["block"] not in block_y:
        block_y[r["block"]] = y
    rh = RH_CL if r["block"] == "Clinical plasmids" else RH
    ypos[r["row_id"]] = y + rh / 2.0
    y += rh
    prev_block = r["block"]
Y_END = y

# 焦点基因后面的淡色竖带(各行共用; 宽 = 典型 D 类酶基因长度 ~0.87 kb), 先画在最底层
band_w = 870.0
axa.add_patch(Rectangle((X(0), TOP - 0.5), band_w * SC, Y_END - TOP + 0.5, fc=UNKNOWN, ec="none", alpha=0.35, zorder=0))
vs.declare("a_band", "faint vertical band behind the focal gene across all rows")

# 同源带(相邻显示行), 在箭头下面
def gray(pid):                                                                  # 名字沿用; v23 起返回淡钢蓝(vstyle.ribbon_rgb), 不再是灰阶
    return vs.ribbon_rgb(pid)


def clip_link(a0, a1, b0, b1):
    """同源带两端按线性对应裁进 [BP0, BP1]; 没有可见部分返回 None"""
    t0, t1 = 0.0, 1.0
    for p0, p1 in ((a0, a1), (b0, b1)):
        if p1 == p0:
            return None
        ta, tb = (BP0 - p0) / (p1 - p0), (BP1 - p0) / (p1 - p0)
        t0, t1 = max(t0, min(ta, tb)), min(t1, max(ta, tb))
    if t1 <= t0:
        return None
    return (a0 + (a1 - a0) * t0, a0 + (a1 - a0) * t1, b0 + (b1 - b0) * t0, b0 + (b1 - b0) * t1)


for l in links:
    ya, yb = ypos[l["row_a"]] + AH / 2.0, ypos[l["row_b"]] - AH / 2.0
    cl = clip_link(float(l["a0"]), float(l["a1"]), float(l["b0"]), float(l["b1"]))
    if cl is None:
        continue
    a0, a1, b0, b1 = cl
    pts = [(X(a0), ya), (X(a1), ya), (X(b1), yb), (X(b0), yb)]
    axa.add_patch(Polygon(pts, closed=True, fc=gray(float(l["pid"])), ec="none", alpha=0.95, zorder=1, lw=0))
vs.declare("a_ribbon", "pale-blue homology ribbons between adjacent rows")

HL = 0.85
gby = collections.defaultdict(list)
for g in genes:
    gby[g["row_id"]].append(g)
for r in rows:
    yc = ypos[r["row_id"]]
    xs = [float(g["start"]) for g in gby[r["row_id"]]] + [float(g["end"]) for g in gby[r["row_id"]]]
    lo, hi = max(min(xs), BP0), min(max(xs), BP1)
    axa.plot([X(lo), X(hi)], [yc, yc], color=UNKNOWN, lw=0.25, zorder=1)
    for g in sorted(gby[r["row_id"]], key=lambda g: g["typ"] == "IS"):
        s0, s1 = float(g["start"]), float(g["end"])
        if s1 < BP0 or s0 > BP1:
            continue
        s0, s1 = max(s0, BP0), min(s1, BP1)
        x0, x1 = X(s0), X(s1)
        if g["typ"] == "IS":                                    # ISEScan 的 IS 区间: 箭头下的细条
            axa.add_patch(Rectangle((x0, yc + AH / 2.0 + 0.15), x1 - x0, 0.55, fc=MGE_COLOR, ec="none", zorder=2))
            continue
        if g["typ"] == "tRNA":
            continue
        c = locus_gene_color(g)                                 # v22: 一个 CDS 一个颜色(与图 3 c 同一套, vstyle.locus_gene_color)
        hl = min(HL, 0.6 * (x1 - x0))
        if g["strand"] == "+":
            pts = [(x0, yc - AH / 2), (x1 - hl, yc - AH / 2), (x1, yc), (x1 - hl, yc + AH / 2), (x0, yc + AH / 2)]
        else:
            pts = [(x1, yc - AH / 2), (x0 + hl, yc - AH / 2), (x0, yc), (x0 + hl, yc + AH / 2), (x1, yc + AH / 2)]
        axa.add_patch(Polygon(pts, closed=True, fc=c, ec="none", zorder=3, lw=0))
    # 行标签: 谱系色片 + 名字 + n
    if r["lineage"] in LINEAGE_COLOR:
        axa.add_patch(Rectangle((1.2, yc - 0.95), 1.9, 1.9, fc=LINEAGE_COLOR[r["lineage"]], ec="none"))
    axa.text(4.4, yc, r["label"], fontsize=vs.FS, ha="left", va="center", color=INK)
    if r["kind"] == "shewanella":
        axa.text(LAB_W - 0.5, yc, "n=%d" % int(r["n_genomes"]), fontsize=vs.FS, ha="right", va="center", color=INK2)
vs.declare("a", "gene-arrow structural-variant rows with homology ribbons")
vs.declare("a_n", "n= genome count at the right end of each row label")
vs.declare("a_focal", "focal gene in one fixed colour")
vs.declare("a_is", "mobile-element class colouring")
vs.declare("a_ref", "reference rows from other genera for comparison")
vs.declare("a_arrow", "arrow fill = gene class")

# 块标题
# v29: 块标题(OXA allele / Clinical plasmids / Other alleles)是图内分组标题, 删; 块之间的分隔线与行名已经区分(与 F3 c 同)

# 顶行基因名(保守基因 + 焦点 + 调控因子), 以及带 IS 的行给 IS 名
NAMES = ["gshB", "rsmE", "endA", "sprT", "pcp", "OXA", "regulator"]
LVL = {"gshB": 0, "rsmE": 1, "endA": 0, "sprT": 1, "pcp": 0, "OXA": 0, "regulator": 1}      # 相邻基因名交错两层, 免得 7 pt 文字互压
top = rows[0]["row_id"]
seen = set()
for g in gby[top]:
    nm = g["label"]
    if nm in NAMES and nm not in seen and g["typ"] == "cds":
        seen.add(nm)
        s0, s1 = max(float(g["start"]), BP0), min(float(g["end"]), BP1)
        xm = (X(s0) + X(s1)) / 2.0
        yb = ypos[top] - AH / 2.0 - 0.5 - 2.7 * LVL[nm]
        if LVL[nm]:
            axa.plot([xm, xm], [yb + 0.15, ypos[top] - AH / 2.0 - 0.1], color=UNKNOWN, lw=0.25, zorder=2)
        axa.text(xm, yb, nm, fontsize=vs.FS, ha="center", va="bottom", color=INK, style="italic" if nm != "OXA" else "normal", path_effects=HALO, zorder=6)
for r in rows:
    mg = [g for g in gby[r["row_id"]] if g["cls"] in ("MGE", "IS") and BP0 <= float(g["start"]) <= BP1]
    if not mg:
        continue
    if r["kind"] == "clinical":
        # 临床行: 只标 ISEScan 家族(每个 IS 一个标签, IS 之间距离近的错开不了就合并)
        grp = sorted([g for g in mg if g["typ"] == "IS"], key=lambda g: float(g["start"]))
        last_x = -1e9
        for g in grp:
            xm = (X(float(g["start"])) + X(min(float(g["end"]), BP1))) / 2.0
            if xm - last_x < 7.5:
                continue
            axa.text(xm, ypos[r["row_id"]] - AH / 2.0 - 0.3, g["label"], fontsize=vs.FS, ha="center", va="bottom", color=MGE_COLOR, path_effects=HALO, zorder=6)
            last_x = xm
        continue
    names = [g["label"].split()[0] for g in mg if g["label"].startswith("IS")]
    if not names:
        continue                                               # 只有泛称转座酶: 行名里已写 + transposase, 图上不再标 tnp
    nm = names[0]
    x_lo = min(X(float(g["start"])) for g in mg)
    x_hi = max(X(min(float(g["end"]), BP1)) for g in mg)
    axa.text((x_lo + x_hi) / 2.0, ypos[r["row_id"]] - AH / 2.0 - 0.3, nm, fontsize=vs.FS, ha="center", va="bottom", color=MGE_COLOR, path_effects=HALO, zorder=6)
vs.declare("a_names", "gene names above the top row; IS names above IS arrows")

# x 轴与比例尺
y_ax = Y_END + 2.0
axa.plot([X(-5000), X(10000)], [y_ax, y_ax], color=INK, lw=0.5, zorder=3)
for bp in (-5000, 0, 5000, 10000):
    axa.plot([X(bp), X(bp)], [y_ax, y_ax + 1.3], color=INK, lw=0.5)
    axa.text(X(bp), y_ax + 1.7, "%d" % (bp // 1000), fontsize=vs.FS, ha="center", va="top")
axa.text(X(2500), y_ax + 5.0, "Distance to OXA start (kb)", fontsize=vs.FS, ha="center", va="top")

# 图例: 每个基因一个色(与图 3 c 同一套, 两行); 同源带色标放在 x 轴那一行的左端
ly = y_ax + 8.6
gl_bottom, gl_right = legend_cols(axa, 1.5, ly, "Gene", locus_gene_legend_cols())
assert gl_right <= PW - 1.0, ("基因图例排出了面板", gl_right)
for k in range(60):
    axa.add_patch(Rectangle((1.5 + 18.0 * k / 60.0, y_ax + 3.4), 18.0 / 60.0 + 0.05, 1.8, fc=gray(80.0 + 20.0 * k / 59.0), ec="none"))
axa.text(21.0, y_ax + 4.3, "Ribbon identity 80–100%", fontsize=vs.FS, ha="left", va="center", color=INK2)
axa._mm = (0, 0, PW, A_H)
letter(axa, "a", dx=0.5, dy=-3.6)
A_END = gl_bottom

# ═════════════════════ b: 物种 × 座位基因检出比例 ═════════════════════
B_Y = 121.6
GENE_ORDER = [("gshB", "gshB"), ("rsmE", "rsmE"), ("endA", "endA"), ("sprT", "sprT"), ("pcp", "pcp"), ("OXA", "OXA"), ("Fis regulator", "Fis"), ("adhesin", "adhesin"), ("C39 peptidase", "C39"),
              ("curlin-assoc.", "curlin"), ("regulator", "reg.")]
by_sp = collections.defaultdict(dict)
n_win = {}
for o in occ:
    by_sp[o["group"]][o["gene"]] = (int(o["n_with"]), int(o["n_assessable"]))
    n_win[o["group"]] = int(o["n_windows"])
# 行: n >= 10 的命名种(按「主导等位 + n」排序) + unassigned + Other species
def dom_allele(sp):
    f = {g: (by_sp[sp][g][0] / by_sp[sp][g][1] if by_sp[sp][g][1] else 0) for g in ("OXA", "adhesin")}
    return 0 if f["OXA"] >= 0.5 else (1 if f["adhesin"] >= 0.5 else 2)
small = [s for s in by_sp if s not in ("unassigned", "Other species") and n_win[s] < 10]            # 窗口数 < 10 的物种并入 Other species, 这样图上各行 n 之和 = 窗口总数
for gname, _lab in GENE_ORDER:
    nu, de = by_sp["Other species"].get(gname, (0, 0))
    for s in small:
        a_, b_ = by_sp[s].get(gname, (0, 0))
        nu, de = nu + a_, de + b_
    by_sp["Other species"][gname] = (nu, de)
n_win["Other species"] += sum(n_win[s] for s in small)
named = [s for s in by_sp if s not in ("unassigned", "Other species") and n_win[s] >= 10 and s not in small]
assert sum(n_win[s] for s in named) + n_win["unassigned"] + n_win["Other species"] == sum(int(o["n_windows"]) for o in {(o["group"]): o for o in occ}.values())
named.sort(key=lambda s: (dom_allele(s), -n_win[s]))
sp_rows = named + ["unassigned", "Other species"]
BH0 = 2.75
BX, BY = 27.0, B_Y + 9.0
nb = len(GENE_ORDER)
CW = 4.4
BWID = CW * nb
axb = ax_mm(fig, BX, BY, BWID, BH0 * len(sp_rows))
axb.set_xlim(0, nb)
axb.set_ylim(len(sp_rows), 0)
ramp = [(1, 1, 1)] + [tuple(int(h[i:i + 2], 16) / 255.0 for i in (1, 3, 5)) for h in COUNT_COLOR]
from matplotlib.colors import LinearSegmentedColormap
CM = LinearSegmentedColormap.from_list("count", ramp)
for i, sp in enumerate(sp_rows):
    for j, (gname, _lab) in enumerate(GENE_ORDER):
        num, den = by_sp[sp].get(gname, (0, 0))
        if den == 0:
            axb.add_patch(Rectangle((j, i), 1, 1, fc=NA, ec="none", lw=0))
            continue
        axb.add_patch(Rectangle((j, i), 1, 1, fc=CM(num / den), ec="none", lw=0))
axb.set_yticks([])
axb.set_xticks([])
for s in axb.spines.values():
    s.set_visible(False)
axb.axvline(5, color=INK, lw=0.3, zorder=3)
axb.axvline(10, color=INK, lw=0.3, zorder=3)
for i, sp in enumerate(sp_rows):
    axb.text(-0.25, i + 0.5, ("S. " + sp.split()[1]) if sp.startswith("Shewanella ") else ("Unassigned" if sp == "unassigned" else sp), fontsize=vs.FS, ha="right", va="center", style="italic" if sp.startswith("Shewanella ") else "normal", color=INK, clip_on=False)
    axb.text(nb + 0.25, i + 0.5, "%d" % n_win[sp], fontsize=vs.FS, ha="left", va="center", color=INK2, clip_on=False)
axb.text(nb + 0.25, -0.35, "n", fontsize=vs.FS, ha="left", va="bottom", color=INK2, clip_on=False)       # 计数列的表头(独立审阅: 色标标题曾叠在它上面, 不知道它标的是什么)
for j, (gname, lab) in enumerate(GENE_ORDER):
    axb.text(j + 0.5, len(sp_rows) + 0.35, lab, fontsize=vs.FS, ha="center", va="top", rotation=90, color=INK, style="italic" if lab not in ("OXA",) else "normal")
# 参照基因箭头(挂在矩阵上方, 与列对齐)
axb_ref = ax_mm(fig, BX, B_Y + 2.2, BWID, 4.5)
axb_ref.set_xlim(0, nb)
axb_ref.set_ylim(1, 0)
axb_ref.axis("off")
for j, (gname, lab) in enumerate(GENE_ORDER):
    c = INK if gname == "OXA" else vs.CDS_COLOR[gname]
    strand = "-" if gname in ("gshB", "rsmE", "endA", "sprT", "pcp", "regulator") else "+"
    x0, x1 = j + 0.08, j + 0.92
    hl = 0.25
    if strand == "+":
        pts = [(x0, 0.2), (x1 - hl, 0.2), (x1, 0.5), (x1 - hl, 0.8), (x0, 0.8)]
    else:
        pts = [(x1, 0.2), (x0 + hl, 0.2), (x0, 0.5), (x0 + hl, 0.8), (x1, 0.8)]
    axb_ref.add_patch(Polygon(pts, closed=True, fc=c, ec="none", lw=0))
vs.declare("b_ref", "reference gene-arrow track above the columns")
axb_ref._mm = (BX, B_Y + 2.2, BWID, 4.5)
axb._mm = (BX, BY, BWID, BH0 * len(sp_rows))
letter(axb, "b", dx=-BX + 0.5, dy=9.8)
vs.declare("b", "species by locus-gene detection-frequency heatmap")
vs.declare("b_enc", "tile fill = sequential blue scale of fraction of genomes with the gene")
# 色标(0-100%)
cbx, cby = BX + BWID + 9.5, BY + 2.0
cax = ax_mm(fig, cbx - 0.5, cby, 3.0, 20.0)
cax.imshow(np.linspace(1, 0, 100)[:, None], aspect="auto", cmap=CM, extent=(0, 1, 0, 100))
cax.set_xticks([])
cax.yaxis.tick_right()
cax.set_yticks([0, 50, 100])
cax.set_yticklabels(["0", "50", "100"])
cax.tick_params(length=2.0, pad=1.0)
for s in cax.spines.values():
    s.set_linewidth(0.3)
cax.text(3.4, 50, "Genomes (%)", fontsize=vs.FS, ha="center", va="center", rotation=90, transform=cax.transData)
vs.declare("b_scale", "sequential colour bar 0-100 per cent")

# ═════════════════════ c: 到最近 IS 的距离 ECDF ═════════════════════
CX, CY, CW_, CH = 108.0, B_Y + 12.0, 27.0, 38.0
axc = ax_mm(fig, CX, CY, CW_, CH)
GRP = [("Class D intrinsic", INK, "Class D"), ("Other AMR", col("classD", "acquired"), "Other AMR")]
for gname, c, lab in GRP:
    es = [e for e in ecdf if e["group"] == gname]
    d = np.array([float(e["d_kb"]) for e in es])
    ob = np.array([float(e["observed"]) for e in es])
    lo = np.array([float(e["null_lo"]) for e in es])
    hi = np.array([float(e["null_hi"]) for e in es])
    axc.fill_between(d, lo, hi, step="post", color=c, alpha=(0.12 if c == INK else 0.20), lw=0, zorder=1)       # 零模型淡带: 墨色那组 alpha 0.12(合成后 L* > 88 = 背景浅灰, 不是灰阶数据填充)
    axc.step(d, ob, where="post", color=c, lw=1.0, zorder=3)
o48_ = [e for e in ecdf if e["group"] == "OXA-48-like intrinsic"]
axc.step([float(e["d_kb"]) for e in o48_], [float(e["observed"]) for e in o48_], where="post", color=LINEAGE_COLOR["OXA-48-like"], lw=1.0, zorder=3)
cr_ = [e for e in ecdf if e["group"] == "Core genes"]
axc.step([float(e["d_kb"]) for e in cr_], [float(e["observed"]) for e in cr_], where="post", color=INK2, lw=0.8, ls=(0, (1.0, 1.2)), zorder=4)
cl_ = [e for e in ecdf if e["group"] == "Clinical blaOXA-48"]
axc.step([float(e["d_kb"]) for e in cl_], [float(e["observed"]) for e in cl_], where="post", color=INK, lw=1.0, ls=(0, (3.0, 1.6)), zorder=3)
vs.declare("c", "step-line ECDF of distance to nearest IS")
vs.declare("c_null", "pale band = random-placement null range")
axc.set_xscale("log")
axc.set_xlim(0.05, 700)
axc.set_ylim(0, 1.0)
axc.set_xticks([0.1, 1, 10, 100])
axc.set_xticklabels(["0.1", "1", "10", "100"])
axc.set_yticks([0, 0.5, 1.0])
axc.set_yticklabels(["0", "50", "100"])
axc.minorticks_off()
vs.clean(axc)
axc.set_xlabel("Nearest IS (kb)", labelpad=1.0)
axc.set_ylabel("Genes within distance (%)", labelpad=1.0)
nC = {e["group"]: int(e["n"]) for e in ecdf}
LEG = [("Other AMR", col("classD", "acquired"), "-"), ("Class D", INK, "-"), ("OXA-48-like", LINEAGE_COLOR["OXA-48-like"], "-"), ("Core genes", INK2, (0, (1.0, 1.2))), ("Clinical", INK, (0, (3.0, 1.6)))]
LEGN = {"Other AMR": nC["Other AMR"], "Class D": nC["Class D intrinsic"], "OXA-48-like": nC["OXA-48-like intrinsic"], "Core genes": nC["Core genes"], "Clinical": nC["Clinical blaOXA-48"]}
for k, (lab, c, ls_) in enumerate(LEG):
    yy = CY - 16.8 + 3.2 * k
    fig.add_artist(__import__("matplotlib").lines.Line2D([(CX - 5.0) / PW, (CX - 1.0) / PW], [1 - yy / H_MM, 1 - yy / H_MM], color=c, lw=1.0, ls=ls_, transform=fig.transFigure))
    fig.text((CX + 0.5) / PW, 1 - yy / H_MM, "%s (%d)" % (lab, LEGN[lab]), fontsize=vs.FS, color=INK, ha="left", va="center")
axc._mm = (CX, CY, CW_, CH)
letter(axc, "c", dx=-10.5, dy=15.2)

# ═════════════════════ d: GC 百分位 ═════════════════════
DX, DY, DW, DH = 142.0, B_Y + 12.0, 25.0, 38.0
axd = ax_mm(fig, DX, DY, DW, DH)
LINS = ["OXA-55-like", "OXA-48-like", "OXA-548-like", "OXA-900-like", "Acquired-type"]
rng = np.random.default_rng(20261001)
axd.add_patch(Rectangle((-0.6, 0.05), len(LINS) + 0.2, 0.90, fc=UNKNOWN, ec="none", alpha=0.35, zorder=0))
vs.declare("d_band", "pale band = typical 5-95 per cent range")
for i, lin in enumerate(LINS):
    v = np.array([float(g["cds_pctile"]) for g in gc if g["lineage"] == lin])
    if len(v) == 0:
        continue
    c = LINEAGE_COLOR[lin]
    bp = axd.boxplot([v], positions=[i], widths=0.55, showfliers=False, patch_artist=True, zorder=2,
                     boxprops=dict(fc="none", ec=INK2, lw=0.5), whiskerprops=dict(color=INK2, lw=0.5), capprops=dict(color=INK2, lw=0.5), medianprops=dict(color=INK2, lw=0.6))
    axd.scatter(i + rng.uniform(-0.2, 0.2, len(v)), v, s=2.2, color=c, lw=0, zorder=3, clip_on=False)
vs.declare("d", "box-and-whisker with jittered dots per lineage")
axd.set_xlim(-0.6, len(LINS) - 0.4)
axd.set_ylim(0, 1)
axd.set_xticks(range(len(LINS)))
axd.set_xticklabels([l.replace("-like", "").replace("Acquired-type", "Acq.") for l in LINS], rotation=90, fontsize=vs.FS, ha="center", va="top")
axd.set_yticks([0, 0.5, 1])
axd.set_yticklabels(["0", "50", "100"])
axd.tick_params(axis="x", length=0, pad=1.0)
vs.clean(axd)
axd.set_ylabel("GC percentile (%)", labelpad=1.0)
axd._mm = (DX, DY, DW, DH)
letter(axd, "d", dx=-10.5, dy=15.2)

out = vs.save(fig, "S6")
vs.write_stats("S6")
print("saved", out, "hero 末端 y=%.1f mm, 页高 %.0f; b 行数 %d" % (A_END, H_MM, len(sp_rows)))
