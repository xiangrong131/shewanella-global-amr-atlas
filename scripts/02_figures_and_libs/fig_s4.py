#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
S4 (v30: 原 S16; v19 的 F3, v20 起降为补充图; 内容与版面不变, 只改图号) · D 类酶的四个谱系: 与已收录等位的关系(扇形蛋白树)· 哪些物种之间共有等位(种 × 种矩阵)· 宿主树与 OXA 基因树的对接图 · OXA 与六个邻近基因跟宿主树的一致程度。
a  蛋白最大似然树(362 个叶: 248 个本属唯一蛋白 + 114 个参考等位)画成半圆扇形: 谱系底色楔 + 三圈(谱系 · 携带者物种 · 与已收录等位逐字一致)+ 谱系名与已收录等位名直标
                                          ← 36691392 Fig. 3 A(半圆扇形树 + 同心轨道; 库内)· 40471180 Fig. 3(本属 OXA-48 样变体的圆形树 + 同心环; Microb Genom 2025)· 40471180 Fig. 2(OXA-48 样蛋白的支序图, 叶名 = OXA 编号)
b  108 个等位(带 >= 2 条已定种序列)在 15 个已定种里的共有矩阵: 对角 = 该种携带的等位数, 非对角 = 两个种共有的等位数(只在非对角写数); 行列按队列树的物种顺序, 上缘与左缘是物种色带
                                          ← 38001096 Fig. 2 c(种 × 种共享 AMR 基因数的对称热矩阵 + 类别色带 + 对数色标)· 40108131 Fig. 2 b(格内写数)
c  112 个完整 / 染色体级基因组: 宿主树(左)与 OXA 基因树(右)的对接图, 连线 = 同一个基因组, 按物种着色, 黑线 = OXA 树里最近邻不在同一物种的基因组
                                          ← 40593598 Fig. 6 C(两棵系统树的 tanglegram + 连线)(本属文献 36471715 Fig. 1 把 OXA 基因树与 S. xiamenensis 基因组树并排画, 没有连线)
d  OXA 与六个邻近基因: 各自基因树与宿主树的两两距离的 Spearman rho(淡带 = 56 个 tip 的 200 次子样本范围, 刻度 = 全部 112 个)
                                          ← 用户规则 L0.3 明文认可的「淡带 + 饱和竖刻度」(SCI_FIGURE_RULES.md)
INPUT : 03_results/f3/{tree_nodes,tips,lineage_check,ref_labels}.tsv(prep_f3.py) · 03_results/f2mst/{nodes,species_comp}.tsv · summary.json(prep_allele_mst.py) · 03_results/f3asr/{tree_rooted.nwk,tip_states.tsv}
        03_results/f3cophylo/complete/{tangle_host_segs,tangle_gene_segs,tangle_tips,gene_congruence}.tsv(prep_tangle_complete.py)
OUTPUT: 04_figures/S4.pdf|png(DEV13=1 时写到 _dev13/)· 03_results/f2mst/shared_matrix_drawn.tsv · 03_results/f3cophylo/complete/{rho_drawn.tsv, tangle_drawn.json}
四个面板四个分母: a = 248 个唯一蛋白 + 114 个参考; b = 108 个带 >= 2 条已定种序列的等位; c = 112 个完整 / 染色体级基因组; d = 同一批 112 个基因组的 6,216 对。
v19: 用户指出「最小生成树一般是 MLST 分型用的, 没见过用在基因分析上」—— 登记过的四张 MST 真图(38629492 · 40675954 · 37722404 · 41363859)节点全是 ST / 分离株, 没有一张以基因等位为节点; 本版去掉等位 MST(F3 b 与 S15)与距离秩热图, 换成上面三种在基因树 / 宿主树比较里常见的形态。
"""
import collections, csv, json, math, os, sys
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection, PatchCollection
from matplotlib.patches import Rectangle, Wedge, Circle
import vstyle as vs
from vstyle import INK, INK2, GREY, NA, UNKNOWN, ax_mm, letter, legend_block, sp_color, OTHER, UNASSIG
from _pal import col

PROJ, PW = vs.W, vs.W_MM
R3 = PROJ + "/03_results/f3"
H_MM = 170.0
DEV = os.environ.get("DEV13") == "1"
LINEAGES = ["OXA-48-like", "OXA-55-like", "OXA-548-like", "OXA-900-like", "Acquired-type"]
COH = LINEAGES[:4]
LCOL = {"OXA-48-like": col("classD", "OXA-48fam"), "OXA-55-like": col("classD", "OXA-55fam"), "OXA-548-like": col("classD", "OXA-548fam"),
        "OXA-900-like": col("classD", "putrefaciens"), "Acquired-type": col("classD", "acquired"), "Other reference": UNKNOWN}
sys.setrecursionlimit(100000)
fig = vs.fig_mm(H_MM)


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


nodes = pd.read_csv(R3 + "/tree_nodes.tsv", sep="\t")
tips = pd.read_csv(R3 + "/tips.tsv", sep="\t", keep_default_na=False)
lin = pd.read_csv(R3 + "/lineage_check.tsv", sep="\t").set_index("lineage")
rlab = pd.read_csv(R3 + "/ref_labels.tsv", sep="\t")
NT = len(tips)
assert (tips.order.values == np.arange(NT)).all()
tip_of_name = {r.tip: int(r.order) for r in tips.itertuples()}

# ═════════════════════ a: 半圆(扇形)蛋白树 ═════════════════════
# 出处(本属文献主图): 40471180 Fig. 3(圆形树 + 同心环 + 圈外符号, 本属 OXA-48 样变体)· 41984096 Fig. 1(圆形树 + 同心环); 蛋白树的标注参照 40471180 Fig. 2(叶名 = OXA 编号)
A_X, A_Y, A_W, A_H = 0.0, 3.0, 170.0, 80.0
A_BOTTOM = A_Y + A_H
axa = ax_mm(fig, A_X, A_Y, A_W, A_H)
axa.set_xlim(-A_W / 2.0, A_W / 2.0)
axa.set_ylim(-4.0, A_H - 4.0)
axa.axis("off")
nd = nodes.set_index("nid")
kids = collections.defaultdict(list)
for r in nodes.itertuples():
    if r.parent >= 0:
        kids[r.parent].append(r.nid)
SPAN, PAD = 172.0, 4.0                                  # 扇形张角 172°(两端各留 4°), 第 0 个叶在左端, 顺时针
STEP = SPAN / NT
TH = lambda i: math.radians(180.0 - PAD - STEP * (i + 0.5))
ang, span = {}, {}


def walk(n):
    if nd.is_leaf[n]:
        i = tip_of_name[nd.name[n]]
        ang[n], span[n] = TH(i), (i, i)
        return
    for c in kids[n]:
        walk(c)
    ang[n] = 0.5 * (ang[kids[n][0]] + ang[kids[n][-1]])
    span[n] = (min(span[c][0] for c in kids[n]), max(span[c][1] for c in kids[n]))


root = int(nodes[nodes.parent < 0].nid.iloc[0])
walk(root)
R_TREE = 46.0
HGT = {}


def hgt(n):
    if n not in HGT:
        HGT[n] = 0.0 if nd.is_leaf[n] else max(hgt(c) + float(nd.dist[c]) for c in kids[n])
    return HGT[n]


HROOT = hgt(root)
for n_ in nodes.nid:
    hgt(n_)
RAD = {n: R_TREE * (1.0 - (HGT[n] / HROOT) ** 0.45) for n in nodes.nid}      # 半径 = 1 − (到最远 tip 的距离 / 根高度)^0.45: 展开浅分支, tip 对齐在外缘; 拓扑不变, 枝长不按比例
xy = lambda r_, a_: (r_ * math.cos(a_), r_ * math.sin(a_))
R0 = R_TREE + 1.4
W1, W2, W3, GP = 3.0, 3.0, 1.6, 0.4
R_END = R0 + W1 + GP + W2 + GP + W3
for l in COH:                                             # 谱系底色楔(四个主谱系的 MRCA 支)
    lo, hi = span[int(lin.loc[l, "mrca_nid"])]
    axa.add_patch(Wedge((0, 0), R0 - 0.4, math.degrees(TH(hi)) - STEP / 2.0, math.degrees(TH(lo)) + STEP / 2.0, fc=LCOL[l], ec="none", alpha=0.18, zorder=0, lw=0))
vs.declare("a_sector", "clade background bands")
for l in COH:                                             # 谱系名直接写在自己的楔里(切线方向, 放在树枝与环之间的空白处)
    lo, hi = span[int(lin.loc[l, "mrca_nid"])]
    am = 0.5 * (math.degrees(TH(lo)) + math.degrees(TH(hi)))
    rr = 0.50 * R_TREE if l != "OXA-900-like" else 0.80 * R_TREE
    rot = am - 90.0
    axa.text(rr * math.cos(math.radians(am)), rr * math.sin(math.radians(am)), l, fontsize=vs.FS, fontweight="bold", color=INK, rotation=rot, rotation_mode="anchor", ha="center", va="center", zorder=6)
from matplotlib.colors import to_rgb as _to_rgb
_BC = {}


def br_col(l_):
    if l_ not in LCOL:
        return INK2
    if l_ not in _BC:
        r_, g_, b_ = _to_rgb(LCOL[l_])
        k_ = _to_rgb(INK)
        _BC[l_] = tuple(0.62 * x + 0.38 * y for x, y in zip((r_, g_, b_), k_))
    return _BC[l_]


by_c = collections.defaultdict(list)
for r in nodes.itertuples():
    c_ = br_col(r.lineage)
    if r.parent >= 0:
        by_c[c_].append([xy(RAD[r.parent], ang[r.nid]), xy(RAD[r.nid], ang[r.nid])])
    if not r.is_leaf:
        a0, a1 = ang[kids[r.nid][0]], ang[kids[r.nid][-1]]
        th_ = np.linspace(a0, a1, max(2, int(abs(a1 - a0) / 0.03) + 2))
        by_c[c_].append(list(zip(RAD[r.nid] * np.cos(th_), RAD[r.nid] * np.sin(th_))))
for c_, segs in by_c.items():
    axa.add_collection(LineCollection(segs, colors=c_, linewidths=0.3, capstyle="butt", zorder=3))
vs.declare("a", "circular protein tree with concentric annotation rings")


def ring(r_in, w, color_of):
    patches, colors = [], []
    for t_ in tips.itertuples():
        c_ = color_of(t_)
        if c_ is None:
            continue
        a_ = math.degrees(TH(int(t_.order)))
        patches.append(Wedge((0, 0), r_in + w, a_ - STEP / 2.0, a_ + STEP / 2.0, width=w))
        colors.append(c_)
    axa.add_collection(PatchCollection(patches, facecolors=colors, edgecolors=colors, linewidths=0.25, zorder=4))


def species_of(t_):
    if t_.kind != "S":
        return NA
    n_sp = int(float(t_.n_species or 0))
    if n_sp == 1:
        return sp_color(str(t_.species))
    return INK2                                          # 多个物种共有的等位


ring(R0, W1, lambda t_: LCOL.get(t_.lineage, UNKNOWN))
ring(R0 + W1 + GP, W2, species_of)
ring(R0 + W1 + GP + W2 + GP, W3, lambda t_: INK if (t_.kind == "S" and int(float(t_.exact_catalogued or 0)) == 1) else None)
vs.declare("a_rings", "three concentric rings: lineage, carrier species, exact catalogued allele")
# 直标: 参考等位里的谱系创始者与外群家族(ref_labels.tsv)+ 与已收录等位逐字一致且 >= 10 个基因组的本属等位(写已收录目录里的名字); 沿径向写, 角度按最小间隔排开, 带引线
labs0 = [(TH(tip_of_name[r.tip]), r.text) for r in rlab.itertuples()]
have = {t_ for _, t_ in labs0}
for t_ in tips.itertuples():
    if t_.kind == "S" and int(float(t_.exact_catalogued or 0)) == 1 and int(float(t_.n_sequences or 0)) >= 10:
        nm_ = "/".join(x.replace("bla", "") for x in str(t_.catalogued_alleles).split(";") if x)
        assert nm_, ("逐字一致的本属等位没有已收录名", t_.tip)
        if nm_ not in have:
            labs0.append((TH(int(t_.order)), nm_))
            have.add(nm_)
R_LAB = R_END + 2.0
lab = sorted(labs0, reverse=True)                         # 角度从大(左)到小(右)
MINSEP = 2.7 / R_LAB
la = [l[0] for l in lab]
for k in range(1, len(la)):
    la[k] = min(la[k], la[k - 1] - MINSEP)
for k in range(len(la) - 2, -1, -1):
    la[k] = max(la[k], la[k + 1] + MINSEP) if la[k] - MINSEP < la[k + 1] else la[k]
n_alab = 0
for (a0, txt), a1 in zip(lab, la):
    axa.plot([xy(R_END + 0.3, a0)[0], xy(R_LAB - 0.5, a1)[0]], [xy(R_END + 0.3, a0)[1], xy(R_LAB - 0.5, a1)[1]], color=INK2, lw=0.25, zorder=4)
    deg = math.degrees(a1)
    left = deg > 90.0
    x_, y_ = xy(R_LAB, a1)
    axa.text(x_, y_, txt, fontsize=vs.FS, ha="right" if left else "left", va="center", rotation=deg - 180.0 if left else deg, rotation_mode="anchor", color=INK)
    n_alab += 1
vs.declare("a_labels", "reference allele names around the tree")
print("S4 a(扇形): 叶 %d, 名字 %d 个" % (NT, n_alab))
axa._mm = (A_X, A_Y, A_W, A_H)
letter(axa, "a", dx=1.0, dy=-1.0)

# ═════════════════════ 第二行: b 种 × 种共有等位矩阵 · c 宿主树 ↔ OXA 基因树对接图 · d 邻近基因对照 ═════════════════════
B_Y, B_H = A_BOTTOM + 3.0, 62.0
RM = PROJ + "/03_results/f2mst"
RT = PROJ + "/03_results/f3cophylo/complete"
nodes_m, comp_m = tsv(RM + "/nodes.tsv"), tsv(RM + "/species_comp.tsv")
msum = json.load(open(RM + "/summary.json"))["lineages"]
spp = collections.Counter()
for r in comp_m:
    spp[r["species"]] += int(r["n"])
sp_known = {s for s in vs.PAL["species"]}
short = lambda s_: s_.replace("Shewanella ", "S. ")
axl = ax_mm(fig, 0, 0, PW, H_MM)                         # 全页绝对坐标层(图例 / 色标文字), 在所有面板之下
axl.set_xlim(0, PW)
axl.set_ylim(H_MM, 0)
axl.axis("off")
axl.set_zorder(-1)

# ───────────── b: 种 × 种共有等位数 ─────────────
# 出处: 38001096 Fig. 2 c(种 × 种共享 AMR 基因数的对称热矩阵, 类别色带在上缘与左缘, 对数色标, 对角画出)· 格内写数 40108131 Fig. 2 b
# 单元 = 带 >= 2 条已定种序列的等位(物种私有性检验的同一批, 共 108 个); 对角 = 该种携带的这类等位数, 非对角 = 两个种都携带的等位数。
from itertools import combinations
from ete3 import Tree
from matplotlib.colors import to_rgb, LogNorm
comp_by = collections.defaultdict(dict)
for r in comp_m:
    comp_by[(r["lineage"], int(r["node"]))][r["species"]] = int(r["n"])
tested = []
for r in nodes_m:
    if r["kind"] != "S":
        continue
    d_ = {s_: k_ for s_, k_ in comp_by[(r["lineage"], int(r["node"]))].items() if s_ != "unassigned"}
    if sum(d_.values()) >= 2:
        tested.append((r["lineage"], int(r["node"]), d_))
for L_ in COH:                                             # 画的正是检验的那批, 混合等位数也逐谱系一致
    assert sum(1 for l_, _, _ in tested if l_ == L_) == msum[L_]["n_alleles_multi"], L_
    assert sum(1 for l_, _, d_ in tested if l_ == L_ and len(d_) >= 2) == msum[L_]["n_mixed_obs"], L_
_t = Tree(PROJ + "/03_results/f3asr/tree_rooted.nwk", format=1)
_leaf_pos = {lf.name: i for i, lf in enumerate(_t.get_leaves())}
_pos_by_sp = collections.defaultdict(list)
for r in tsv(PROJ + "/03_results/f3asr/tip_states.tsv"):
    if r["accession"] in _leaf_pos:
        _pos_by_sp[r["species"]].append(_leaf_pos[r["accession"]])
SPB = sorted({s_ for _, _, d_ in tested for s_ in d_})
assert all(s_ in _pos_by_sp for s_ in SPB), [s_ for s_ in SPB if s_ not in _pos_by_sp]
SPB.sort(key=lambda s_: float(np.mean(_pos_by_sp[s_])))     # 行列顺序 = 队列树里各种基因组的平均位置(系统发育顺序)
NB_ = len(SPB)
ib = {s_: i for i, s_ in enumerate(SPB)}
MS = np.zeros((NB_, NB_), dtype=int)
for _, _, d_ in tested:
    ss_ = sorted(d_, key=lambda s_: ib[s_])
    for a_ in ss_:
        MS[ib[a_], ib[a_]] += 1
    for a_, b_ in combinations(ss_, 2):
        MS[ib[a_], ib[b_]] += 1
        MS[ib[b_], ib[a_]] += 1
assert int(np.trace(MS)) == sum(len(d_) for _, _, d_ in tested)
assert int((MS.sum() - np.trace(MS)) // 2) == sum(len(d_) * (len(d_) - 1) // 2 for _, _, d_ in tested)
n_shared_alleles = sum(1 for _, _, d_ in tested if len(d_) >= 2)
VMAXB = 40
NORMB = LogNorm(vmin=1, vmax=VMAXB)
cm_b = lambda v_: vs.SEQ_CMAP(0.18 + 0.82 * float(NORMB(v_)))            # 1 个等位也要和「零」分得开: 色阶从 0.18 起
rgb = np.zeros((NB_, NB_, 3))
for i_ in range(NB_):
    for j_ in range(NB_):
        rgb[i_, j_] = to_rgb(NA) if MS[i_, j_] == 0 else cm_b(MS[i_, j_])[:3]
CS_, NW_ = 2.8, 19.8
MX0, MY0 = NW_ + 2.4, B_Y + 6.2
axm = ax_mm(fig, MX0, MY0, NB_ * CS_, NB_ * CS_)
axm.imshow(rgb, aspect="auto", interpolation="nearest", extent=(0, NB_, NB_, 0))
axm.hlines(np.arange(1, NB_), 0, NB_, color="white", lw=0.3)
axm.vlines(np.arange(1, NB_), 0, NB_, color="white", lw=0.3)
axm.set_xlim(0, NB_)
axm.set_ylim(NB_, 0)
axm.axis("off")
vs.declare("b_matrix", "symmetric species-by-species heat matrix of shared alleles")
vs.declare("b_enc", "cell colour = number of alleles on a log ramp, grey = none")
for i_ in range(NB_):
    for j_ in range(NB_):
        if i_ != j_ and MS[i_, j_] > 0:
            axm.text(j_ + 0.5, i_ + 0.5, str(MS[i_, j_]), fontsize=vs.FS, ha="center", va="center", color=INK)
vs.declare("b_values", "counts printed in the off-diagonal cells")
axs_t = ax_mm(fig, MX0, MY0 - 2.2, NB_ * CS_, 1.8)
axs_t.imshow(np.array([[to_rgb(sp_color(s_)) for s_ in SPB]]), aspect="auto", interpolation="nearest")
axs_t.axis("off")
axs_l = ax_mm(fig, MX0 - 2.2, MY0, 1.8, NB_ * CS_)
axs_l.imshow(np.array([[to_rgb(sp_color(s_))] for s_ in SPB]), aspect="auto", interpolation="nearest")
axs_l.axis("off")
vs.declare("b_strip", "species colour ribbons on the top and left margins")
axn = ax_mm(fig, 0, MY0, NW_ - 0.2, NB_ * CS_)
axn.set_xlim(0, NW_ - 0.2)
axn.set_ylim(NB_ * CS_, 0)
axn.axis("off")
for i_, s_ in enumerate(SPB):
    axn.text(NW_ - 0.6, (i_ + 0.5) * CS_, s_.split()[-1], fontsize=vs.FS, ha="right", va="center", style="italic", color=INK)
CBY = MY0 + NB_ * CS_ + 3.0
axcb = ax_mm(fig, MX0, CBY, 30.0, 1.6)
_g = np.exp(np.linspace(0.0, np.log(VMAXB), 256))
axcb.imshow(np.array([[cm_b(v_)[:3] for v_ in _g]]), aspect="auto", interpolation="nearest")
axcb.set_xticks([0, 255.0 * np.log(10) / np.log(VMAXB), 255])
axcb.set_xticklabels(["1", "10", str(VMAXB)])
axcb.set_yticks([])
axcb.tick_params(length=1.4, pad=1.0)
for sp_ in axcb.spines.values():
    sp_.set_visible(False)
axl.text(MX0 + 31.5, CBY + 0.9, "Alleles", fontsize=vs.FS, ha="left", va="center", color=INK)
vs.declare("b_colorbar", "colour bar on a log scale")
axbl = ax_mm(fig, 0, B_Y, 10.0, 6.0)
axbl.axis("off")
letter(axbl, "b", dx=0.4, dy=-1.0)
print("S4 b: %d 个种, %d 个等位(其中 %d 个在 >= 2 个种里), 对角最大 %d" % (NB_, len(tested), n_shared_alleles, int(np.diag(MS).max())))

# ───────────── c: 宿主树 ↔ OXA 基因树的对接图(112 个完整 / 染色体级基因组) ─────────────
# 出处: 40593598 Fig. 6 C(两棵系统树的 tanglegram, 连线 = 同一个个体); 本属 36471715 Fig. 1 把 OXA 基因树与 S. xiamenensis 基因组树并排画, 没有连线
C_X, C_W = 68.5, 66.0
axc = ax_mm(fig, C_X, B_Y, C_W, B_H)
axc.set_xlim(0, C_W)
axc.set_ylim(B_H, 0)
axc.axis("off")
hseg, gseg, ttips = tsv(RT + "/tangle_host_segs.tsv"), tsv(RT + "/tangle_gene_segs.tsv"), tsv(RT + "/tangle_tips.tsv")
assert len(ttips) == 112
TOPC, YSPAN = 6.5, 51.0
yscale = YSPAN / (len(ttips) - 1)
HX0, HX1 = 0.3, 16.3
GX0, GX1 = C_W - 0.3, C_W - 16.3                           # 基因树镜像: 根在右, tip 在左
hs_, gs_ = [], []
for r in hseg:
    x0, y0, x1, y1 = float(r["x0"]), float(r["y0"]), float(r["x1"]), float(r["y1"])
    hs_.append([(HX0 + x0 * (HX1 - HX0), TOPC + y0 * yscale), (HX0 + x1 * (HX1 - HX0), TOPC + y1 * yscale)])
for r in gseg:
    x0, y0, x1, y1 = float(r["x0"]), float(r["y0"]), float(r["x1"]), float(r["y1"])
    gs_.append([(GX0 + x0 * (GX1 - GX0), TOPC + y0 * yscale), (GX0 + x1 * (GX1 - GX0), TOPC + y1 * yscale)])
axc.add_collection(LineCollection(hs_, colors=INK2, linewidths=0.25, capstyle="butt", zorder=2))
axc.add_collection(LineCollection(gs_, colors=INK2, linewidths=0.25, capstyle="butt", zorder=2))
vs.declare("c_trees", "host tree and gene tree drawn as mirrored phylograms")
sp_grp = lambda s_: s_ if s_ in vs.PAL["species"] and s_ != "unassigned" else ("unassigned" if s_ == "unassigned" else "Other species")
conn_ok, conn_bad = [], []
for r in ttips:
    seg = [(HX1, TOPC + int(r["y_host"]) * yscale), (GX1, TOPC + int(r["y_gene"]) * yscale)]
    (conn_bad if r["oxa_nn_discordant"] == "1" else conn_ok).append((seg, sp_color(sp_grp(r["species"]))))
axc.add_collection(LineCollection([s_ for s_, _ in conn_ok], colors=[c_ for _, c_ in conn_ok], linewidths=0.35, zorder=3))
axc.add_collection(LineCollection([s_ for s_, _ in conn_bad], colors=INK, linewidths=0.6, zorder=4))
vs.declare("c_links", "tip-to-tip connecting lines coloured by species; discordant tips in black")
axc.text(HX0, 1.0, "Host tree", fontsize=vs.FS, ha="left", va="top", color=INK)
axc.text(GX0, 1.0, "OXA gene tree", fontsize=vs.FS, ha="right", va="top", color=INK)
axc._mm = (C_X, B_Y, C_W, B_H)
letter(axc, "c", dx=0.0, dy=-1.0)
print("S4 c: %d 条连线, 其中黑线 %d 条, %d 个物种" % (len(ttips), len(conn_bad), len({r["species"] for r in ttips})))

# ───────────── d: OXA 与六个邻近基因跟宿主树的一致程度(两两距离的 Spearman rho) ─────────────
# 淡带 = 56 个 tip 的 200 次子样本范围, 刻度 = 全部 112 个基因组; 用户规则 L0.3 明文认可的形态
D_X, D_W = 138.5, 31.5
gcm = tsv(RT + "/gene_congruence.tsv")
assert sorted(r["gene"] for r in gcm) == sorted(["gshB", "rsmE", "endA", "sprT", "pcp", "OXA", "regulator"])
gcm.sort(key=lambda r: -float(r["rho"]))
assert [r["gene"] for r in gcm].index("OXA") == 0 and int(next(r for r in gcm if r["gene"] == "OXA")["rank"]) == 1, "OXA 不再是 rho 第 1: 图与图注要跟着改"
axd = ax_mm(fig, D_X, B_Y, D_W, B_H)
axd.set_xlim(0, D_W)
axd.set_ylim(B_H, 0)
axd.axis("off")
PX0, PX1 = 14.5, 30.0
RHD, TOPD = 5.2, 9.0
xr_ = lambda v_: PX0 + (v_ - 0.6) / 0.4 * (PX1 - PX0)
for k_, r in enumerate(gcm):
    yc = TOPD + (k_ + 0.5) * RHD
    is_o = r["gene"] == "OXA"
    axd.text(PX0 - 1.8, yc, r["gene"], fontsize=vs.FS, ha="right", va="center", style="normal" if is_o else "italic", fontweight="bold" if is_o else "normal", color=INK)
    vs.band_tick_h(axd, yc, xr_(float(r["sub_lo"])), xr_(float(r["sub_hi"])), xr_(float(r["rho"])), vs.EFFECT_DARK if is_o else vs.EFFECT_MID, h=1.7, tick_h=2.6, alpha=0.40, lw=1.1)
yax = TOPD + len(gcm) * RHD + 1.0
axd.plot([PX0, PX1], [yax, yax], color=INK, lw=0.5)
for v_, t_ in ((0.6, "0.6"), (0.8, "0.8"), (1.0, "1")):
    axd.plot([xr_(v_), xr_(v_)], [yax, yax + 1.1], color=INK, lw=0.5)
    axd.text(xr_(v_), yax + 1.4, t_, fontsize=vs.FS, ha="center", va="top")
axd.text((PX0 + PX1) / 2.0, yax + 5.3, "ρ vs host tree", fontsize=vs.FS, ha="center", va="top")
vs.declare("d_bands", "pale band plus saturated tick per row")
axd._mm = (D_X, B_Y, D_W, B_H)
letter(axd, "d", dx=0.0, dy=-1.0)
print("S4 d: ρ(OXA) = %.2f, 邻近基因 %.2f–%.2f" % (float(gcm[0]["rho"]), min(float(r["rho"]) for r in gcm[1:]), max(float(r["rho"]) for r in gcm[1:])))

# ═════════════════════ 图例 ═════════════════════
LGY = B_Y + B_H + 4.0
legend_block(axl, 3.0, LGY, "Lineage (a)", [(l, LCOL[l]) for l in LINEAGES] + [("Other reference", LCOL["Other reference"])], ncol=2, col_w=27.0, row_h=3.0, tgap=1.25)
present = [s for s, _ in spp.most_common() if s in sp_known and s != "unassigned"]
sp_items = [(s.replace("Shewanella ", "S. "), sp_color(s)) for s in present] + [("Other species", OTHER)]
if spp.get("unassigned"):
    sp_items.append(("Unassigned", UNASSIG))
legend_block(axl, 58.0, LGY, "Species (a–c)", sp_items + [("Several species", INK2)], ncol=3, col_w=22.0, row_h=3.0, tgap=1.25)
ys2 = LGY + 3.0 * 1.25 + 3.0 * 3 + 0.2                  # 谱系图例 3 行之后的第 4 行(与物种图例第 4 行同高)
axl.add_patch(Rectangle((3.0 + 0.6, ys2 - 1.1), 0.6, 2.2, fc=INK, ec="none"))
axl.text(3.0 + 2.8, ys2, "Exact match (a)", fontsize=vs.FS, ha="left", va="center")
axl.plot([3.0 + 30.0, 3.0 + 32.3], [ys2, ys2], color=INK, lw=0.7)
axl.text(3.0 + 33.4, ys2, "Discordant tip (c)", fontsize=vs.FS, ha="left", va="center")
if not DEV:                                                      # 记录文件在存图之前写(门 G8: 图要比依赖新); 图注与台账读它们, 与图上画的同一个量
    with open(RM + "/shared_matrix_drawn.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("species_a\tspecies_b\tn_alleles\n")
        for i_ in range(NB_):
            for j_ in range(i_, NB_):
                fh.write("%s\t%s\t%d\n" % (SPB[i_], SPB[j_], MS[i_, j_]))
    with open(RT + "/rho_drawn.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("gene\trho\tsub_lo\tsub_hi\trank\n")
        for r in gcm:
            fh.write("%s\t%s\t%s\t%s\t%s\n" % (r["gene"], r["rho"], r["sub_lo"], r["sub_hi"], r["rank"]))
    json.dump(dict(n_links=len(ttips), n_black=len(conn_bad), n_species=len({r["species"] for r in ttips}), n_tested=len(tested), n_shared_alleles=n_shared_alleles, n_species_matrix=NB_), open(RT + "/tangle_drawn.json", "w"), indent=1)
out = vs.save(fig, "S4" if not DEV else "S4dev", outdir=None if not DEV else PROJ + "/_dev13")
if not DEV:
    vs.write_stats("S4")
print("saved", out, "页高 %.0f; 图例底 %.1f" % (H_MM, ys2 + 2.0))
