#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v13 · 宿主树 ↔ OXA 基因树的对接图, 只用完整/染色体级基因组(K2 的 767 个窗口里 112 个): 一个 tip 一个宿主, 图上能读。
INPUT : 03_results/f3asr/tree_rooted.nwk(队列树, 中点定根) · 03_results/f3cophylo/genes/*.tree(7 个座位基因的 K2 基因树, 归档输入) · 03_results/f3cophylo/tangle_tips.tsv(767 个窗口)
        backbone/cohort_qc.tsv(装配等级 · ani_species)
OUTPUT: 03_results/f3cophylo/complete/{tangle_host_segs, tangle_gene_segs, tangle_tips, gene_congruence}.tsv · summary.json
        v17 新增 pair_distances.tsv = 112 个基因组的 6,216 对: 宿主树距离 · 7 个座位基因各自的基因树距离 · 是否同种(F3 c 的两两距离散点)。对接图本身 v17 起不再画, 四张坐标表保留

为什么: F3 c 的 767 个 tip 对接图线太密(用户: 占版面又乱); 完整基因组的 112 个 tip(19 个物种)是图 3 b/d 与图 4 同一批「结构」基因组, 一条线一个宿主。
全部统计在这 112 个 tip 上**重算**(不从 767 的表里抽): 与 K2 同口径 ——
  ① 全部 tip 对的 patristic 距离 Spearman ρ(宿主树 vs 基因树), 并给 56 个 tip 的子样本范围(200 次, 不放回);
  ② 最近邻不一致: 每个 tip 在基因树里的最近邻(距离并列者全取)是否至少有一个同种, 全不是 = 不一致; 以及「只有该基因不一致」的个数。
对接图的画法与 prep_cophylo_tangle.py 相同(只换子树次序的解缠启发式; 横轴 = 1 − (节点高度/根高度)^0.45)。
"""
import collections, csv, json, os
import numpy as np
from scipy.stats import spearmanr
from ete3 import Tree

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = V + "/03_results/f3cophylo/complete"
os.makedirs(OUT, exist_ok=True)
GENES = ["gshB", "rsmE", "endA", "sprT", "pcp", "OXA", "regulator"]
SEED, NSUB, SUB = 20261002, 200, 56


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


qc = {r["accession"]: r for r in tsv(G + "/backbone/cohort_qc.tsv")}
tips767 = [r["accession"] for r in tsv(V + "/03_results/f3cophylo/tangle_tips.tsv")]
common = sorted(a for a in tips767 if qc[a]["assembly_level"] in ("Complete Genome", "Chromosome"))
assert len(tips767) == 767 and len(common) == 112, (len(tips767), len(common))
host = Tree(V + "/03_results/f3asr/tree_rooted.nwk", format=1)
gt = {g: Tree("%s/03_results/f3cophylo/genes/%s.tree" % (V, g), format=1) for g in GENES}
host.prune(common, preserve_branch_length=True)
for g in GENES:
    gt[g].prune(common, preserve_branch_length=True)
sp = [qc[a]["ani_species"] for a in common]


def patristic(tree, names):
    idx = {n: i for i, n in enumerate(names)}
    depth = {}
    for nd in tree.traverse("preorder"):
        depth[nd] = 0.0 if nd.up is None else depth[nd.up] + nd.dist
    n = len(names)
    D = np.zeros((n, n))
    below = {}
    for nd in tree.traverse("postorder"):
        if nd.is_leaf():
            below[nd] = [idx[nd.name]]
        else:
            kids = [below[c] for c in nd.children]
            for i in range(len(kids)):
                for j in range(i + 1, len(kids)):
                    ai, bj = np.array(kids[i]), np.array(kids[j])
                    D[np.ix_(ai, bj)] = depth[nd]
                    D[np.ix_(bj, ai)] = depth[nd]
            below[nd] = [x for k in kids for x in k]
    dep = np.array([depth[tree & nm] for nm in names])
    return dep[:, None] + dep[None, :] - 2 * D


Hd = patristic(host, common)
GD = {g: patristic(gt[g], common) for g in GENES}
iu = np.triu_indices(len(common), 1)
flags = {}
rows = []
for g in GENES:
    rho = spearmanr(Hd[iu], GD[g][iu])[0]
    Gm = GD[g].copy()
    np.fill_diagonal(Gm, np.inf)
    mn = Gm.min(axis=1)
    disc = []
    for i in range(len(common)):
        nb = np.where(np.isclose(Gm[i], mn[i], rtol=0, atol=1e-9))[0]
        disc.append(int(not any(sp[j] == sp[i] for j in nb)))
    flags[g] = np.array(disc, bool)
    rows.append(dict(gene=g, rho=float(rho), nn_discordant=int(flags[g].sum())))
rng = np.random.default_rng(SEED)
sub = {g: [] for g in GENES}
for _ in range(NSUB):
    ii = np.sort(rng.choice(len(common), SUB, replace=False))
    iu2 = np.triu_indices(SUB, 1)
    hd = Hd[np.ix_(ii, ii)][iu2]
    for g in GENES:
        sub[g].append(spearmanr(hd, GD[g][np.ix_(ii, ii)][iu2])[0])
order = sorted(GENES, key=lambda g: -next(r["rho"] for r in rows if r["gene"] == g))
for r in rows:
    g = r["gene"]
    others = [x for x in GENES if x != g]
    r["nn_only_this_gene"] = int((flags[g] & ~np.any([flags[x] for x in others], axis=0)).sum())
    r["sub_lo"], r["sub_hi"] = [float(x) for x in np.percentile(sub[g], [2.5, 97.5])]
    r["rank"] = order.index(g) + 1
with open(OUT + "/gene_congruence.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("gene\trho\tsub_lo\tsub_hi\trank\tnn_discordant\tnn_only_this_gene\n")
    for r in rows:
        fh.write("%s\t%.6f\t%.6f\t%.6f\t%d\t%d\t%d\n" % (r["gene"], r["rho"], r["sub_lo"], r["sub_hi"], r["rank"], r["nn_discordant"], r["nn_only_this_gene"]))

# ── v17: 全部 6,216 对基因组的 patristic 距离(宿主树 + 7 棵基因树), 供 F3 c 的小图阵画「宿主距离 × 基因距离」散点(ρ 就是这些距离的 Spearman) ──
with open(OUT + "/pair_distances.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("a\tb\tsame_species\thost\t" + "\t".join(GENES) + "\n")
    for i_, j_ in zip(iu[0], iu[1]):
        fh.write("%s\t%s\t%d\t%.6f\t%s\n" % (common[i_], common[j_], int(sp[i_] == sp[j_]), Hd[i_, j_], "\t".join("%.6f" % GD[g][i_, j_] for g in GENES)))
assert len(iu[0]) == 6216

# ── 对接图的坐标(与 prep_cophylo_tangle.py 同一套解缠与变换) ──
host.ladderize()
oxa = gt["OXA"]
oxa.set_outgroup(oxa.get_midpoint_outgroup())
hpos = {lf.name: i for i, lf in enumerate(host.get_leaves())}
mean_pos = {}
for nd in oxa.traverse("postorder"):
    mean_pos[nd] = hpos[nd.name] if nd.is_leaf() else float(np.mean([hpos[x.name] for x in nd.get_leaves()]))
for nd in oxa.traverse("postorder"):
    if not nd.is_leaf():
        nd.children.sort(key=lambda c: mean_pos[c])
gpos = {lf.name: i for i, lf in enumerate(oxa.get_leaves())}


def segments(tree, power=0.45):
    leaves = tree.get_leaves()
    y, height = {}, {}
    for i, lf in enumerate(leaves):
        y[lf] = float(i)
    for nd in tree.traverse("postorder"):
        if nd.is_leaf():
            height[nd] = 0.0
        else:
            y[nd] = 0.5 * (y[nd.children[0]] + y[nd.children[-1]])
            height[nd] = max(height[c] + c.dist for c in nd.children)
    H = height[tree]
    x = {nd: 1.0 - (height[nd] / H) ** power for nd in tree.traverse()}
    segs = []
    for nd in tree.traverse():
        if nd.up is not None:
            segs.append((x[nd.up], y[nd], x[nd], y[nd]))
        if not nd.is_leaf():
            segs.append((x[nd], y[nd.children[0]], x[nd], y[nd.children[-1]]))
    return segs


def write_segs(path, segs):
    with open(path, "w", newline="\n") as fh:
        fh.write("x0\ty0\tx1\ty1\n")
        for s in segs:
            fh.write("%.5f\t%.2f\t%.5f\t%.2f\n" % s)


write_segs(OUT + "/tangle_host_segs.tsv", segments(host))
write_segs(OUT + "/tangle_gene_segs.tsv", segments(oxa))
with open(OUT + "/tangle_tips.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("accession\tspecies\ty_host\ty_gene\toxa_nn_discordant\toxa_only\n")
    for i, a in enumerate(common):
        only = bool(flags["OXA"][i] and not any(flags[g][i] for g in GENES if g != "OXA"))
        fh.write("%s\t%s\t%d\t%d\t%d\t%d\n" % (a, sp[i], hpos[a], gpos[a], int(flags["OXA"][i]), int(only)))
order_ = [gpos[a] for a in sorted(common, key=lambda a: hpos[a])]
arr = np.array(order_)
inv = int(sum((arr[i + 1:] < arr[i]).sum() for i in range(len(arr))))
summ = dict(n_tips=len(common), n_species=len(set(sp)), n_pairs=len(iu[0]), crossings=inv, rows=rows, oxa_rank=next(r["rank"] for r in rows if r["gene"] == "OXA"), seed=SEED, nsub=NSUB, sub=SUB,
            n_oxa_discordant=int(flags["OXA"].sum()), n_oxa_only=int(sum(1 for i in range(len(common)) if flags["OXA"][i] and not any(flags[g][i] for g in GENES if g != "OXA"))))
json.dump(summ, open(OUT + "/summary.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(json.dumps({k: v for k, v in summ.items() if k != "rows"}, ensure_ascii=False))
for r in sorted(rows, key=lambda r: r["rank"]):
    print("  rank %d %-9s rho=%.3f [%.3f, %.3f] NN discordant %d (only this gene %d)" % (r["rank"], r["gene"], r["rho"], r["sub_lo"], r["sub_hi"], r["nn_discordant"], r["nn_only_this_gene"]))
