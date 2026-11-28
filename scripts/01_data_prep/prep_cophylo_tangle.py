#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
宿主树 ↔ OXA 基因树 的对接图(tanglegram)数据: 767 个有命名物种且 7 个座位基因都完整的窗口。
INPUT : 03_results/f3asr/tree_rooted.nwk(队列树, 中点定根) · 03_results/f3cophylo/genes/{OXA,gshB,rsmE,endA,sprT,pcp,regulator}.tree · 03_results/f3cophylo/gene_congruence.tsv
        03_results/f3cophylo/nn_discordance.tsv(逐窗口的最近邻不一致标记) · backbone/cohort_qc.tsv(ani_species)
OUTPUT: 03_results/f3cophylo/{tangle_host_segs.tsv, tangle_gene_segs.tsv, tangle_tips.tsv, tangle_summary.json}
做法: 两棵树都剪到同一批 767 个 tip; 宿主树按 ete3 ladderize 定序; OXA 树在每个内部节点把子树按其 tip 在宿主树里的平均位置排序(标准的「解缠」启发式, 只换子树次序, 不改拓扑和枝长);
      两棵树的横坐标 = 1 - (节点高度 / 根高度)^0.45(与 F3 a 圆形树同一变换: 深处的分支拉开, tip 对齐), 所以横轴不是比例尺。
      交叉数 = 两列 tip 位置的逆序对个数(宿主序 → OXA 序), 用来量「解缠之后还剩多少不一致」。
"""
import collections, csv, json
import numpy as np
from ete3 import Tree

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = V + "/03_results/f3cophylo"
GENES = ["gshB", "rsmE", "endA", "sprT", "pcp", "OXA", "regulator"]


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def clean(n):
    for suf in (".fna.gz", ".fna", ".gz"):
        if n.endswith(suf):
            n = n[:-len(suf)]
    return n[3:] if n.startswith("u__") else n


qc = {r["accession"]: r for r in tsv(G + "/backbone/cohort_qc.tsv")}
host = Tree(V + "/03_results/f3asr/tree_rooted.nwk", format=1)
gt = {g: Tree("%s/genes/%s.tree" % (OUT, g), format=1) for g in GENES}
common = set(host.get_leaf_names())
for g in GENES:
    common &= set(gt[g].get_leaf_names())
common = sorted(a for a in common if qc[a]["ani_species"] != "unassigned")
assert len(common) == json.load(open(OUT + "/cophylo_summary.json"))["n_common"] == 767, len(common)
host.prune(common, preserve_branch_length=True)
host.ladderize()
oxa = gt["OXA"]
oxa.prune(common, preserve_branch_length=True)
oxa.set_outgroup(oxa.get_midpoint_outgroup())
hpos = {lf.name: i for i, lf in enumerate(host.get_leaves())}
# 解缠: 子树按平均宿主位置排序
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
    with open(path, "w") as fh:
        fh.write("x0\ty0\tx1\ty1\n")
        for s in segs:
            fh.write("%.5f\t%.2f\t%.5f\t%.2f\n" % s)


write_segs(OUT + "/tangle_host_segs.tsv", segments(host))
write_segs(OUT + "/tangle_gene_segs.tsv", segments(oxa))
nn = {}
for r in tsv(OUT + "/nn_discordance.tsv"):
    nn[r["accession"]] = r
with open(OUT + "/tangle_tips.tsv", "w") as fh:
    fh.write("accession\tspecies\ty_host\ty_gene\toxa_nn_discordant\toxa_only\tn_genes_discordant\n")
    for a in common:
        r = nn[a]
        fh.write("%s\t%s\t%d\t%d\t%s\t%d\t%s\n" % (a, qc[a]["ani_species"], hpos[a], gpos[a], r["OXA"], int(r["OXA"] == "1" and r["n_genes_discordant"] == "1"), r["n_genes_discordant"]))
# 逆序对(解缠之后的交叉数)
order = [gpos[a] for a in sorted(common, key=lambda a: hpos[a])]
inv = 0
arr = np.array(order)
for i in range(len(arr)):
    inv += int((arr[i + 1:] < arr[i]).sum())
# 对照: 其余 6 个座位基因用同一套解缠与同一个计数(逆序对), 零模型 = 随机排列的期望 n(n-1)/4
def crossings_for(tree0):
    t = tree0.copy()
    t.prune(common, preserve_branch_length=True)
    t.set_outgroup(t.get_midpoint_outgroup())
    mp = {}
    for nd in t.traverse("postorder"):
        mp[nd] = hpos[nd.name] if nd.is_leaf() else float(np.mean([hpos[x.name] for x in nd.get_leaves()]))
    for nd in t.traverse("postorder"):
        if not nd.is_leaf():
            nd.children.sort(key=lambda c: mp[c])
    gp = {lf.name: i for i, lf in enumerate(t.get_leaves())}
    a_ = np.array([gp[a] for a in sorted(common, key=lambda a: hpos[a])])
    return int(sum((a_[i + 1:] < a_[i]).sum() for i in range(len(a_))))


cross_by_gene = {g: crossings_for(gt[g]) for g in GENES}
assert cross_by_gene["OXA"] == inv, (cross_by_gene["OXA"], inv)
n_ = len(common)
summ = dict(cross_by_gene=cross_by_gene, random_expect=n_ * (n_ - 1) / 4.0, n_tips=len(common), crossings=inv, crossings_per_tip=inv / float(len(common)), n_species=len({qc[a]["ani_species"] for a in common}),
            n_oxa_discordant=sum(1 for a in common if nn[a]["OXA"] == "1"), n_oxa_only=sum(1 for a in common if nn[a]["OXA"] == "1" and nn[a]["n_genes_discordant"] == "1"))
json.dump(summ, open(OUT + "/tangle_summary.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(summ, ensure_ascii=False))
