#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v23(2026-10-10 用户: 『2c 不好, 不讲 BioProject 的事情, 换成有价值的信息 panel』): F2 c = 获得性决定子两两共现矩阵。
问题: 哪些获得性耐药决定子在同一批取样单元(BioProject × 物种)里成对出现(= 可能由同一个可动模块带着走)? 零模型 / 对照见台账 N1(ledger_v23.py)(同一矩阵上的置换检验: 保持每个决定子的携带单元数不变, 打乱单元标签)。
INPUT : 03_results/f1r/{presence.tsv, genomes.tsv, bubble_rows.tsv}(prep_resistome_landscape.py; 1,319 个 PASS 基因组 × 28 个决定子)
OUTPUT: 03_results/f2/{cooccur.tsv, cooccur_order.tsv}
口径: 单元 = BioProject × 物种(同一单元里的基因组多是同一批测序的克隆, 不当独立证据); 单元携带某决定子 = 单元里任一基因组携带。共现 = Jaccard(两个决定子的携带单元集合的交 / 并)。
      同一指标在基因组层(逐基因组)另列一份供对照(克隆扩增会抬高它)。顺序 = Jaccard 距离(1 − J)的平均连接层次聚类 + 最优叶序, 并列按决定子在 F2 b 里的行序。
"""
import collections, csv, itertools, json, os
import numpy as np
from scipy.cluster.hierarchy import linkage, optimal_leaf_ordering, leaves_list
from scipy.spatial.distance import squareform

V = "${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline/03_results"
RR, OUT = V + "/f1r", V + "/f2"
os.makedirs(OUT, exist_ok=True)


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


pres = tsv(RR + "/presence.tsv")
gen = {r["accession"]: r for r in tsv(RR + "/genomes.tsv")}
brows = tsv(RR + "/bubble_rows.tsv")
acq = [r for r in brows if r["kind"] == "acquired"]
KEYS = [r["key"] for r in acq]
DISP = {r["key"]: r["display"] for r in acq}
DRUG = {r["key"]: r["drug"] for r in acq}
assert len(pres) == 1319 == len(gen) and all(k in pres[0] for k in KEYS) and len(KEYS) == 23, (len(pres), len(KEYS))
# 单元 × 决定子(0/1)与基因组 × 决定子(0/1)
unit_ix = {}
G = np.zeros((len(pres), len(KEYS)), dtype=np.int8)
for i, r in enumerate(pres):
    g = gen[r["accession"]]
    unit_ix.setdefault((g["bioproject"], g["species"]), len(unit_ix))
    for j, k in enumerate(KEYS):
        G[i, j] = int(r[k])
U = np.zeros((len(unit_ix), len(KEYS)), dtype=np.int8)
for i, r in enumerate(pres):
    g = gen[r["accession"]]
    u = unit_ix[(g["bioproject"], g["species"])]
    U[u] = np.maximum(U[u], G[i])
assert U.shape[0] == 558, U.shape
n_u, n_g = U.sum(0).astype(int), G.sum(0).astype(int)


def jacc(M):
    both = (M.T.astype(int) @ M.astype(int))
    tot = M.sum(0).astype(int)
    union = tot[:, None] + tot[None, :] - both
    J = np.where(union > 0, both / np.maximum(union, 1), 0.0)
    return J, both


Ju, Bu = jacc(U)
Jg, Bg = jacc(G)
D = 1.0 - Ju
np.fill_diagonal(D, 0.0)
dv = squareform(D, checks=False)
Z = optimal_leaf_ordering(linkage(dv, "average"), dv)
order = [int(i) for i in leaves_list(Z)]
with open(OUT + "/cooccur_order.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("pos\tkey\tdisplay\tdrug\tn_units\tn_genomes\n")
    for p, j in enumerate(order):
        fh.write("%d\t%s\t%s\t%s\t%d\t%d\n" % (p, KEYS[j], DISP[KEYS[j]], DRUG[KEYS[j]], n_u[j], n_g[j]))
with open(OUT + "/cooccur.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("a\tb\tn_units_a\tn_units_b\tn_units_both\tjaccard_units\tn_genomes_a\tn_genomes_b\tn_genomes_both\tjaccard_genomes\n")
    for i, j in itertools.combinations(range(len(KEYS)), 2):
        fh.write("%s\t%s\t%d\t%d\t%d\t%.6f\t%d\t%d\t%d\t%.6f\n" % (KEYS[i], KEYS[j], n_u[i], n_u[j], Bu[i, j], Ju[i, j], n_g[i], n_g[j], Bg[i, j], Jg[i, j]))
top = sorted(((Ju[i, j], KEYS[i], KEYS[j]) for i, j in itertools.combinations(range(len(KEYS)), 2)), reverse=True)
print("co-occurrence: %d 个获得性决定子, %d 个单元(%d 个携带 >= 1 个), %d 对; J >= 0.9 的 %d 对, J >= 0.5 的 %d 对; 前 5: %s" % (
    len(KEYS), U.shape[0], int((U.sum(1) > 0).sum()), len(top), sum(1 for t in top if t[0] >= 0.9), sum(1 for t in top if t[0] >= 0.5), [(round(t[0], 2), t[1], t[2]) for t in top[:5]]))
json.dump(dict(n_determinants=len(KEYS), n_units=int(U.shape[0]), n_units_carrying=int((U.sum(1) > 0).sum()), n_pairs=len(top), n_pairs_j90=sum(1 for t in top if t[0] >= 0.9), n_pairs_j50=sum(1 for t in top if t[0] >= 0.5),
               order=[KEYS[j] for j in order]), open(OUT + "/cooccur_stats.json", "w"), indent=1)
