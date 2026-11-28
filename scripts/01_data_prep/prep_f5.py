#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT  : v10 evidence/mobile/all99/{regions.tsv, matrix_dice.tsv, cluster_membership.tsv, compartment_project_species_null.tsv, pairs_4851.tsv}
OUTPUT : 03_results/f5/{order.tsv, components.tsv, null_rows.tsv, F5_stats.json}

F5 = 「区域内容共享」: hero 是 99×99 的 Dice 热图(行=区域, 即分析单元), 右侧是分量网络、观测对条件零模型。
这里只做数, 不画。图里出现的每个数都在 F5_stats.json 里, 图注从它现算。

两个坑先说在前面:
  ① 连通分量是传递闭包: A–B、B–C 两条强边就把 A、C 并进同一分量, 而 Dice(A,C) 可以是 0
     (reference_cooccurrence_network_traps 坑 1)。所以每个分量同时报「分量内 Dice 最小值/中位数/密度」, 图上标「Dice≥0.5 的连通分量」而不是「家族」。
  ② 分量标签沿用 v10 cluster_membership.tsv(按大小编号 A1..), 并断言本脚本自己并查集得到的划分与它逐元素相同。
"""
import collections, csv, json, os
import numpy as np
from scipy.cluster.hierarchy import linkage, dendrogram, optimal_leaf_ordering
from scipy.spatial.distance import squareform
from scipy.sparse.csgraph import shortest_path
from sklearn.manifold import MDS

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/GigaScience_revision_v10_20260930/evidence/mobile/all99"
OUT = G + "/v12_pipeline/03_results/f5"
os.makedirs(OUT, exist_ok=True)
SEED = 20261001
TH = 0.5


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


regs = tsv(V + "/regions.tsv")
meta = {r["element"]: r for r in regs}
assert len(meta) == 99
with open(V + "/matrix_dice.tsv", encoding="utf-8") as fh:
    rd = list(csv.reader(fh, delimiter="\t"))
cols = rd[0][1:]
rows = [r[0] for r in rd[1:]]
assert cols == rows and set(rows) == set(meta), "Dice 矩阵的行列与区域表对不上"
M = np.array([[float(x) for x in r[1:]] for r in rd[1:]])
assert np.abs(M - M.T).max() < 1e-9 and np.allclose(np.diag(M), 1.0), "Dice 矩阵不对称或对角不是 1"
n = len(rows)

# ---- 行列顺序: 平均连锁 + 最优叶序(距离 = 1 − Dice) ----
D = 1.0 - M
np.fill_diagonal(D, 0.0)
Z = linkage(squareform(D, checks=False), "average")
Z = optimal_leaf_ordering(Z, squareform(D, checks=False))
order = dendrogram(Z, no_plot=True)["leaves"]

# ---- 分量: 并查集, 并与 v10 的标签逐元素核对 ----
par = list(range(n))


def find(a):
    while par[a] != a:
        par[a] = par[par[a]]
        a = par[a]
    return a


edges = [(i, j) for i in range(n) for j in range(i + 1, n) if M[i, j] >= TH]
for i, j in edges:
    par[find(i)] = find(j)
comp = collections.defaultdict(list)
for i in range(n):
    comp[find(i)].append(i)
v10lab = {r["element"]: r["cluster"] for r in tsv(V + "/cluster_membership.tsv") if r["metric"] == "dice" and float(r["threshold"]) == TH}
assert len(v10lab) == 99
mine = collections.defaultdict(set)
for k, idx in comp.items():
    mine[frozenset(rows[i] for i in idx)] = None
theirs = collections.defaultdict(set)
for e, c in v10lab.items():
    theirs[c].add(e)
assert {frozenset(s) for s in theirs.values()} == set(mine), "并查集分量与 v10 cluster_membership 不一致"

# ---- 每个分量: 布局(SMACOF, 距离 = 带权最短路, 权 = 1 − Dice)与分量内统计 ----
lay, comp_rows, stats_comp = {}, [], []
for lab, members in sorted(theirs.items(), key=lambda kv: (-len(kv[1]), int(kv[0][1:]))):
    idx = [rows.index(e) for e in sorted(members)]
    k = len(idx)
    sub = M[np.ix_(idx, idx)]
    iu = np.triu_indices(k, 1)
    inner = sub[iu] if k > 1 else np.array([])
    st = dict(label=lab, n=k, species=len({meta[rows[i]]["species"] for i in idx}), hosts=len({meta[rows[i]]["accession"] for i in idx}),
              projects=len({meta[rows[i]]["project"] for i in idx}), chromosome=sum(meta[rows[i]]["location"] == "chromosome" for i in idx),
              plasmid=sum(meta[rows[i]]["location"] == "plasmid" for i in idx),
              min_dice=float(inner.min()) if k > 1 else None, median_dice=float(np.median(inner)) if k > 1 else None,
              density=float((inner >= TH).mean()) if k > 1 else None)
    stats_comp.append(st)
    if k == 1:
        xy = np.zeros((1, 2))
    elif k == 2:
        xy = np.array([[-0.5, 0.0], [0.5, 0.0]]) * (1.0 + (1.0 - sub[0, 1]))
    else:
        W = np.where(sub >= TH, 1.0 - sub, 0.0)
        np.fill_diagonal(W, 0.0)
        sp = shortest_path(W, directed=False, unweighted=False)
        assert np.isfinite(sp).all(), "分量内最短路有无穷 —— 分量划分有错"
        xy = MDS(n_components=2, dissimilarity="precomputed", random_state=SEED, n_init=8, max_iter=2000, normalized_stress="auto").fit_transform(sp)
        xy = xy - xy.mean(axis=0)
        # 主轴对齐到 x, 使每个分量的朝向可复现
        u, s, vt = np.linalg.svd(xy, full_matrices=False)
        xy = xy @ vt.T
        if xy[:, 0].sum() < 0:
            xy[:, 0] *= -1
    for i, p in zip(idx, xy):
        comp_rows.append((rows[i], lab, float(p[0]), float(p[1])))

with open(OUT + "/components.tsv", "w") as fh:
    fh.write("element\tcomponent\tx\ty\n")
    for r in comp_rows:
        fh.write("%s\t%s\t%.5f\t%.5f\n" % r)
SYS = ("MOB", "T4SS_typeF", "T4SS_typeT", "T4SS_typeG", "dCONJ_typeT")
spc = collections.Counter(meta[e]["species"] for e in rows)
import sys; sys.path.insert(0, G)
from _pal import PAL   # noqa: E402
# 物种组只取**调色板里有专属色**的物种(按区域数降序取前 8), 其余并入 Other species。
# 否则没有专属色的物种会落到 Other 灰, 与「Other species」同色 = 一个 hex 两个含义(第一版实测有 3 个物种这样)。
top = [s for s, _ in spc.most_common() if s in PAL["species"] and s != "unassigned"][:8]
with open(OUT + "/order.tsv", "w") as fh:
    fh.write("rank\telement\tlocation\tmodel\tspecies\tspecies_group\tproject\taccession\tbound_bp\tcomponent\n")
    for rk, i in enumerate(order):
        m = meta[rows[i]]
        assert m["model"] in SYS, m["model"]
        fh.write("%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % (rk, rows[i], m["location"], m["model"], m["species"], m["species"] if m["species"] in top else "Other species",
                                                              m["project"], m["accession"], m["bound_bp"], v10lab[rows[i]]))

# ---- 链接计数(Dice≥0.5)按复制子对 ----
cnt = collections.Counter()
for i, j in edges:
    a, b = meta[rows[i]]["location"], meta[rows[j]]["location"]
    cnt["chr-chr" if a == b == "chromosome" else "pl-pl" if a == b == "plasmid" else "cross"] += 1
assert (cnt["chr-chr"], cnt["pl-pl"], cnt["cross"]) == (95, 68, 0), dict(cnt)

# ---- c 的数据行: 条件零模型(v10), 三个蛋白一致性口径 ----
nul = tsv(V + "/compartment_project_species_null.tsv")
with open(OUT + "/null_rows.tsv", "w") as fh:
    fh.write("identity\tobs_median\tobs_lo\tobs_hi\tnull_median\tnull_lo\tnull_hi\tP\tn_regions\tn_hosts\tn_projects\tn_species\n")
    for r in sorted(nul, key=lambda r: -int(r["identity_cutoff"])):
        fh.write("\t".join([r["identity_cutoff"], r["observed_mean_dice_difference_median"], r["observed_mean_dice_difference_low"], r["observed_mean_dice_difference_high"],
                            r["null_mean_dice_difference_median"], r["null_mean_dice_difference_low"], r["null_mean_dice_difference_high"], r["p_cross_edges_low"],
                            r["n_regions_available"], r["n_hosts"], r["n_projects"], r["n_species"]]) + "\n")

multi = [s for s in stats_comp if s["n"] >= 2]
single = [s for s in stats_comp if s["n"] == 1]
stats = dict(n_regions=n, n_pairs=n * (n - 1) // 2, threshold=TH, edges=dict(cnt), n_edges=len(edges), n_components_multi=len(multi), n_nodes_in_multi=sum(s["n"] for s in multi),
             n_singletons=len(single), components=multi, top_species=top, seed=SEED,
             cross_pairs=sum(1 for i in range(n) for j in range(i + 1, n) if meta[rows[i]]["location"] != meta[rows[j]]["location"]),
             max_cross_dice=float(max(M[i, j] for i in range(n) for j in range(i + 1, n) if meta[rows[i]]["location"] != meta[rows[j]]["location"])))
json.dump(stats, open(OUT + "/F5_stats.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps({k: v for k, v in stats.items() if k != "components"}, ensure_ascii=False))
for s in multi:
    print("  %-4s n=%-2d chr=%-2d pl=%-2d species=%-2d hosts=%-2d min_dice=%.2f median=%.2f density=%.2f" % (s["label"], s["n"], s["chromosome"], s["plasmid"], s["species"], s["hosts"], s["min_dice"], s["median_dice"], s["density"]))
