#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT : phylo/bac120_193.treefile(192 个完整基因组宿主 + 1 外类群) · v12 03_results/f3/tree_rooted.nwk(D 类酶参考锚定 ML 树) · v10 source_data/F2_unique_membership.tsv
        03_results/f3locus/states.tsv(座位判定) · 03_results/f3/tips.tsv(谱系)
OUTPUT: 03_results/f3ctx/{congruence_pairs.tsv, congruence_hosts.tsv, congruence_summary.json}

问题: 本属固有 D 类酶基因树与宿主树是否一致(垂直遗传的标准检验)? 单元 = 宿主(完整基因组里在座位上有固有 D 类酶的基因组)。
统计: 宿主树两两 patristic 距离 vs D 类酶蛋白树两两 patristic 距离的 Spearman 秩相关, 置换(重排宿主标签 9,999 次)给 P; 另给同谱系内、跨谱系两层的相关。
偏离: 不同种的宿主对, 若 D 类酶蛋白完全相同(基因距离 0), 列出并给宿主距离的秩 —— 这是水平转移候选, 不是结论。
"""
import collections, csv, json, os, sys
import numpy as np
from scipy.stats import spearmanr
from ete3 import Tree

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
V10 = G + "/GigaScience_revision_v10_20260930"
OUT = V + "/03_results/f3ctx"
SEED, NPERM = 20261001, 9999


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


host = Tree(G + "/phylo/bac120_193.treefile", format=1)
gene = Tree(V + "/03_results/f3/tree_rooted.nwk", format=1)
mem = tsv(V10 + "/source_data/F2_unique_membership.tsv")
tips = tsv(V + "/03_results/f3/tips.tsv")
lin = {t["id"]: t["lineage"] for t in tips if t["kind"] == "S"}
sp = {r["accession"]: r["ani_species"] for r in tsv(G + "/backbone/cohort_qc.tsv")}
comp = set(l.strip() for l in open(G + "/ice/complete.txt") if l.strip())
st = {s["accession"]: s for s in tsv(V + "/03_results/f3locus/states.tsv")}
MAIN = ("OXA-48-like", "OXA-55-like", "OXA-548-like", "OXA-900-like")
hl = set(host.get_leaf_names())
# 每个宿主取座位上的固有 D 类酶(若同一基因组有多个, 取第一个并记数)
per = collections.defaultdict(list)
for m in mem:
    a = m["accession"]
    if a in comp and a in hl and lin[m["representative"]] in MAIN:
        per[a].append(m)
multi = {a: len(v) for a, v in per.items() if len(v) > 1}
hosts = sorted(per)
rep = {a: per[a][0]["representative"] for a in hosts}
glv = set(gene.get_leaf_names())
assert all(("S|" + rep[a]) in glv for a in hosts), "有代表蛋白不在基因树里"
print("宿主数 %d (同一基因组多个固有 D 类酶: %d)" % (len(hosts), len(multi)))

# 距离矩阵(用树的叶间距离; ete3 distance 较慢, 对 ~110 个叶两两取没问题)
def dmat(tree, names):
    leaves = {n: tree & n for n in names}
    n = len(names)
    M = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            M[i, j] = M[j, i] = leaves[names[i]].get_distance(leaves[names[j]])
    return M


H = dmat(host, hosts)
gnames = ["S|" + rep[a] for a in hosts]
# 相同代表蛋白的宿主共用一个叶: 距离 0
uniq = sorted(set(gnames))
GU = dmat(gene, uniq)
idx = {n: i for i, n in enumerate(uniq)}
Gm = np.zeros((len(hosts), len(hosts)))
for i in range(len(hosts)):
    for j in range(len(hosts)):
        Gm[i, j] = 0.0 if gnames[i] == gnames[j] else GU[idx[gnames[i]], idx[gnames[j]]]
iu = np.triu_indices(len(hosts), 1)
hv, gv = H[iu], Gm[iu]
rho, _ = spearmanr(hv, gv)
rng = np.random.default_rng(SEED)
perm = np.empty(NPERM)
for b in range(NPERM):
    p = rng.permutation(len(hosts))
    perm[b] = spearmanr(hv, Gm[np.ix_(p, p)][iu])[0]
pval = (1 + np.sum(perm >= rho)) / (NPERM + 1)
L = [lin[rep[a]] for a in hosts]
same = np.array([L[i] == L[j] for i, j in zip(*iu)])
rho_in = spearmanr(hv[same], gv[same])[0]
rho_bt = spearmanr(hv[~same], gv[~same])[0]
# 谱系内置换(独立审阅: 全局重排只回答「完全无关」; 这里只在同一谱系的宿主之间重排, 谱系结构保留): 检验谱系内相关与保留谱系结构后的总体相关
blocks = [np.array([i for i, l in enumerate(L) if l == lv]) for lv in sorted(set(L))]
rng2 = np.random.default_rng(SEED + 1)
perm_in = np.empty(NPERM)
perm_all_strat = np.empty(NPERM)
for b in range(NPERM):
    p = np.arange(len(hosts))
    for blk in blocks:
        p[blk] = rng2.permutation(blk)
    gp = Gm[np.ix_(p, p)][iu]
    perm_in[b] = spearmanr(hv[same], gp[same])[0]
    perm_all_strat[b] = spearmanr(hv, gp)[0]
p_in = (1 + np.sum(perm_in >= rho_in)) / (NPERM + 1)
p_all_strat = (1 + np.sum(perm_all_strat >= rho)) / (NPERM + 1)
S = [sp[a] for a in hosts]
diffsp = np.array([S[i] != S[j] for i, j in zip(*iu)])
ident = (gv == 0) & diffsp
pairs = []
hr = hv.argsort().argsort() / (len(hv) - 1.0)
for k, (i, j) in enumerate(zip(*iu)):
    pairs.append(dict(host_a=hosts[i], host_b=hosts[j], species_a=S[i], species_b=S[j], lineage_a=L[i], lineage_b=L[j], host_dist=hv[k], gene_dist=gv[k], host_rank=hr[k]))
with open(OUT + "/congruence_pairs.tsv", "w") as fh:
    c = ["host_a", "host_b", "species_a", "species_b", "lineage_a", "lineage_b", "host_dist", "gene_dist", "host_rank"]
    fh.write("\t".join(c) + "\n")
    for p in pairs:
        fh.write("\t".join(("%.6g" % p[x]) if isinstance(p[x], float) else str(p[x]) for x in c) + "\n")
with open(OUT + "/congruence_hosts.tsv", "w") as fh:
    fh.write("host\tspecies\tlineage\trep\tproject\n")
    for a in hosts:
        fh.write("%s\t%s\t%s\t%s\t%s\n" % (a, sp[a], lin[rep[a]], rep[a], per[a][0]["bioproject"]))
idp = [(S[i], S[j], hv[k]) for k, (i, j) in enumerate(zip(*iu)) if ident[k]]
sp_pairs = collections.Counter(tuple(sorted((a, b))) for a, b, _ in idp)
summ = dict(n_hosts=len(hosts), n_pairs=int(len(hv)), multi_copy_genomes=multi, spearman_all=float(rho), perm_p=float(pval), perm_mean=float(perm.mean()), perm_max=float(perm.max()),
            spearman_within_lineage=float(rho_in), n_pairs_within_lineage=int(same.sum()), perm_p_within_lineage_stratified=float(p_in), perm_max_within_lineage_stratified=float(perm_in.max()),
            perm_p_pooled_lineage_stratified=float(p_all_strat), perm_mean_pooled_lineage_stratified=float(perm_all_strat.mean()), perm_max_pooled_lineage_stratified=float(perm_all_strat.max()), n_lineages=len(blocks), spearman_between_lineage=float(rho_bt), n_pairs_between=int((~same).sum()),
            n_pairs_identical_protein_diff_species=int(ident.sum()), species_pairs_identical=[(a, b, n) for (a, b), n in sp_pairs.most_common(12)],
            host_dist_rank_of_identical_pairs_median=float(np.median([hr[k] for k in np.where(ident)[0]])) if ident.any() else None,
            n_unique_proteins=len(uniq), seed=SEED, nperm=NPERM)
json.dump(summ, open(OUT + "/congruence_summary.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(summ, ensure_ascii=False, indent=1))
