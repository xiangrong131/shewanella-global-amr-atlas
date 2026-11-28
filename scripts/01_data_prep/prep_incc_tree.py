#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v13 · IncC 社区的质粒树: 社区 1 的 156 个节点(本队列 12 条 + MOB-suite 参考库里的 144 条)先在属内合并近乎相同的质粒, 再按 Mash 距离建邻接树, 看本属质粒是不是嵌在肠杆菌科的 IncC 质粒之间。
INPUT : 03_results/f5net/pl_nodes.tsv(节点 · 属 · 社区) · 03_results/f5net/dist_all.tsv(全部质粒两两 Mash 距离, mash dist -k 21 -s 1000)
OUTPUT: 03_results/f5net/incc/{tree.nwk, tips.tsv, derep.tsv, stats.json, tree_full.nwk}
        tree.nwk / tips.tsv / stats.json 顶层 = **去冗余后**的集合(主结果, 画图用); tree_full.nwk 与 stats.json["full"] = 全部 156 个节点的原结果(敏感性, 台账 L6 并排报)。

为什么(用户: 「占版面又乱」): 社区 1 在 Mash 网络里是一个 156 个节点的紧密团(模块度仅 0.029, 团内部的 Louvain 分块没有意义), 画成网络只剩一团毛球; 把同一批节点画成树才能读出谁和谁近。
为什么要去冗余(独立审阅 2026-10-02 抓到): 156 个节点里有 33 对 Mash 距离为 0 —— 其中参考库里的 CP018457、CP022359 就是本队列自己的两条质粒(同长、距离 0), 本队列质粒之间也有同批提交的同一条;
  这些副本让「最近邻也是本属质粒」被**保证**成立(它的最近邻就是自己的副本), 而置换零模型生成不出副本 —— 零模型与备择假设不同类。
  处理: **在同一个属内**把 Mash 距离 <= THR(0.001, 单连锁)的质粒合并成一个采样单元, 代表 = 本队列质粒优先、其次按名字; 跨属的相同质粒**不合并**(跨属共享正是要看的事)。
建树: 邻接法(NJ, 无参数; 并列取下标最小者, 确定性); 负枝长截为 0; 树用中点定根(只作显示, 距离与根无关)。
检验(预先设定): 「本属质粒嵌在别的属之间」的两个读数 ——
  ① 本属标签(Shewanella vs 其它)在树上的最少状态改变数(Fitch, 无根树按中点根), 对 9,999 次保持各标签个数的置换零模型;
  ② 每条本属质粒在树上(patristic 距离)的最近邻是不是另一条本属质粒(并列取全部)—— 「最近邻也是本属」的比例, 同一批置换零模型。
  观测接近零模型 = 本属质粒与别属质粒随机散布(无属结构); 观测远低于零模型 = 本属质粒成簇。另给全部属的多状态 Fitch 改变数对零模型(树里有没有属结构)。
"""
import collections, csv, json, os
import numpy as np
from ete3 import Tree

G = "${SHEWANELLA_DATA_DIR:-./data}"
W = G + "/v12_pipeline"
D5 = W + "/03_results/f5net"
OUT = D5 + "/incc"
os.makedirs(OUT, exist_ok=True)
SEED, NPERM, NPERM_FULL = 20261002, 9999, 4999
THR = 0.001                                                 # 属内去冗余的 Mash 距离阈值(≈ 99.9% 序列一致)
ORDER_OF = {g: "Enterobacterales" for g in ("Klebsiella", "Escherichia", "Salmonella", "Enterobacter", "Citrobacter", "Proteus", "Providencia", "Serratia", "Yersinia", "Pantoea", "Edwardsiella")}
ORDER_OF.update({g: "Vibrionales/Aeromonadales" for g in ("Vibrio", "Photobacterium", "Aeromonas")})
ORDER_OF["Shewanella"] = "Shewanella"


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


nodes_all = [r for r in tsv(D5 + "/pl_nodes.tsv") if r["community"] == "1"]
assert len(nodes_all) == 156, len(nodes_all)
nodes_all.sort(key=lambda r: (r["source"] != "ours", r["genus"], r["node"]))
names_all = [r["node"] for r in nodes_all]
idx_all = {n: i for i, n in enumerate(names_all)}
N_ALL = len(names_all)
Dm_all = np.full((N_ALL, N_ALL), np.nan)
for ln in open(D5 + "/dist_all.tsv"):
    f = ln.rstrip("\n").split("\t")
    a, b = f[0], f[1]
    if a in idx_all and b in idx_all:
        i, j = idx_all[a], idx_all[b]
        d = float(f[2])
        if np.isnan(Dm_all[i, j]):
            Dm_all[i, j] = d
        else:
            Dm_all[i, j] = min(Dm_all[i, j], d)
assert not np.isnan(Dm_all).any(), "距离矩阵有缺项"
asym = float(np.nanmax(np.abs(Dm_all - Dm_all.T)))
assert asym < 1e-6, asym
Dm_all = (Dm_all + Dm_all.T) / 2.0
np.fill_diagonal(Dm_all, 0.0)
genus_all = {r["node"]: r["genus"] for r in nodes_all}
meta_all = {r["node"]: r for r in nodes_all}

# ── 属内去冗余(单连锁, 阈值 THR) ──
par = list(range(N_ALL))


def find(x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


for i in range(N_ALL):
    for j in range(i + 1, N_ALL):
        if genus_all[names_all[i]] == genus_all[names_all[j]] and Dm_all[i, j] <= THR + 1e-12:
            ri, rj = find(i), find(j)
            if ri != rj:
                par[max(ri, rj)] = min(ri, rj)
clusters = collections.defaultdict(list)
for i in range(N_ALL):
    clusters[find(i)].append(i)
rep_of, n_members, n_cohort_members = {}, {}, {}
cl_rows = []
for cid, members in enumerate(sorted(clusters.values(), key=min)):
    ms = sorted(members, key=lambda i: (nodes_all[i]["source"] != "ours", names_all[i]))
    rep = ms[0]
    n_members[rep] = len(members)
    n_cohort_members[rep] = sum(1 for i in members if nodes_all[i]["source"] == "ours")
    for i in members:
        rep_of[i] = rep
        cl_rows.append((names_all[i], genus_all[names_all[i]], nodes_all[i]["source"], cid, names_all[rep], int(i == rep)))
keep = sorted(set(rep_of.values()))
assert len(keep) == len(clusters)
# 断言: 保留的节点里没有同属且 <= THR 的对; 跨属距离 0 的对原样保留
for a in range(len(keep)):
    for b in range(a + 1, len(keep)):
        i, j = keep[a], keep[b]
        assert not (genus_all[names_all[i]] == genus_all[names_all[j]] and Dm_all[i, j] <= THR + 1e-12), (names_all[i], names_all[j])
with open(OUT + "/derep.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("node\tgenus\tsource\tcluster\trepresentative\tis_representative\n")
    for r in sorted(cl_rows, key=lambda r: (r[3], r[0])):
        fh.write("%s\t%s\t%s\t%d\t%s\t%d\n" % r)


def neighbor_joining(D):
    """经典 NJ; 返回 newick, 叶名用 t<i>。并列取 (i<j) 的第一个最小 Q。"""
    n = D.shape[0]
    D = D.copy()
    lab = ["t%d" % i for i in range(n)]
    active = list(range(n))
    sub = {i: lab[i] for i in range(n)}
    while len(active) > 3:
        m = len(active)
        A = D[np.ix_(active, active)]
        rs = A.sum(1)
        Q = (m - 2) * A - rs[:, None] - rs[None, :]
        np.fill_diagonal(Q, np.inf)
        k = int(np.argmin(Q))
        ia, ib = divmod(k, m)
        if ia > ib:
            ia, ib = ib, ia
        a, b = active[ia], active[ib]
        dab = D[a, b]
        la = max(0.0, 0.5 * dab + (rs[ia] - rs[ib]) / (2.0 * (m - 2)))
        lb = max(0.0, dab - la)
        newn = "(%s:%.8f,%s:%.8f)" % (sub[a], la, sub[b], lb)
        new_row = 0.5 * (D[a, :] + D[b, :] - dab)
        D[a, :] = new_row                                   # 用 a 的位置存新节点
        D[:, a] = new_row
        D[a, a] = 0.0
        sub[a] = newn
        active.remove(b)
    a, b, c = active
    dab, dac, dbc = D[a, b], D[a, c], D[b, c]
    la, lb, lc = max(0.0, (dab + dac - dbc) / 2), max(0.0, (dab + dbc - dac) / 2), max(0.0, (dac + dbc - dab) / 2)
    return "(%s:%.8f,%s:%.8f,%s:%.8f);" % (sub[a], la, sub[b], lb, sub[c], lc)


def fitch(tree, state):
    """多状态 Fitch 最少改变数(多分叉节点: 逐个并入的标准做法)。"""
    changes = 0
    sets = {}
    for nd in tree.traverse("postorder"):
        if nd.is_leaf():
            sets[nd] = {state[nd.name]}
        else:
            cur = sets[nd.children[0]]
            for c in nd.children[1:]:
                inter = cur & sets[c]
                if inter:
                    cur = inter
                else:
                    cur = cur | sets[c]
                    changes += 1
            sets[nd] = cur
    return changes


def analyse(idx_list, nperm, tree_path):
    """idx_list: 参与的节点(下标指向 names_all)。返回 (统计字典, 树)。"""
    names = [names_all[i] for i in idx_list]
    N = len(names)
    Dm = Dm_all[np.ix_(idx_list, idx_list)]
    t = Tree(neighbor_joining(Dm), format=1)
    t.set_outgroup(t.get_midpoint_outgroup())
    for lf in t:
        lf.name = names[int(lf.name[1:])]
    t.write(outfile=tree_path, format=1)
    genus = {n: genus_all[n] for n in names}
    leaves = [lf.name for lf in t]
    rng = np.random.default_rng(SEED)
    lab_she = {n: int(genus[n] == "Shewanella") for n in names}
    obs_she = fitch(t, lab_she)
    obs_genus = fitch(t, genus)
    lab_vec = np.array([lab_she[n] for n in leaves])
    gen_vec = np.array([genus[n] for n in leaves])
    pos = {n: i for i, n in enumerate(leaves)}                # 树上 patristic 最近邻(并列全取)
    depth = {}
    for nd in t.traverse("preorder"):
        depth[nd] = 0.0 if nd.up is None else depth[nd.up] + nd.dist
    P = np.zeros((N, N))
    below = {}
    for nd in t.traverse("postorder"):
        if nd.is_leaf():
            below[nd] = [pos[nd.name]]
        else:
            kids = [below[c] for c in nd.children]
            for i in range(len(kids)):
                for j in range(i + 1, len(kids)):
                    ai, bj = np.array(kids[i]), np.array(kids[j])
                    P[np.ix_(ai, bj)] = depth[nd]
                    P[np.ix_(bj, ai)] = depth[nd]
            below[nd] = [x for k in kids for x in k]
    dep = np.array([depth[t & n] for n in leaves])
    PD = dep[:, None] + dep[None, :] - 2 * P
    np.fill_diagonal(PD, np.inf)
    mn = PD.min(1)
    nbrs = [np.where(np.isclose(PD[i], mn[i], rtol=0, atol=1e-9))[0] for i in range(N)]

    def nn_she_frac(lv):
        sel = np.where(lv == 1)[0]
        return float(np.mean([int(any(lv[j] == 1 for j in nbrs[i])) for i in sel]))

    obs_nn = nn_she_frac(lab_vec)
    null_she, null_nn, null_genus = [], [], []
    for _ in range(nperm):
        perm = rng.permutation(lab_vec)
        null_nn.append(nn_she_frac(perm))
        pm = {leaves[i]: int(perm[i]) for i in range(N)}
        null_she.append(fitch(t, pm))
        if _ < 999:
            gp = rng.permutation(gen_vec)
            null_genus.append(fitch(t, {leaves[i]: gp[i] for i in range(N)}))
    null_she, null_nn, null_genus = np.array(null_she), np.array(null_nn), np.array(null_genus)
    st = dict(n_tips=N, n_shewanella=int(lab_vec.sum()), n_ours=sum(1 for n in names if meta_all[n]["source"] == "ours"), n_genera=len(set(genus.values())),
              genus_counts=dict(collections.Counter(genus.values()).most_common()),
              fitch_shewanella_obs=obs_she, fitch_shewanella_null_mean=float(null_she.mean()), fitch_shewanella_null_lo=int(np.percentile(null_she, 2.5)), fitch_shewanella_null_hi=int(np.percentile(null_she, 97.5)),
              fitch_shewanella_p_low=(1 + int((null_she <= obs_she).sum())) / (nperm + 1),
              nn_shewanella_obs=obs_nn, nn_shewanella_null_mean=float(null_nn.mean()), nn_shewanella_null_lo=float(np.percentile(null_nn, 2.5)), nn_shewanella_null_hi=float(np.percentile(null_nn, 97.5)),
              nn_shewanella_p_high=(1 + int((null_nn >= obs_nn - 1e-12).sum())) / (nperm + 1),
              fitch_genus_obs=obs_genus, fitch_genus_null_mean=float(null_genus.mean()), fitch_genus_null_lo=int(np.percentile(null_genus, 2.5)), fitch_genus_null_hi=int(np.percentile(null_genus, 97.5)),
              fitch_genus_p_low=(1 + int((null_genus <= obs_genus).sum())) / (999 + 1), seed=SEED, nperm=nperm, mash_asym_max=asym,
              max_dist=float(Dm.max()), median_dist=float(np.median(Dm[np.triu_indices(N, 1)])))
    return st, t


stats, tree = analyse(keep, NPERM, OUT + "/tree.nwk")
stats_full, _ = analyse(list(range(N_ALL)), NPERM_FULL, OUT + "/tree_full.nwk")
n_she_full = sum(1 for n in names_all if genus_all[n] == "Shewanella")
stats.update(derep_threshold=THR, derep_scope="within genus, single linkage", n_full=N_ALL, n_removed=N_ALL - len(keep), n_shewanella_full=n_she_full,
             n_shewanella_removed=n_she_full - stats["n_shewanella"], n_ours_full=sum(1 for n in names_all if meta_all[n]["source"] == "ours"),
             n_zero_dist_pairs_full=int((np.triu(Dm_all <= 1e-12, 1)).sum()), full=stats_full)
json.dump(stats, open(OUT + "/stats.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
group = {n: ORDER_OF.get(genus_all[n], "Unclassified") for n in names_all}
with open(OUT + "/tips.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("node\tsource\tgenus\tgroup\tspecies\tn_classes\tcommunity\tn_members\tn_cohort_members\n")
    for i in keep:
        r = nodes_all[i]
        fh.write("%s\t%s\t%s\t%s\t%s\t%s\t%s\t%d\t%d\n" % (r["node"], r["source"], r["genus"], group[r["node"]], r["species"], r["n_classes"], r["community"], n_members[i], n_cohort_members[i]))
print(json.dumps({k: v for k, v in stats.items() if k != "full"}, ensure_ascii=False, indent=1))
print("FULL", json.dumps(stats_full, ensure_ascii=False))
