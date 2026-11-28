#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v13 · D 类酶等位的最小生成树(单元 = 一个唯一蛋白等位): 每个本属蛋白等位 + 同谱系的已收录参考等位, 边 = 比对上两蛋白的氨基酸差异数。
INPUT : 03_results/classd_refs/aln.faa(362 条: 248 个本属唯一蛋白 + 114 个参考等位, MAFFT) · 03_results/f3/{tips,ref_labels}.tsv
        v10 source_data/F2_unique_membership.tsv(876 条序列 → 唯一蛋白 · 物种 · BioProject)
OUTPUT: 03_results/f2mst/{nodes.tsv, edges.tsv, species_comp.tsv, summary.json}
        v17 新增 edges_multi.tsv = 只在「带 >= 2 条已定种序列的等位 + 全部参考等位」上重建的最小生成树(Prim, 同一并列规则; F3 b 画的那棵)。
        二维布局在 fig_f3.py 里做(v17 起: 按树上路径长度的加权 stress 布局; 旧的堆积气泡布局不再使用)

距离 = 替换数 + 插入缺失事件数: 替换 = 两条蛋白在**两条都不是缺口**的比对列上不同的残基数; 插入缺失事件 = 恰有一条是缺口的比对列里, 同一条蛋白连续缺口的一段算 1 次
  (两条都是缺口的列不算; 长度不同而对齐处完全一致的蛋白, 如 166 aa 的片段对 289 aa 的全长, 距离 ≥ 1, 不再是 0 —— 旧版只数两条都不是缺口的列, 这类对距离为 0)。
  由此两条**序列(去缺口)不同**的蛋白距离必 ≥ 1(断言)。
MST: Prim, 起点 = 该谱系拷贝数最多的本属等位; 并列时取 (距离, −已入树端点的拷贝数, 端点序号) 最小的边 → 确定性且以高频等位为枢纽(GrapeTree 同款的并列处理思路)。
物种私有性检验(与 K2 同一口径: 未定种不参与): 观测 = 带 >= 2 个已定种序列的等位中, 有几个含 >= 2 个物种; 零模型 = 在同一谱系内把物种标签在序列之间整体置换 9,999 次
  (保持每个等位的拷贝数与每个物种的序列数不变), 看混合等位数。观测远低于零模型 = 等位随物种走。
"""
import collections, csv, json, os, sys
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
W = G + "/v12_pipeline"
OUT = W + "/03_results/f2mst"
os.makedirs(OUT, exist_ok=True)
SEED, NPERM = 20261002, 9999
LINEAGES = ["OXA-48-like", "OXA-55-like", "OXA-548-like", "OXA-900-like"]


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fasta(p):
    d, h = collections.OrderedDict(), None
    for ln in open(p):
        ln = ln.rstrip("\n")
        if ln.startswith(">"):
            h = ln[1:]
            d[h] = []
        elif h:
            d[h].append(ln.strip())
    return collections.OrderedDict((a, "".join(b)) for a, b in d.items())


aln = fasta(W + "/03_results/classd_refs/aln.faa")
tips = tsv(W + "/03_results/f3/tips.tsv")
assert len(aln) == 362 == len(tips)
tipname = {t["id"]: t["tip"] for t in tips}
# 比对里的 id: 本属 "S|<seq_id>", 参考 "REF|<acc>|<symbol>|<family>"; tips.tsv 的 tip 列与之相同
assert all(t["tip"] in aln for t in tips), "tips 与比对 id 不一致"
rlab = {r["tip"]: r["text"] for r in tsv(W + "/03_results/f3/ref_labels.tsv")}
mem = tsv(G + "/GigaScience_revision_v10_20260930/source_data/F2_unique_membership.tsv")
assert len(mem) == 876
seq_species = collections.defaultdict(list)       # 唯一蛋白(代表 seq_id) → 序列的物种列表
for r in mem:
    seq_species[r["representative"]].append(r["ani_species"])


def dist(a, b):
    sub, ev, prev = 0, 0, 0
    for x, y in zip(a, b):
        if x == "-" and y == "-":
            continue                                        # 两条都是缺口的列不参与(也不打断一段缺口)
        if x == "-":
            cur = 1
        elif y == "-":
            cur = 2
        else:
            cur = 0
            if x != y:
                sub += 1
        if cur and cur != prev:
            ev += 1                                         # 新的一段缺口(方向不同也算新的一段)
        prev = cur
    return sub + ev


nodes_out, edges_out, comp_out, summ = [], [], [], {}
edges_multi_out = []
rng = np.random.default_rng(SEED)
for L in LINEAGES:
    S = [t for t in tips if t["kind"] == "S" and t["lineage"] == L]
    Rf = [t for t in tips if t["kind"] == "REF" and t["lineage"] == L]
    nodes = sorted(S, key=lambda t: (-int(t["n_sequences"]), t["id"])) + sorted(Rf, key=lambda t: t["tip"])
    idx = {t["tip"]: i for i, t in enumerate(nodes)}
    N = len(nodes)
    seqs = [aln[t["tip"]] for t in nodes]
    D = np.zeros((N, N), int)
    for i in range(N):
        for j in range(i + 1, N):
            D[i, j] = D[j, i] = dist(seqs[i], seqs[j])
    unal = [q.replace("-", "") for q in seqs]
    iS_ = [i for i, t in enumerate(nodes) if t["kind"] == "S"]
    assert len({unal[i] for i in iS_}) == len(iS_), "%s: 有两个本属节点的蛋白序列(去缺口)相同" % L          # 本属节点本来就是唯一蛋白; 与已收录等位逐字一致的本属节点可以和参考方块同序列(距离 0)
    for i in range(N):
        for j in range(i + 1, N):
            assert (D[i, j] == 0) == (unal[i] == unal[j]), "%s: 距离 0 与序列(去缺口)相同不一致: %s %s" % (L, nodes[i]["tip"], nodes[j]["tip"])
    ncopy = np.array([int(t["n_sequences"]) if t["kind"] == "S" else 0 for t in nodes])
    # Prim(起点 = 拷贝数最多的本属等位 = nodes[0])
    intree = [0]
    rest = set(range(1, N))
    edges = []
    while rest:
        best = None
        for u in intree:
            for v in sorted(rest):
                key = (int(D[u, v]), -int(ncopy[u]), u, v)
                if best is None or key < best:
                    best = key
        d, _, u, v = best
        edges.append((u, v, d))
        intree.append(v)
        rest.remove(v)
    for i, t in enumerate(nodes):
        sp = collections.Counter(seq_species[t["id"]]) if t["kind"] == "S" else collections.Counter()
        if t["kind"] == "S":
            assert sum(sp.values()) == int(t["n_sequences"]), (t["id"], sum(sp.values()), t["n_sequences"])
        nodes_out.append(dict(lineage=L, node=i, tip=t["tip"], kind=t["kind"], n_sequences=int(t["n_sequences"]) if t["kind"] == "S" else 0,
                              n_species=int(t["n_species"] or 0), n_projects=int(t["n_projects"] or 0), exact=int(float(t["exact_catalogued"] or 0)),
                              ref_label=rlab.get(t["tip"], ""), nearest_ref=t["ref_symbol"] if t["kind"] == "S" else "", identity=t["identity"] if t["kind"] == "S" else "",
                              catalogued=t["catalogued_alleles"] if t["kind"] == "S" else ""))
        for s_, k_ in sorted(sp.items()):
            comp_out.append((L, i, s_, k_))
    for u, v, d in edges:
        edges_out.append((L, u, v, d))
    # 物种私有性
    Sn = [i for i, t in enumerate(nodes) if t["kind"] == "S"]
    lab_of, own = [], []
    for i in Sn:
        for s_ in seq_species[nodes[i]["id"]]:
            if s_ != "unassigned":
                lab_of.append(s_)
                own.append(i)
    own = np.array(own)
    lab_of = np.array(lab_of)
    multi = [i for i in Sn if (own == i).sum() >= 2]               # 至少 2 条已定种序列才可能混合
    def n_mixed(labels):
        m = 0
        for i in multi:
            if len(set(labels[own == i])) >= 2:
                m += 1
        return m
    # v17: 图上只画「>= 2 条已定种序列的等位」(正是物种私有性检验的那批)+ 全部已收录参考; 这一批自己的最小生成树(同一套 Prim 与并列取舍), 节点编号沿用上面的。
    keep = sorted(set(multi) | {i for i, t in enumerate(nodes) if t["kind"] == "REF"})
    assert 0 in keep, "%s: 拷贝数最多的等位不在 >= 2 条已定种序列的集合里" % L
    in2, rest2, e2 = [0], set(keep) - {0}, []
    while rest2:
        best = None
        for u in in2:
            for v in sorted(rest2):
                key = (int(D[u, v]), -int(ncopy[u]), u, v)
                if best is None or key < best:
                    best = key
        d, _, u, v = best
        e2.append((u, v, d))
        in2.append(v)
        rest2.remove(v)
    for u, v, d in e2:
        edges_multi_out.append((L, u, v, d))
    obs = n_mixed(lab_of)
    null = np.array([n_mixed(rng.permutation(lab_of)) for _ in range(NPERM)])
    pval = (1 + int((null <= obs).sum())) / (NPERM + 1)
    nn_ref = [int(min(D[i, j] for j in range(N) if nodes[j]["kind"] == "REF")) if any(t["kind"] == "REF" for t in nodes) else -1 for i in Sn]
    summ[L] = dict(n_alleles=len(Sn), n_references=len(Rf), n_sequences=int(ncopy.sum()), n_alleles_multi=len(multi), n_mixed_obs=obs, null_mean=float(null.mean()),
                   null_lo=int(np.percentile(null, 2.5)), null_hi=int(np.percentile(null, 97.5)), p=pval, mst_total=int(sum(d for _, _, d in edges)),
                   max_edge=max(d for _, _, d in edges), n_exact_catalogued=sum(1 for i in Sn if int(float(nodes[i]["exact_catalogued"] or 0)) == 1),
                   nn_ref_median=float(np.median(nn_ref)) if nn_ref else None, nn_ref_max=max(nn_ref) if nn_ref else None, hub=nodes[0]["id"], hub_copies=int(ncopy[0]),
                   n_edges_d1=sum(1 for _, _, d in edges if d == 1), n_edges_d_ge5=sum(1 for _, _, d in edges if d >= 5))
with open(OUT + "/nodes.tsv", "w", encoding="utf-8", newline="\n") as fh:
    cols = ["lineage", "node", "tip", "kind", "n_sequences", "n_species", "n_projects", "exact", "ref_label", "nearest_ref", "identity", "catalogued"]
    fh.write("\t".join(cols) + "\n")
    for r in nodes_out:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")
with open(OUT + "/edges.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("lineage\ta\tb\tdist\n")
    for e in edges_out:
        fh.write("%s\t%d\t%d\t%d\n" % e)
with open(OUT + "/edges_multi.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("lineage\ta\tb\tdist\n")
    for e in edges_multi_out:
        fh.write("%s\t%d\t%d\t%d\n" % e)
with open(OUT + "/species_comp.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("lineage\tnode\tspecies\tn\n")
    for r in comp_out:
        fh.write("%s\t%d\t%s\t%d\n" % r)
json.dump(dict(seed=SEED, nperm=NPERM, lineages=summ), open(OUT + "/summary.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(json.dumps(summ, ensure_ascii=False, indent=1))
