#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
获得性耐药岛的序列相似网络: 72 个岛互相比(blastn), 以及每个岛对 PLSDB 2025(72,556 条质粒)的最佳命中。
INPUT : 03_results/f4ctx/islands/islands.tsv · gi/fna/<acc>.fna(完整基因组) · 03_results/plsdb_blast/plsdb2025.*(prep 前由 run_plsdb_blastdb.sh 建好) · PLSDB metadata.tsv(宿主分类)
OUTPUT: 03_results/f4net/{islands.fna, isl_pairs.tsv, isl_nodes.tsv, isl_plsdb_hits.tsv, net_stats.json}

问题: 获得性耐药基因是不是以『共享的可动模块』跨物种、跨复制子传播的? 岛的注释结构类型有 64 种/72 个(几乎都是单拷贝), 但序列层面的共享可能高得多
(同一段 sul2–strAB–floR 在多个 ICE/质粒里)。这里用序列说话, 不用注释字符串。

岛序列 = 耐药 CDS 簇的跨度 ± FLANK bp(夹到复制子边界)。两个岛的『共享』= 两者之间 blastn 比对(>= MINID% 一致、>= MINLEN bp)在较短一条上合并后的覆盖碱基数;
边 = 共享 >= EDGE_BP; 边权 = 共享 bp / 较短岛长度(覆盖份额)。社区 = Louvain(固定种子)。布局 = 加权 spring(固定种子), 坐标写进表, 出图脚本只读表。
PLSDB: 每个岛的最佳命中 = 对该岛的覆盖碱基数最大的那条质粒(>= 95% 一致), 记宿主属/种, 覆盖份额与一致度中位。
"""
import collections, csv, json, os, subprocess, sys
import numpy as np
import networkx as nx

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = V + "/03_results/f4net"
BLASTN = "${CONDA_PREFIX:-/opt/conda}/bin/blastn"
FLANK, MINID, MINLEN, EDGE_BP, SEED = 1000, 95.0, 300, 1500, 20261001
os.makedirs(OUT, exist_ok=True)


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_fasta(p):
    d, name, buf = {}, None, []
    for line in open(p):
        if line.startswith(">"):
            if name:
                d[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name:
        d[name] = "".join(buf)
    return d


isl = tsv(V + "/03_results/f4ctx/islands/islands.tsv")
by_acc = collections.defaultdict(list)
for r in isl:
    by_acc[r["accession"]].append(r)
seqs = {}
for acc, rs in by_acc.items():
    fa = read_fasta("%s/gi/fna/%s.fna" % (G, acc))
    for r in rs:
        s, e = int(r["start"]), int(r["end"])
        L = len(fa[r["replicon"]])
        a, b = max(1, s - FLANK), min(L, e + FLANK)
        seqs["isl%d" % int(r["island"])] = fa[r["replicon"]][a - 1:b]
with open(OUT + "/islands.fna", "w") as fh:
    for k in sorted(seqs, key=lambda x: int(x[3:])):
        fh.write(">%s\n%s\n" % (k, seqs[k]))
assert len(seqs) == len(isl) == 72, (len(seqs), len(isl))
ilen = {k: len(v) for k, v in seqs.items()}


def merged_len(ivs):
    ivs = sorted(ivs)
    tot, cur_s, cur_e = 0, None, None
    for a, b in ivs:
        if cur_e is None or a > cur_e + 1:
            if cur_e is not None:
                tot += cur_e - cur_s + 1
            cur_s, cur_e = a, b
        else:
            cur_e = max(cur_e, b)
    if cur_e is not None:
        tot += cur_e - cur_s + 1
    return tot


# ── 1) 岛 × 岛 ──
cmd = [BLASTN, "-query", OUT + "/islands.fna", "-subject", OUT + "/islands.fna", "-evalue", "1e-10", "-dust", "no", "-max_hsps", "200",
       "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send"]
res = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout.strip().splitlines()
qi = collections.defaultdict(list)                            # (q, s) -> [(qstart, qend)] 只留一致度够的
for line in res:
    q, s, pid, aln, qs, qe, ss, se = line.split("\t")
    if q == s or float(pid) < MINID or int(aln) < MINLEN:
        continue
    a, b = sorted((int(qs), int(qe)))
    qi[(q, s)].append((a, b))
share = {}
for (q, s), ivs in qi.items():
    share[(q, s)] = merged_len(ivs)
pairs = []
ids = sorted(seqs, key=lambda x: int(x[3:]))
for i, a in enumerate(ids):
    for b in ids[i + 1:]:
        x = min(share.get((a, b), 0), ilen[a]) if (a, b) in share else 0
        y = min(share.get((b, a), 0), ilen[b]) if (b, a) in share else 0
        sh = max(x, y)                                           # 两个方向各自合并后取大的(同一段在另一条里重复时也只算较少那条的覆盖)
        if sh > 0:
            pairs.append(dict(a=a, b=b, shared_bp=sh, frac_short=sh / float(min(ilen[a], ilen[b]))))
with open(OUT + "/isl_pairs.tsv", "w") as fh:
    fh.write("a\tb\tshared_bp\tfrac_short\n")
    for p in pairs:
        fh.write("%s\t%s\t%d\t%.4f\n" % (p["a"], p["b"], p["shared_bp"], p["frac_short"]))
Gr = nx.Graph()
Gr.add_nodes_from(ids)
for p in pairs:
    if p["shared_bp"] >= EDGE_BP:
        Gr.add_edge(p["a"], p["b"], weight=p["frac_short"], shared=p["shared_bp"])
comms = nx.community.louvain_communities(Gr, weight="weight", seed=SEED, resolution=1.0)
# 稳定的社区编号: 按成员数降序, 同数按最小岛号; 单点(无边)记 0 = singleton
comms = sorted([sorted(c, key=lambda x: int(x[3:])) for c in comms], key=lambda c: (-len(c), int(c[0][3:])))
cid = {}
k = 0
for c in comms:
    if len(c) == 1:
        cid[c[0]] = 0
    else:
        k += 1
        for n_ in c:
            cid[n_] = k
meta = {"isl%d" % int(r["island"]): r for r in isl}
# 布局: 社区成团 + 团打包(netlayout.py; 与质粒网络共用)。节点半径(布局单位)= R0 + RK*sqrt(n_arg)
import netlayout
R0, RK = 0.020, 0.009
rad_of = lambda n_: R0 + RK * np.sqrt(int(meta[n_]["n_arg"]))
pos, rmap = netlayout.pack_layout(Gr, cid, rad_of, SEED, spread=0.06, pull=0.006)
with open(OUT + "/isl_nodes.tsv", "w") as fh:
    fh.write("node\tisland\taccession\treplicon\tlocation\tspecies\tstart\tend\tlen\tn_arg\tgenes\tn_is\thas_intI\tin_element\tcommunity\tdegree\tx\ty\tr\n")
    for n_ in ids:
        r = meta[n_]
        fh.write("%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%d\t%s\t%s\t%s\t%s\t%s\t%d\t%d\t%.5f\t%.5f\t%.5f\n" % (n_, r["island"], r["accession"], r["replicon"], r["location"], r["species"], r["start"], r["end"], ilen[n_], r["n_arg"], r["genes"],
                                                                                               r["n_is"], r["has_intI"], r["in_element"], cid[n_], Gr.degree(n_), pos[n_][0], pos[n_][1], rmap[n_]))
n_edge = Gr.number_of_edges()
comp = [len(c) for c in nx.connected_components(Gr)]
stats = dict(n_islands=len(ids), flank_bp=FLANK, min_identity=MINID, min_aln_bp=MINLEN, edge_shared_bp=EDGE_BP, n_pairs_any_sharing=len(pairs), n_edges=n_edge,
             n_connected_components=len(comp), component_sizes=sorted(comp, reverse=True), n_singletons=sum(1 for c in comp if c == 1), n_communities=k,
             community_sizes=[len(c) for c in comms if len(c) > 1], modularity=round(float(nx.community.modularity(Gr, comms, weight="weight")), 10), seed=SEED)
# 社区的跨物种/跨复制子构成
cs = {}
for j in range(1, k + 1):
    mem = [n_ for n_ in ids if cid[n_] == j]
    cs[j] = dict(n=len(mem), species=dict(collections.Counter(meta[m]["species"] for m in mem)), location=dict(collections.Counter(meta[m]["location"] for m in mem)),
                 genes=dict(collections.Counter(g for m in mem for g in sorted(set(meta[m]["genes"].split(";")))).most_common(8)))
stats["communities"] = cs
json.dump(stats, open(OUT + "/net_stats.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps({k_: v for k_, v in stats.items() if k_ != "communities"}, ensure_ascii=False))
for j, v in cs.items():
    print(j, v["n"], v["species"], v["location"], list(v["genes"].items())[:5])
