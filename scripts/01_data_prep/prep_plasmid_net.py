#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
质粒骨架网络: 本队列 78 条质粒(192 个完整/染色体级基因组)+ MOB-suite 参考库里与它们最近的质粒(23,700 条参考库), 全部两两 Mash 距离 → 相似网络 → 社区。
INPUT : ice/replicon/<acc>.tsv(复制子类型) · gi/fna/<acc>.fna · 03_results/mobrecon/out/*/contig_report.txt · MOB-suite 参考库(mash 草图 + BLAST 库 + clusters.txt) · 03_results/f4net/arg_vectors.tsv
OUTPUT: 03_results/f5net/{plasmids_ours.fna, refs.fna, dist_db.tsv, dist_all.tsv, pl_nodes.tsv, pl_edges.tsv, pl_stats.json}

问题: 这些质粒是 Shewanella 特有的骨架, 还是已知的跨属质粒家族(如 IncC)里的成员? 耐药岛(F4 的两个家族)挂在哪些骨架上?
做法: 对每条本队列质粒, 在 MOB-suite 参考库的 Mash 草图(k=21, s=1000)里找最近的参考(距离 <= REF_D), 每条取至多 PER_Q 个且同一属至多 PER_GENUS 个(保证宿主属多样); 并上这些参考后再算全部 n×n 的 Mash 距离;
边 = 距离 <= EDGE_D(ANI >= 95%); 社区 = Louvain(固定种子); 布局 = netlayout.py(社区成团 + 团打包)。
节点属性: 来源(本队列/参考)· 宿主属 · 长度 · 复制子类型(本队列取 mob_recon, 参考取参考库) · 本队列质粒的获得性耐药类别数(0 · 1–2 · >=3; 取自 arg_vectors.tsv)。
"""
import collections, csv, glob, json, os, subprocess
import numpy as np
import networkx as nx
import netlayout

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = V + "/03_results/f5net"
MASH = "${CONDA_PREFIX:-/opt/conda}/envs/drep/bin/mash"
BDC = "${CONDA_PREFIX:-/opt/conda}/bin/blastdbcmd"
DBD = "${CONDA_PREFIX:-/opt/conda}/envs/mob_suite/lib/python3.9/site-packages/mob_suite/databases"
REF_D, PER_Q, PER_GENUS, EDGE_D, SEED = 0.05, 12, 3, 0.05, 20261001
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


comp = [l.strip() for l in open(G + "/ice/complete.txt") if l.strip()]
ours, meta_o = {}, {}
sp = {r["accession"]: r["ani_species"] for r in tsv(G + "/backbone/cohort_qc.tsv")}
for acc in comp:
    fa = None
    for line in open("%s/ice/replicon/%s.tsv" % (G, acc)):
        n, L, t = line.rstrip("\n").split("\t")[:3]
        if t == "plasmid":
            fa = fa or read_fasta("%s/gi/fna/%s.fna" % (G, acc))
            nid = "%s|%s" % (acc, n)
            ours[nid] = fa[n]
            meta_o[nid] = dict(accession=acc, replicon=n, species=sp.get(acc, ""), length=int(L))
assert len(ours) == 78, len(ours)
with open(OUT + "/plasmids_ours.fna", "w") as fh:
    for k, v in ours.items():
        fh.write(">%s\n%s\n" % (k.replace("|", "_"), v))
oid = {k.replace("|", "_"): k for k in ours}
mob = {}
for f in sorted(glob.glob(V + "/03_results/mobrecon/out/*/contig_report.txt")):
    acc = f.split("/")[-2]
    for r in tsv(f):
        mob[(acc, r["contig_id"].split()[0])] = r
vec = tsv(V + "/03_results/f4net/arg_vectors.tsv")
cls = collections.defaultdict(set)
for r in vec:
    if r["location"] == "plasmid":
        cls[(r["accession"], r["replicon"])].add(r["drug_class"])
# ① 对参考库草图找最近参考
if not os.path.exists(OUT + "/ours.msh"):
    subprocess.run([MASH, "sketch", "-k", "21", "-s", "1000", "-i", "-p", "16", "-o", OUT + "/ours", OUT + "/plasmids_ours.fna"], check=True, capture_output=True)
if not os.path.exists(OUT + "/dist_db.tsv"):
    with open(OUT + "/dist_db.tsv", "w") as fo:
        subprocess.run([MASH, "dist", "-p", "16", "-d", str(REF_D), DBD + "/ncbi_plasmid_full_seqs.fas.msh", OUT + "/ours.msh"], stdout=fo, check=True)
refmeta = {}
for r in csv.DictReader(open(DBD + "/clusters.txt", encoding="utf-8"), delimiter="\t"):
    refmeta[r["sample_id"]] = r
near = collections.defaultdict(list)
for line in open(OUT + "/dist_db.tsv"):
    ref, q, d, p, sh = line.rstrip("\n").split("\t")
    near[q].append((float(d), ref))
genus_of = lambda acc: (refmeta.get(acc, {}).get("organism", "unclassified").split() or ["unclassified"])[0]
refs = []
for q in sorted(near):
    cnt = collections.Counter()
    k = 0
    for d, ref in sorted(near[q]):
        g = genus_of(ref)
        if cnt[g] >= PER_GENUS or ref in refs:
            continue
        cnt[g] += 1
        refs.append(ref)
        k += 1
        if k >= PER_Q:
            break
refs = sorted(set(refs))
print("本队列质粒 %d 条; 选入参考质粒 %d 条" % (len(ours), len(refs)))
# ② 取参考序列
if not os.path.exists(OUT + "/refs.fna"):
    with open(OUT + "/refs_ids.txt", "w") as fh:
        fh.write("\n".join(refs) + "\n")
    with open(OUT + "/refs.fna", "w") as fo:
        subprocess.run([BDC, "-db", DBD + "/ncbi_plasmid_full_seqs.fas", "-entry_batch", OUT + "/refs_ids.txt", "-outfmt", "%f"], stdout=fo, check=True)
rs = read_fasta(OUT + "/refs.fna")
rs = {k.split("|")[-1].split(".")[0] if k not in refmeta else k: v for k, v in rs.items()}
missing = [r for r in refs if r not in rs]
print("参考序列取到 %d / %d; 缺 %d" % (len(rs), len(refs), len(missing)))
with open(OUT + "/all.fna", "w") as fo:
    for k, v in ours.items():
        fo.write(">%s\n%s\n" % (k.replace("|", "_"), v))
    for r in refs:
        if r in rs:
            fo.write(">REF_%s\n%s\n" % (r, rs[r]))
if not os.path.exists(OUT + "/all.msh"):
    subprocess.run([MASH, "sketch", "-k", "21", "-s", "1000", "-i", "-p", "16", "-o", OUT + "/all", OUT + "/all.fna"], check=True, capture_output=True)
if not os.path.exists(OUT + "/dist_all.tsv"):
    with open(OUT + "/dist_all.tsv", "w") as fo:
        subprocess.run([MASH, "dist", "-p", "16", OUT + "/all.msh", OUT + "/all.msh"], stdout=fo, check=True)
names = [k.replace("|", "_") for k in ours] + ["REF_%s" % r for r in refs if r in rs]
idx = {n: i for i, n in enumerate(names)}
D = np.ones((len(names), len(names)))
for line in open(OUT + "/dist_all.tsv"):
    a, b, d, p, sh = line.rstrip("\n").split("\t")
    D[idx[a], idx[b]] = float(d)
Gr = nx.Graph()
Gr.add_nodes_from(names)
npair = 0
for i in range(len(names)):
    for j in range(i + 1, len(names)):
        if D[i, j] <= EDGE_D:
            Gr.add_edge(names[i], names[j], weight=1.0 - D[i, j])
            npair += 1
comms = nx.community.louvain_communities(Gr, weight="weight", seed=SEED, resolution=1.0)
comms = sorted([sorted(c) for c in comms], key=lambda c: (-len(c), c[0]))
cid, k = {}, 0
for c in comms:
    if len(c) == 1:
        cid[c[0]] = 0
    else:
        k += 1
        for n_ in c:
            cid[n_] = k
# 节点属性
rows = []
for n_ in names:
    if n_.startswith("REF_"):
        acc = n_[4:]
        m = refmeta.get(acc, {})
        rows.append(dict(node=n_, source="reference", accession=acc, species=m.get("organism", ""), genus=genus_of(acc), length=int(m.get("size", 0) or 0), rep=m.get("rep_type(s)", "-"),
                         relaxase=m.get("relaxase_type(s)", "-"), mob_cluster=m.get("primary_cluster_id", ""), n_classes="", community=cid[n_]))
    else:
        o = oid[n_]
        mo = meta_o[o]
        mm = mob.get((mo["accession"], mo["replicon"]), {})
        rows.append(dict(node=n_, source="ours", accession=mo["accession"], species=mo["species"], genus="Shewanella", length=mo["length"], rep=mm.get("rep_type(s)", "-"), relaxase=mm.get("relaxase_type(s)", "-"),
                         mob_cluster=mm.get("primary_cluster_id", ""), n_classes=len(cls.get((mo["accession"], mo["replicon"]), set())), community=cid[n_]))
LEN_R = lambda n_: 0.012 + 0.0040 * np.log10(max(next(r for r in rows if r["node"] == n_)["length"], 1000) / 1000.0 + 1.0)
rl = {r["node"]: r for r in rows}
rad_of = lambda n_: 0.012 + 0.006 * np.log10(max(rl[n_]["length"], 1000) / 1000.0 + 1.0)
pos, rmap = netlayout.pack_layout(Gr, cid, rad_of, SEED, spread=0.05, pull=0.006)
cols = list(rows[0].keys()) + ["x", "y", "r"]
with open(OUT + "/pl_nodes.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join([str(r[c]) for c in rows[0].keys()] + ["%.5f" % pos[r["node"]][0], "%.5f" % pos[r["node"]][1], "%.5f" % rmap[r["node"]]]) + "\n")
with open(OUT + "/pl_edges.tsv", "w") as fh:
    fh.write("a\tb\tdist\n")
    for a, b in Gr.edges():
        fh.write("%s\t%s\t%.5f\n" % (a, b, 1.0 - Gr[a][b]["weight"]))
comp = sorted([len(c) for c in nx.connected_components(Gr)], reverse=True)
cs = {}
for j in range(1, k + 1):
    mem = [r for r in rows if r["community"] == j]
    cs[j] = dict(n=len(mem), n_ours=sum(1 for r in mem if r["source"] == "ours"), genera=dict(collections.Counter(r["genus"] for r in mem).most_common(6)), rep=dict(collections.Counter(r["rep"] for r in mem).most_common(4)),
                 species_ours=dict(collections.Counter(r["species"] for r in mem if r["source"] == "ours").most_common(4)), arg_classes_ours=[r["n_classes"] for r in mem if r["source"] == "ours"])
stats = dict(n_ours=len(ours), n_refs=len(names) - len(ours), n_edges=npair, edge_dist=EDGE_D, ref_dist=REF_D, per_query=PER_Q, per_genus=PER_GENUS, n_components=len(comp), component_sizes=comp[:12],
             n_communities=k, modularity=round(float(nx.community.modularity(Gr, comms, weight="weight")), 10), n_ours_in_community=sum(1 for r in rows if r["source"] == "ours" and r["community"] != 0),
             n_ours_singleton=sum(1 for r in rows if r["source"] == "ours" and r["community"] == 0), communities=cs, seed=SEED)
json.dump(stats, open(OUT + "/pl_stats.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps({k_: v for k_, v in stats.items() if k_ != "communities"}))
for j, v in cs.items():
    print(j, v["n"], "ours", v["n_ours"], v["genera"], v["rep"], v["species_ours"], v["arg_classes_ours"][:12])
