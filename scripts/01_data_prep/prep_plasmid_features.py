#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
质粒 × 特征矩阵(F6 b): 本队列 78 条质粒各自的 复制子类型 / 松弛酶 / MPF / 获得性耐药药物类别 / 耐药基因数, 按 Mash 社区排序。
INPUT : 03_results/f5net/pl_nodes.tsv(ours 78 条; 社区号、rep、relaxase 取自 mob_recon) · 03_results/mobrecon/out/*/contig_report.txt(mpf_type)
        03_results/f4net/arg_vectors.tsv(340 个获得性 ARG: replicon, drug_class)
OUTPUT: 03_results/f5net/pl_features.tsv · pl_features.json(列定义与汇总)
口径: 一条质粒带某药物类别 = 该复制子上至少一个获得性 ARG 属该类别(8 个显示组, 与 F5 同一函数 vs.drug_group); IncC 取 rep 含 "IncC"; MOB 类取 relaxase 字段里出现的类;
      MPF 取 mpf_type 字段里出现的型别(F/T/G); 没有 MOB-suite 记录的质粒所有 mob 特征为 0 → 与「检出为阴性」区分: 另列 typed(mob_recon 有这条质粒的记录)。
"""
import collections, csv, glob, json
import vstyle as vs

V = vs.W
OUT = V + "/03_results/f5net"


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


nodes = [r for r in tsv(OUT + "/pl_nodes.tsv") if r["source"] == "ours"]
assert len(nodes) == 78
mob = {}
for f in sorted(glob.glob(V + "/03_results/mobrecon/out/*/contig_report.txt")):
    acc = f.split("/")[-2]
    for r in tsv(f):
        mob[(acc, r["contig_id"].split()[0])] = r
args = tsv(V + "/03_results/f4net/arg_vectors.tsv")
grp = collections.defaultdict(set)
narg = collections.Counter()
for a in args:
    if a["location"] == "plasmid":
        grp[(a["accession"], a["replicon"])].add(vs.drug_group(a["drug_class"]))
        narg[(a["accession"], a["replicon"])] += 1
rows = []
for n in nodes:
    acc = n["accession"]
    rep = n["node"][len(acc) + 1:]
    m = mob.get((acc, rep))
    mpf = m["mpf_type"] if m else "-"
    relax = n["relaxase"]
    g = grp.get((acc, rep), set())
    rows.append(dict(node=n["node"], accession=acc, species=n["species"], replicon=rep, length=int(n["length"]), community=int(n["community"]), typed=int(m is not None),
                     incc=int("IncC" in n["rep"]), other_rep=int(n["rep"] not in ("-", "") and "IncC" not in n["rep"]),
                     mobf=int("MOBF" in relax), mobh=int("MOBH" in relax), mobp=int("MOBP" in relax), mobq=int("MOBQ" in relax),
                     mpf_f=int("MPF_F" in mpf), mpf_t=int("MPF_T" in mpf), mpf_g=int("MPF_G" in mpf),
                     **{("d_%d" % i): int(k in g) for i, k in enumerate(vs.DRUG_ORDER)}, n_arg=narg.get((acc, rep), 0), n_classes=int(n["n_classes"])))
assert sum(r["n_arg"] for r in rows) == sum(1 for a in args if a["location"] == "plasmid"), "有质粒上的 ARG 没落进 78 条质粒"
with open(OUT + "/pl_features.tsv", "w") as fh:
    cols = list(rows[0].keys())
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")
summ = dict(n=len(rows), n_typed=sum(r["typed"] for r in rows), n_incc=sum(r["incc"] for r in rows), n_with_arg=sum(1 for r in rows if r["n_arg"]), n_arg_on_plasmids=sum(r["n_arg"] for r in rows),
            n_with_ge3_classes=sum(1 for r in rows if sum(r["d_%d" % i] for i in range(len(vs.DRUG_ORDER))) >= 3),
            by_mob={k: sum(r[k] for r in rows) for k in ("mobf", "mobh", "mobp", "mobq")}, by_mpf={k: sum(r[k] for r in rows) for k in ("mpf_f", "mpf_t", "mpf_g")},
            drug_order=vs.DRUG_ORDER, by_drug={vs.DRUG_ORDER[i]: sum(r["d_%d" % i] for r in rows) for i in range(len(vs.DRUG_ORDER))})
json.dump(summ, open(OUT + "/pl_features.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(summ, ensure_ascii=False))
