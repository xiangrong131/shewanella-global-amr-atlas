#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
每个获得性耐药 CDS 的『载体』: 它在哪种质粒上(MOB-suite 分型)、或在染色体上的哪类元件里(ICE/IME · 整合子 · IS 旁 · 都不是), 以及它属于哪个岛、哪个岛家族(序列相似网络的社区)。
INPUT : 03_results/f4ctx/arg_context.tsv(获得性 = group 'other AMR', 340 个 CDS) · 03_results/mobrecon/out/*/contig_report.txt · 03_results/f4ctx/islands/islands.tsv · 03_results/f4net/isl_nodes.tsv
        · 03_results/f3ctx/signature_context.tsv(与所在复制子比的二核苷酸签名百分位)
OUTPUT: 03_results/f4net/arg_vectors.tsv · vector_stats.json

载体类(互斥, 一个 CDS 只落一类, 优先级自上而下):
  质粒: IncC(MOB-suite 复制子类型含 IncC) · 其它已分型质粒(有 rep 簇或松弛酶) · 未分型质粒(装配里标 plasmid, MOB-suite 认不出)
  染色体: ICE/IME(落在 v10 已界定 ICE/IME/dCONJ 区域内) · 整合子(IntegronFinder complete/In0 内, 且不在 ICE 里) · IS 旁(最近 ISEScan IS ≤1 kb, 且不在前两类里) · 无元件证据
同时给每个 CDS 的四个独立证据位(质粒 / ICE-IME / 整合子 / IS ≤1 kb)与「签名偏离」(与所在复制子比的 δ 百分位 ≥0.95): 组合矩阵(UpSet)读这几位, 不读互斥类。
岛家族 = isl_nodes.tsv 的 Louvain 社区(0 = 单点, 无共享)。
"""
import collections, csv, glob, json, os

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = V + "/03_results/f4net"


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


mob = {}
for f in sorted(glob.glob(V + "/03_results/mobrecon/out/*/contig_report.txt")):
    acc = f.split("/")[-2]
    for r in tsv(f):
        mob[(acc, r["contig_id"].split()[0])] = r
assert len(mob) >= 280, len(mob)
isl = tsv(V + "/03_results/f4ctx/islands/islands.tsv")
nodes = {r["island"]: r for r in tsv(OUT + "/isl_nodes.tsv")}
by_rep = collections.defaultdict(list)
for r in isl:
    by_rep[(r["accession"], r["replicon"])].append(r)
sig = {}
for r in tsv(V + "/03_results/f3ctx/signature_context.tsv"):
    if r["group"] == "other AMR":
        sig[(r["accession"], r["contig"], int(r["start"]), int(r["stop"]))] = float(r["pctile"])
rows = []
for r in tsv(V + "/03_results/f4ctx/arg_context.tsv"):
    if r["group"] != "other AMR":
        continue
    acc, ctg = r["accession"], r["contig"]
    a, b = sorted((int(r["start"]), int(r["stop"])))
    m = mob.get((acc, ctg))
    rep_type = m["rep_type(s)"] if m else "NA"
    relax = m["relaxase_type(s)"] if m else "NA"
    mpf = m["mpf_type"] if m else "NA"
    cc = r["context_class"]
    in_ice = int(cc == "ICE/IME/dCONJ" or r["in_element"] not in ("", "0"))
    in_int = int(r["in_integron"] not in ("", "0"))
    is1 = int(r["dist_is"] != "" and int(r["dist_is"]) <= 1000)
    if r["location"] == "plasmid":
        if "IncC" in rep_type:
            vec = "Plasmid IncC"
        elif rep_type not in ("-", "NA", "") or relax not in ("-", "NA", ""):
            vec = "Plasmid, other typed"
        else:
            vec = "Plasmid, untyped"
    else:
        vec = "ICE/IME" if in_ice else ("Integron" if in_int else ("IS-flanked" if is1 else "No element"))
    isld = [x for x in by_rep.get((acc, ctg), []) if int(x["start"]) <= b and int(x["end"]) >= a]
    assert len(isld) <= 1, (acc, ctg, a, b)
    iid = isld[0]["island"] if isld else ""
    pc = sig.get((acc, ctg, a, b))
    rows.append(dict(accession=acc, species=r["species"], replicon=ctg, location=r["location"], start=a, stop=b, symbol=r["symbol"], drug_class=r["drug_class"], island=iid,
                     community=(nodes[iid]["community"] if iid else ""), vector=vec, rep_type=rep_type, relaxase=relax, mpf=mpf,
                     plasmid=int(r["location"] == "plasmid"), ice=in_ice, integron=in_int, is1kb=is1, atypical=("" if pc is None else int(pc >= 0.95))))
cols = list(rows[0].keys())
with open(OUT + "/arg_vectors.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")
st = dict(n_acquired=len(rows), by_vector=dict(collections.Counter(r["vector"] for r in rows)), n_in_island=sum(1 for r in rows if r["island"] != ""),
          by_community=dict(collections.Counter(r["community"] for r in rows if r["island"] != "")), n_atypical_known=sum(1 for r in rows if r["atypical"] != ""),
          plasmid_rep_types=dict(collections.Counter(r["rep_type"] for r in rows if r["location"] == "plasmid").most_common(10)))
json.dump(st, open(OUT + "/vector_stats.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(st, ensure_ascii=False))
