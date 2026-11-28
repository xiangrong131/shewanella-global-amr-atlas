#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v25 · F4 c 的前置: 完整基因组里 blaNDM-1 所在的 10 条复制子的拓扑(环状 / 线状), 取 NCBI Nucleotide 记录的 topology 字段(esummary, db=nuccore)。
为什么要有: F4 c 把复制子按环状展开、blaNDM-1 放在中央(与 blaNDM-1 相对的一点是两端); 展开只对环状复制子成立, 所以先查记录, 不凭「complete sequence」的字样默认。
INPUT : 03_results/f_ndm1/panels/replicon.tsv(prep_f4_panels.py)· 网络(NCBI E-utilities; 一次 1 个请求, 10 个登记号)
OUTPUT: 03_results/f_ndm1/panels/replicon_topology.tsv(accession, contig, topology, slen, genome, title, queried)
不进 run_all_v12.sh(要联网, 产物视为输入; 与 PLSDB / eggNOG 同类): 重跑 = 手工 python3 prep_f4_topology.py; 之后 prep_f4_replicons.py 逐行核对它与 replicon.tsv 的长度。
"""
import csv, datetime, json, urllib.request

V = "${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline"
P = V + "/03_results/f_ndm1/panels"
rep = list(csv.DictReader(open(P + "/replicon.tsv", encoding="utf-8"), delimiter="\t"))
assert len(rep) == 10
ids = ",".join(r["contig"] for r in rep)
url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=nuccore&retmode=json&id=" + ids
d = json.load(urllib.request.urlopen(url, timeout=60))["result"]
by = {d[u]["accessionversion"]: d[u] for u in d["uids"]}
assert set(by) == {r["contig"] for r in rep}, sorted(set(by) ^ {r["contig"] for r in rep})
now = datetime.datetime.utcnow().strftime("%Y-%m-%d")
with open(P + "/replicon_topology.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("accession\tcontig\ttopology\tslen\tgenome\ttitle\tqueried\n")
    for r in rep:
        x = by[r["contig"]]
        assert int(x["slen"]) == int(r["replicon_bp"]), (r["contig"], x["slen"], r["replicon_bp"])
        fh.write("%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % (r["accession"], r["contig"], x["topology"], x["slen"], x["genome"], x["title"].replace("\t", " "), now))
print("ok", {by[c]["topology"] for c in by})
