#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT  : v10 evidence/context/{AMR_cluster_members, packing_replicons, packing_CDF, paired_compartment_hosts, paired_compartment_effects}.tsv
         v10 source_data/{V10_F5_genes, V10_F5_links, V10_F5_seqs}.tsv
OUTPUT : 03_results/f7/{raster_rows, raster_ticks, density_rows, packing_rows, arr_seqs, arr_genes, arr_links}.tsv · F7_stats.json

F7 = AMR 特征的物理上下文。hero = 85 个「至少 2 个耐药 CDS」的复制子, 每行一个复制子、每个耐药 CDS 一根刻度(逐观测)。
统计量全部沿用 v10 的口径(项目平衡 · 项目自举 · 条件置换零模型), 这里只多做一件 v10 没有给的事:
  把「质粒 vs 染色体的密度」拆成**各自的**项目平衡均值 + 项目自举区间(v10 只给了差与比), 因为图上要画两个并排的带+刻度,
  而不是一个比值点(比值/差是汇总量, 画成孤立点属 L0.3 族级禁令)。
"""
import collections, csv, json, os
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/GigaScience_revision_v10_20260930"
OUT = G + "/v12_pipeline/03_results/f7"
os.makedirs(OUT, exist_ok=True)
SEED, NBOOT = 6093010, 4999


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def wr(name, rows, cols):
    with open(OUT + "/" + name, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")


import sys
sys.path.insert(0, G + "/v12_pipeline/05_scripts")
from vstyle import drug_group   # noqa: E402

# ── 光栅: 85 个复制子 ──
pr = tsv(V + "/evidence/context/packing_replicons.tsv")
assert len(pr) == 85 and collections.Counter(r["location"] for r in pr) == {"chromosome": 62, "plasmid": 23}
key = {(r["accession"], r["contig"]): r for r in pr}
mem = tsv(V + "/evidence/context/AMR_cluster_members.tsv")
on = [m for m in mem if (m["accession"], m["contig"]) in key]
per = collections.Counter((m["accession"], m["contig"]) for m in on)
for k, r in key.items():
    assert per[k] == int(r["n_arg"]), "复制子 %s 上的耐药 CDS 数 %d 与 packing_replicons.n_arg %s 不符" % (k, per[k], r["n_arg"])
assert len(on) == 456 == sum(int(r["n_arg"]) for r in pr)
rows = sorted(pr, key=lambda r: (0 if r["location"] == "plasmid" else 1, -int(r["n_arg"]), float(r["n_cds"])))
ridx = {(r["accession"], r["contig"]): i for i, r in enumerate(rows)}
ticks = []
for m in on:
    L = int(m["replicon_bp"])
    s, e = int(m["start"]), int(m["stop"])
    e2 = e + L if e < s else e                      # 跨原点的 CDS 用环形算术
    mid = ((s + e2) / 2.0) % L
    ticks.append(dict(row=ridx[(m["accession"], m["contig"])], relpos=mid / L, drug=drug_group(m["drug_class"]), symbol=m["symbol"], raw_drug=m["drug_class"], location=m["location"]))
wr("raster_rows.tsv", [dict(row=i, accession=r["accession"], contig=r["contig"], species=r["species"], project=r["project"], location=r["location"], n_arg=r["n_arg"], n_cds=r["n_cds"],
                            observed=r["observed"], expected=r["expected"]) for i, r in enumerate(rows)],
   ["row", "accession", "contig", "species", "project", "location", "n_arg", "n_cds", "observed", "expected"])
wr("raster_ticks.tsv", ticks, ["row", "relpos", "drug", "symbol", "raw_drug", "location"])

# ── b: 逐组、逐复制子类型的项目平衡密度 + 项目自举区间 ──
ph = tsv(V + "/evidence/context/paired_compartment_hosts.tsv")
groups = ["All AMR", "Major OXA", "qnrA", "Other class D", "Other AMR"]
assert set(r["group"] for r in ph) == set(groups)
rng = np.random.default_rng(SEED)
dens = []
for g in groups:
    rr = [r for r in ph if r["group"] == g]
    pj = collections.defaultdict(list)
    for r in rr:
        pj[r["project"]].append((float(r["chr_density"]), float(r["plasmid_density"])))
    P = sorted(pj)
    mat = np.array([np.mean(pj[p], axis=0) for p in P])             # 项目 × (chr, plasmid) 的项目内均值
    est = mat.mean(axis=0)
    bs = np.empty((NBOOT, 2))
    for b in range(NBOOT):
        bs[b] = mat[rng.integers(0, len(P), len(P))].mean(axis=0)
    lo, hi = np.percentile(bs, [2.5, 97.5], axis=0)
    calls = (sum(int(r["chr_calls"]) for r in rr), sum(int(r["plasmid_calls"]) for r in rr))
    for j, comp in enumerate(("chromosome", "plasmid")):
        dens.append(dict(group=g, compartment=comp, estimate=est[j], lo=lo[j], hi=hi[j], n_hosts=len(rr), n_projects=len(P), calls=calls[j]))
pe = {r["group"]: r for r in tsv(V + "/evidence/context/paired_compartment_effects.tsv")}
for g in groups:
    d = {x["compartment"]: x for x in dens if x["group"] == g}
    assert abs(d["chromosome"]["estimate"] - float(pe[g]["chr_density"])) < 1e-9 and abs(d["plasmid"]["estimate"] - float(pe[g]["plasmid_density"])) < 1e-9, "密度均值与 v10 effects 表不一致: " + g
wr("density_rows.tsv", dens, ["group", "compartment", "estimate", "lo", "hi", "n_hosts", "n_projects", "calls"])

# ── c: 观测对条件置换零模型 ──
pk = tsv(V + "/evidence/context/packing_CDF.tsv")
assert len(pk) == 18
wr("packing_rows.tsv", pk, ["location", "threshold_CDS", "observed", "expected", "null_lo", "null_hi", "n_hosts", "n_projects", "null_p"])

# ── d: 共享排列 ──
seqs = tsv(V + "/source_data/V10_F5_seqs.tsv")
genes = tsv(V + "/source_data/V10_F5_genes.tsv")
links = tsv(V + "/source_data/V10_F5_links.tsv")
ids = {s["seq_id"] for s in seqs}
assert len(seqs) == 9 and {g["seq_id"] for g in genes} == ids and all(l["seq_id"] in ids and l["seq_id2"] in ids for l in links)
wr("arr_seqs.tsv", seqs, ["seq_id", "name", "length", "pattern", "accession", "contig", "location", "species", "project", "features", "orientation", "crosses_origin", "linear_boundary_censored", "display_censored_side", "display_order"])
wr("arr_genes.tsv", genes, ["seq_id", "feat_id", "start", "end", "strand", "gene", "product", "label", "category", "pattern"])
wr("arr_links.tsv", links, ["seq_id", "seq_id2", "start", "end", "start2", "end2", "identity", "strand", "pattern"])

cls = collections.Counter(t["drug"] for t in ticks)
stats = dict(n_replicons=85, n_plasmid=23, n_chromosome=62, n_ticks=len(ticks), ticks_by_location=dict(collections.Counter(t["location"] for t in ticks)),
             drug_groups=dict(cls), seed=SEED, nboot=NBOOT,
             density={g: {x["compartment"]: [round(x["estimate"], 4), round(x["lo"], 4), round(x["hi"], 4)] for x in dens if x["group"] == g} for g in groups},
             n_hosts=49, n_projects=43)
json.dump(stats, open(OUT + "/F7_stats.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(stats, ensure_ascii=False)[:1500])
