#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT : 03_results/f4ctx/arg_context.tsv(515 个耐药 CDS) · v10 evidence/mobile/bounded_regions_99.tsv(ICE · IME · dCONJ 边界) · ice/replicon
OUTPUT: 03_results/f5fig/{rows, ticks, bands}.tsv · stats.json

图 5 hero 的数据: 行 = 带至少 1 个获得性耐药基因的复制子(质粒在上, 染色体在下); 横轴 = 沿复制子的位置(%); 淡色底带 = 该复制子上已界定的 ICE / IME / dCONJ 区域;
刻度 = 每个耐药 CDS(获得性按药物类别着色, 本属 D 类酶谱系用墨色)。
"""
import collections, json, os, sys
G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = V + "/03_results/f5fig"
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, V + "/05_scripts")
from ctxlib import tsv, split_wrap, load_replicons   # noqa: E402
from vstyle import drug_group   # noqa: E402
arg = tsv(V + "/03_results/f4ctx/arg_context.tsv")
reg = tsv(G + "/GigaScience_revision_v10_20260930/evidence/mobile/bounded_regions_99.tsv")
acq = collections.Counter((a["accession"], a["contig"]) for a in arg if a["group"] == "other AMR")
reps = sorted(acq)
rep = load_replicons(sorted({a for a, _ in reps}))
rows = []
for (acc, ctg) in reps:
    L, loc = rep[(acc, ctg)]
    sp = [a["species"] for a in arg if a["accession"] == acc][0]
    rows.append(dict(accession=acc, contig=ctg, location=loc, length=L, n_acq=acq[(acc, ctg)], n_all=sum(1 for a in arg if (a["accession"], a["contig"]) == (acc, ctg)), species=sp))
rows.sort(key=lambda r: (0 if r["location"] == "plasmid" else 1, -r["n_acq"], r["length"]))
ridx = {(r["accession"], r["contig"]): i for i, r in enumerate(rows)}
for i, r in enumerate(rows):
    r["row"] = i
ticks, bands = [], []
for a in arg:
    k = (a["accession"], a["contig"])
    if k in ridx:
        L = rep[k][0]
        mid = ((int(a["start"]) + int(a["stop"])) / 2.0) / L
        grp = "intrinsic" if a["group"] != "other AMR" else "acquired"
        ticks.append(dict(row=ridx[k], relpos=mid, cls=("Class D intrinsic" if a["group"] == "class D (intrinsic lineage)" else drug_group(a["drug_class"])), group=a["group"], symbol=a["symbol"],
                          in_element=int(bool(a["in_element"])), context=a["context_class"]))
for r_ in reg:
    k = (r_["accession"], r_["replicon"])
    if k in ridx:
        L = rep[k][0]
        for a, b in split_wrap(int(r_["bound_start"]), int(r_["bound_stop"]), L):
            bands.append(dict(row=ridx[k], x0=a / L, x1=b / L, type=r_["type"], model=r_["model"]))
def wr(name, rs, cols):
    with open(OUT + "/" + name, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for x in rs:
            fh.write("\t".join(str(x[c]) for c in cols) + "\n")
wr("rows.tsv", rows, ["row", "accession", "contig", "location", "length", "n_acq", "n_all", "species"])
wr("ticks.tsv", ticks, ["row", "relpos", "cls", "group", "symbol", "in_element", "context"])
wr("bands.tsv", bands, ["row", "x0", "x1", "type", "model"])
st = dict(n_rows=len(rows), n_plasmid=sum(1 for r in rows if r["location"] == "plasmid"), n_chromosome=sum(1 for r in rows if r["location"] == "chromosome"), n_ticks=len(ticks),
          n_acq_ticks=sum(1 for t in ticks if t["group"] == "other AMR"), n_classD_ticks=sum(1 for t in ticks if t["group"] == "class D (intrinsic lineage)"), n_bands=len(bands),
          acq_in_element=collections.Counter((rows[t["row"]]["location"], t["in_element"]) for t in ticks if t["group"] == "other AMR"))
st["acq_in_element"] = {"%s|%d" % k: v for k, v in st["acq_in_element"].items()}
json.dump(st, open(OUT + "/stats.json", "w"), indent=1)
print(json.dumps(st))
