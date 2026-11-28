#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
F3 b 的逐基因表: 每个耐药 CDS 一行, 两个独立读数 —— 到最近 IS 的距离(ISEScan, 完整/染色体级基因组)与二核苷酸签名偏离的百分位(prep_signature.py)。
INPUT : 03_results/f4ctx/arg_context.tsv(515 个耐药 CDS: 到最近 IS 的距离、复制子)· 03_results/f3ctx/signature_context.tsv(二核苷酸签名 δ 及其在同复制子参照 CDS 里的百分位)
        03_results/f3ctx/hits_context.tsv(D 类酶命中的谱系)· 03_results/f3fig/stats.json(核心基因与临床窗口的分母, 由 prep_f3_locus.py 写出)
OUTPUT: 03_results/f3fig/{genemap.tsv, genemap_stats.json}
分组(照 arg_context.group): 内源 D 类酶 = 'class D (intrinsic lineage)' · 获得性 D 类酶 = 'class D (acquired-type)' · 其它耐药基因 = 'other AMR';
        qnrA(55)不画(它是内源层的另一个基因, 不属本图的 OXA 问题); 两个读数都有的才进表(有 ISEScan 结果且在签名表里), 差额在 stats 里报。
单位 = 耐药 CDS; 横坐标 = 基因到最近 IS 的间隙(bp → kb; 重叠 = 0), 纵坐标 = 签名偏离 δ 在该复制子参照 CDS 里的百分位(0 = 最典型, 1 = 最偏离)。
"""
import collections, csv, json, os
import numpy as np
V = os.environ.get("V12_ROOT", "${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline")
R = V + "/03_results"
OUT = os.environ.get("GENEMAP_OUT", R + "/f3fig")


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


GROUPS = [("class D (intrinsic lineage)", "Class D intrinsic"), ("class D (acquired-type)", "Acquired class D"), ("other AMR", "Other resistance")]
arg = tsv(R + "/f4ctx/arg_context.tsv")
sig = {}
for r in tsv(R + "/f3ctx/signature_context.tsv"):
    k = (r["accession"], r["contig"], int(r["start"]), int(r["stop"]))
    assert k not in sig, "签名表里键重复: %s" % (k,)
    sig[k] = r
hit = {}
for r in tsv(R + "/f3ctx/hits_context.tsv"):
    hit[(r["accession"], r["replicon"], int(r["start"]), int(r["stop"]))] = r
gmap = dict(GROUPS)
rows, n_has_is, no_sig = [], collections.Counter(), collections.Counter()
for r in arg:
    if r["group"] not in gmap or r["has_isescan"] != "1" or r["dist_is"] == "":
        continue
    n_has_is[gmap[r["group"]]] += 1
    k = (r["accession"], r["contig"], int(r["start"]), int(r["stop"]))
    if k not in sig:
        no_sig[gmap[r["group"]]] += 1
        continue
    s = sig[k]
    assert s["location"] == r["location"] and s["symbol"] == r["symbol"], ("两张表对同一个基因的位置 / 名字不一致", k)
    lin = hit[k]["lineage"] if (r["group"] == "class D (intrinsic lineage)" and k in hit) else ""
    assert (r["group"] != "class D (intrinsic lineage)") or lin, ("内源 D 类酶在 hits_context 里找不到谱系", k)
    rows.append(dict(group=gmap[r["group"]], accession=r["accession"], species=r["species"], contig=r["contig"], location=r["location"], start=int(r["start"]), stop=int(r["stop"]),
                     symbol=r["symbol"], lineage=lin, dist_is_kb=int(r["dist_is"]) / 1000.0, sig_delta=float(s["delta"]), sig_pctile=float(s["pctile"])))
order = {g: i for i, (_, g) in enumerate(GROUPS)}
rows.sort(key=lambda d: (order[d["group"]], d["accession"], d["contig"], d["start"]))
cols = ["group", "accession", "species", "contig", "location", "start", "stop", "symbol", "lineage", "dist_is_kb", "sig_delta", "sig_pctile"]
os.makedirs(OUT, exist_ok=True)
with open(OUT + "/genemap.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\t".join(cols) + "\n")
    for d in rows:
        fh.write("\t".join(("%.3f" % d[c] if c == "dist_is_kb" else ("%.5f" % d[c] if c in ("sig_delta", "sig_pctile") else str(d[c]))) for c in cols) + "\n")
st = json.load(open(R + "/f3fig/stats.json"))
w15 = st["within_1500"]
n = collections.Counter(d["group"] for d in rows)
sel = {g: [d for d in rows if d["group"] == g] for _, g in GROUPS}
sel["OXA-48-like"] = [d for d in sel["Class D intrinsic"] if d["lineage"] == "OXA-48-like"]
stats = dict(n={**{g: n[g] for _, g in GROUPS}, "OXA-48-like": len(sel["OXA-48-like"]), "Core genes": w15["Core genes"][1], "Clinical blaOXA-48": w15["Clinical blaOXA-48"][1]},
             n_with_isescan=dict(n_has_is), n_without_signature=dict(no_sig), qnrA_not_drawn=sum(1 for r in arg if r["group"] == "qnrA"))
st_ = {}
for g, ds in sel.items():
    x = np.array([d["dist_is_kb"] for d in ds])
    y = np.array([d["sig_pctile"] for d in ds])
    st_[g] = dict(n=len(ds), within_1500=int((x <= 1.5).sum()), ge95=int((y >= 0.95).sum()), median_dist_kb=float(np.median(x)), median_pctile=float(np.median(y)),
                  at_zero=int((x == 0).sum()), within_50bp=int((x <= 0.05).sum()))
chr_ = [d for d in sel["Other resistance"] if d["location"] == "chromosome"]
pla_ = [d for d in sel["Other resistance"] if d["location"] == "plasmid"]
st_["Other resistance|chromosome"] = dict(n=len(chr_), ge95=sum(1 for d in chr_ if d["sig_pctile"] >= 0.95), median_pctile=float(np.median([d["sig_pctile"] for d in chr_])))
st_["Other resistance|plasmid"] = dict(n=len(pla_), ge95=sum(1 for d in pla_ if d["sig_pctile"] >= 0.95), median_pctile=float(np.median([d["sig_pctile"] for d in pla_])))
stats["groups"] = st_
stats["core_clinical_within_1500"] = {"Core genes": w15["Core genes"], "Clinical blaOXA-48": w15["Clinical blaOXA-48"]}
json.dump(stats, open(OUT + "/genemap_stats.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False, sort_keys=True)
print(json.dumps(stats, indent=1, ensure_ascii=False, sort_keys=True)[:2200])
