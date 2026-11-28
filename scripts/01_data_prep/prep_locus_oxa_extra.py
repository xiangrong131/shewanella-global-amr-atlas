#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
座位上有 OXA、但 v10 的 AMRFinderPlus 类群调用没有它的基因: 它们在元件上吗?(灵敏度分析, 对应独立审阅意见「D 类酶集合不是同一个集合」)
INPUT : 03_results/f3locus/states.tsv(tblastn 在 pcp–调控因子之间找到的 OXA: 坐标 · 一致度 · 谱系) · v10 source_data/F2_unique_membership.tsv(AMRFinder 调用的 D 类酶) · v10 bounded_regions_99.tsv
        gi/genomad · gi/isescan · annot/<acc>(Bakta) · 03_results/f3ctx/signature_context.tsv(prep_signature.py 已算好签名)
OUTPUT: 03_results/f3ctx/locus_only_context.tsv · locus_only_summary.json

两层: ① 全队列 —— 座位上有 OXA 的基因组里有多少 AMRFinder 没调用, 它们是哪些物种、tblastn 一致度多少(调用与否的差别主要是一致度: 调用的中位 98.6%, 没调用的更分歧);
      ② 完整/染色体级基因组里的这些基因: 与已界定的 ICE/IME/dCONJ 区域、geNomad 前噬菌体的重叠, 到最近 IS 的距离, GC 与二核苷酸签名百分位(整合子这一项没有判: IntegronFinder 只跑了有耐药 CDS 的基因组)。
"""
import collections, csv, json
import numpy as np
import ctxlib
from sigcore import GenomeSig, has_annot

G = ctxlib.G
V = G + "/v12_pipeline"
OUT = V + "/03_results/f3ctx"
tsv = ctxlib.tsv
L_ = V + "/03_results/f3locus"
comp = set(l.strip() for l in open(G + "/ice/complete.txt") if l.strip())
called = {r["accession"] for r in tsv(ctxlib.V10 + "/source_data/F2_unique_membership.tsv")}
states = tsv(V + "/03_results/f3locus/states.tsv")
at = [s for s in states if s["state"].startswith("oxa_at_locus")]
unc = [s for s in at if s["accession"] not in called]
pid = lambda s: float(s["oxa_pid"])
cohort = dict(n_oxa_at_locus=len(at), n_called=len(at) - len(unc), n_uncalled=len(unc), uncalled_species=collections.Counter(s["species"] for s in unc).most_common(12),
              uncalled_lineage=dict(collections.Counter(s["oxa_lineage"] for s in unc)), pid_called_median=float(np.median([pid(s) for s in at if s["accession"] in called])),
              pid_uncalled_median=float(np.median([pid(s) for s in unc])), pid_uncalled_min=min(pid(s) for s in unc), pid_uncalled_p10=float(np.percentile([pid(s) for s in unc], 10)),
              pid_uncalled_max=max(pid(s) for s in unc),
              oxa48_like_at_locus=sum(1 for s in at if s["oxa_lineage"] == "OXA-48-like"), oxa48_like_uncalled=sum(1 for s in unc if s["oxa_lineage"] == "OXA-48-like"))
# ③ AMRFinder 调用的 D 类酶基因 × 它在不在座位上(独立审阅: 「D 类酶基因」不是同一个集合, F3 标题「占据一个座位」要有证据):
#    concordance.tsv 每行是一个调用的基因(876 行); at_locus = 基因坐标落在 pcp–调控因子区间内; 座位能不能分型取决于该基因组的 states
conc = tsv(L_ + "/concordance.tsv")
TYPED, UNTYP = {"oxa_at_locus", "oxa_at_locus_extra"}, {"contig_ends", "anchor_displaced", "locus_absent"}
assert {r["genome_state"] for r in conc} <= TYPED | UNTYP, {r["genome_state"] for r in conc}
cross = collections.OrderedDict()
for lin in ("OXA-55-like", "OXA-48-like", "OXA-548-like", "OXA-900-like", "Acquired-type"):
    rs = [r for r in conc if r["lineage"] == lin]
    cross[lin] = dict(n=len(rs), at_locus=sum(1 for r in rs if r["at_locus"] == "1"),
                      typed_elsewhere=sum(1 for r in rs if r["at_locus"] == "0" and r["genome_state"] in TYPED),
                      untypable=sum(1 for r in rs if r["at_locus"] == "0" and r["genome_state"] in UNTYP))
    assert cross[lin]["n"] == cross[lin]["at_locus"] + cross[lin]["typed_elsewhere"] + cross[lin]["untypable"], lin
assert all(v["at_locus"] == 0 for k, v in cross.items() if k == "Acquired-type")
intr = [v for k, v in cross.items() if k != "Acquired-type"]
cohort["call_x_locus"] = dict(by_lineage=cross, intrinsic_n=sum(v["n"] for v in intr), intrinsic_at_locus=sum(v["at_locus"] for v in intr),
                              intrinsic_typed_elsewhere=sum(v["typed_elsewhere"] for v in intr), intrinsic_untypable=sum(v["untypable"] for v in intr))
assert cohort["call_x_locus"]["intrinsic_at_locus"] == cohort["n_called"], (cohort["call_x_locus"]["intrinsic_at_locus"], cohort["n_called"])
# 完整/染色体级基因组里的同一检验(用基因坐标, 不靠 AMRFinder 的基因组级标签): 内源谱系的调用基因落在座位区间内的个数
st_acc = {r["accession"]: r for r in states}
cc_rows = [h for h in tsv(V + "/03_results/f3ctx/hits_context.tsv") if h["lineage"] != "Acquired-type"]
cc_out = []
for h in cc_rows:
    s_ = st_acc[h["accession"]]
    a_, b_ = sorted((int(h["start"]), int(h["stop"])))
    inside = bool(s_["interval_lo"]) and s_["contig"] == h["replicon"] and a_ <= int(s_["interval_hi"]) and b_ >= int(s_["interval_lo"])
    if not inside:
        cc_out.append(dict(accession=h["accession"], lineage=h["lineage"], genome_state=s_["state"]))
cohort["complete_called"] = dict(n_intrinsic=len(cc_rows), n_in_interval=len(cc_rows) - len(cc_out), outside=cc_out)
ex = [s for s in unc if s["accession"] in comp]
accs = sorted({s["accession"] for s in ex})
ELEM = ctxlib.load_elements()
PROV, IS, no_geno, no_is = ctxlib.load_proviruses_is(accs)
REP = ctxlib.load_replicons(accs)
rows = []
no_annot = [a for a in accs if not has_annot(a)]
for acc in accs:
    gs = GenomeSig(acc) if acc not in no_annot else None
    for s in [x for x in ex if x["accession"] == acc]:
        ctg = s["contig"]
        a, b = sorted((int(s["oxa_lo"]), int(s["oxa_hi"])))
        L, loc = REP[(acc, ctg)]
        circ = (gs.a.topology[ctg] == "circular") if gs else (loc != "linear")
        r = gs.gene(ctg, a, b) if gs else dict(gc_pctile=float("nan"), pctile_rep=None)
        el = [e for e in ELEM.get((acc, ctg), []) if e[0] <= b and e[1] >= a]
        pv = [e for e in PROV.get((acc, ctg), []) if e[0] <= b and e[1] >= a]
        gap, who = ctxlib.nearest(IS.get((acc, ctg), []), a, b, L, circ)
        n1 = sum(1 for e in IS.get((acc, ctg), []) if ctxlib.circ_gap(a, b, e[0], e[1], L, circ) <= 1000)
        n5 = sum(1 for e in IS.get((acc, ctg), []) if ctxlib.circ_gap(a, b, e[0], e[1], L, circ) <= 5000)
        rows.append(dict(accession=acc, species=s["species"], location=loc, contig=ctg, start=a, stop=b, tblastn_pid=pid(s), lineage=s["oxa_lineage"], in_element=int(bool(el)), in_provirus=int(bool(pv)),
                         has_isescan=int(acc not in no_is), dist_is="" if gap is None else gap, is_family="" if who is None else who[1], n_is_1kb=n1, n_is_5kb=n5,
                         gc_pctile="" if r["gc_pctile"] != r["gc_pctile"] else round(r["gc_pctile"], 4), sig_pctile=round(r["pctile_rep"], 4) if r["pctile_rep"] is not None else ""))
cols = list(rows[0].keys())
with open(OUT + "/locus_only_context.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")
scan = [r for r in rows if r["has_isescan"]]
sig = [float(r["sig_pctile"]) for r in rows if r["sig_pctile"] != ""]
summ = dict(cohort=cohort, n_complete=len(rows), n_no_geNomad=len(no_geno), n_no_isescan=len(no_is), species=dict(collections.Counter(r["species"] for r in rows)), lineage=dict(collections.Counter(r["lineage"] for r in rows)),
            pid_median=float(np.median([r["tblastn_pid"] for r in rows])), pid_min=min(r["tblastn_pid"] for r in rows), pid_max=max(r["tblastn_pid"] for r in rows),
            in_element=sum(r["in_element"] for r in rows), in_provirus=sum(r["in_provirus"] for r in rows), n_scan=len(scan), is_1kb=sum(1 for r in scan if int(r["n_is_1kb"]) > 0),
            is_5kb=sum(1 for r in scan if int(r["n_is_5kb"]) > 0), dist_is_median=float(np.median([int(r["dist_is"]) for r in scan])) if scan else None,
            no_bakta_annotation=no_annot, gc_pctile_median=float(np.median([float(r["gc_pctile"]) for r in rows if r["gc_pctile"] != ""])), n_sig=len(sig), sig_median=float(np.median(sig)) if sig else None, sig_ge95=int(sum(1 for x in sig if x >= 0.95)))
json.dump(summ, open(OUT + "/locus_only_summary.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(summ, ensure_ascii=False, indent=1)[:2500])
