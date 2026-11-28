#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT : amr/amrfinder_all.tsv(type == AMR, 192 个完整/染色体级基因组, 515 个耐药 CDS) · v10 source_data/F2_unique_membership.tsv(D 类酶命中与谱系) · v12 03_results/f3/tips.tsv
        ice/complete.txt · ice/replicon/<acc>.tsv · v10 evidence/mobile/bounded_regions_99.tsv · gi/genomad · gi/isescan · 03_results/f4ctx/integron/<acc>/…/<acc>.integrons(IntegronFinder)
        ice/elements_cargo.tsv(阳性对照: 9 月 ICE 货舱表)
OUTPUT: 03_results/f4ctx/{arg_context.tsv, arg_null_expect.tsv, arg_summary.json}

问题: 本属的耐药基因落在哪一类可动元件上? 单元 = 耐药 CDS; 分组 = 本属固有 D 类酶 · 获得性类 D 类酶(OXA-1/-2/-9/-10 等) · qnrA · 其它耐药基因。
元件类别(互不覆盖地逐基因判): 质粒 / 染色体 ICE·IME·dCONJ 边界内 / 前噬菌体内 / 整合子内(IntegronFinder complete·In0·CALIN) / IS 1 kb 内 / 其余。
零模型: 同一复制子上随机放置(起点均匀, 用该基因自己的长度), 泊松二项。阳性对照: ice/elements_cargo.tsv 里的 34 个货舱耐药基因必须被判『在元件内』。
"""
import collections, csv, json, os, sys
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
V10 = G + "/GigaScience_revision_v10_20260930"
OUT = V + "/03_results/f4ctx"
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, V + "/05_scripts")
from ctxlib import tsv, load_elements, load_proviruses_is, load_replicons, circ_gap, nearest, cover_fraction, poisson_binomial, circular_span   # noqa: E402

complete = [l.strip() for l in open(G + "/ice/complete.txt") if l.strip()]
cset = set(complete)
amr = [r for r in tsv(G + "/amr/amrfinder_all.tsv") if r["Type"] == "AMR" and r["Name"] in cset]
assert len(amr) == 515, len(amr)
rep = load_replicons(complete)
ELEM = load_elements()
PROV, IS, no_geno, no_is = load_proviruses_is(complete)

# ───── D 类酶命中(按坐标重叠认) ─────
mem = tsv(V10 + "/source_data/F2_unique_membership.tsv")
tips = tsv(V + "/03_results/f3/tips.tsv")
lin_rep = {t["id"]: t["lineage"] for t in tips if t["kind"] == "S"}
MAIN = ("OXA-48-like", "OXA-55-like", "OXA-548-like", "OXA-900-like")
oxa_by = collections.defaultdict(list)
for m in mem:
    if m["accession"] in cset:
        oxa_by[(m["accession"], m["contig"])].append((int(m["start"]), int(m["stop"]), lin_rep[m["representative"]]))

# ───── 整合子 ─────
INT = collections.defaultdict(list)
n_integron_genomes = 0
idir = OUT + "/integron"
done = os.path.exists(idir + "/ALLDONE")
if done:
    for acc in sorted(os.listdir(idir)):
        p = "%s/%s/Results_Integron_Finder_%s/%s.integrons" % (idir, acc, acc, acc)
        if os.path.exists(p):
            n_integron_genomes += 1
            for line in open(p):
                if line.startswith("#") or line.startswith("ID_integron"):
                    continue
                f = line.rstrip("\n").split("\t")
                # ID_integron ID_replicon element pos_beg pos_end strand evalue type_elt annotation model type default distance_2attC considered_topology
                INT[(acc, f[1])].append((int(f[3]), int(f[4]), f[0], f[10], ""))
# 只把『有整合酶』的算整合子(complete = intI + attC; In0 = intI 无 attC); CALIN = 只有 attC 簇、无整合酶, 在本属染色体上成串出现(全是通用 attC 模型命中),
# 不当整合子用, 单独计数写进摘要。
n_calin = sum(1 for k in INT for x in INT[k] if x[3] == "CALIN")
for k in list(INT):
    INT[k] = [x for x in INT[k] if x[3] in ("complete", "In0")]
for k in list(INT):
    # 同一整合子的各元件(intI + attC)合成一个跨度: 用环形最短覆盖弧(跨原点的结构不能取 min/max, 否则会误成整条复制子)
    byid = collections.defaultdict(list)
    for (a_, b_, ident, typ, _x) in INT[k]:
        byid[ident].append((a_, b_))
        tp = typ
    L_ = rep[k][0]
    out = []
    for ident, v in byid.items():
        for (s_, e_) in circular_span(v, L_):
            out.append((s_, e_, ident, [x[3] for x in INT[k] if x[2] == ident][0], ""))
    INT[k] = out

rows = []
for r in amr:
    acc, ctg = r["Name"], r["Contig id"]
    a, b = sorted((int(r["Start"]), int(r["Stop"])))
    L, loc = rep[(acc, ctg)]
    circ = True
    ov = [x for x in oxa_by.get((acc, ctg), []) if min(b, x[1]) - max(a, x[0]) + 1 >= 0.5 * (b - a + 1)]
    if ov:
        grp = "class D (intrinsic lineage)" if ov[0][2] in MAIN else "class D (acquired-type)"
    elif r["Element symbol"].startswith("qnrA"):
        grp = "qnrA"
    else:
        grp = "other AMR"
    el = ELEM.get((acc, ctg), [])
    pv = PROV.get((acc, ctg), [])
    isl = IS.get((acc, ctg), [])
    inn = INT.get((acc, ctg), [])
    in_el = [x for x in el if circ_gap(a, b, x[0], x[1], L, circ) == 0]
    in_pv = [x for x in pv if circ_gap(a, b, x[0], x[1], L, circ) == 0]
    in_in = [x for x in inn if circ_gap(a, b, x[0], x[1], L, circ) == 0]
    ge, de = nearest(el, a, b, L, circ)
    gi_, di = nearest(isl, a, b, L, circ)
    gn, dn = nearest(inn, a, b, L, circ)
    rows.append(dict(accession=acc, species=r["Name"] and "", contig=ctg, location=loc, replicon_bp=L, start=a, stop=b, symbol=r["Element symbol"], drug_class=r["Class"], group=grp,
                     in_element=";".join(sorted({x[2] for x in in_el})), in_element_type=";".join(sorted({x[3] for x in in_el})),
                     in_provirus=int(bool(in_pv)), in_integron=int(bool(in_in)), integron_type=";".join(sorted({x[3] for x in in_in})),
                     dist_element=ge if ge is not None else "", dist_is=gi_ if gi_ is not None else "", nearest_is_family=di[1] if di else "",
                     dist_integron=gn if gn is not None else "", relpos="%.4f" % (((a + b) / 2.0) / L),
                     has_geNomad=int(acc not in no_geno), has_isescan=int(acc not in no_is)))
# 物种
sp = {r["accession"]: r["ani_species"] for r in tsv(G + "/backbone/cohort_qc.tsv")}
for x in rows:
    x["species"] = sp[x["accession"]]


def klass(x):
    """互不覆盖的单一类别, 优先级: 整合子 > ICE/IME > 前噬菌体 > IS 1 kb 内 > 其余(质粒与染色体分开)"""
    if x["in_integron"]:
        return "integron"
    if x["in_element"]:
        return "ICE/IME/dCONJ"
    if x["in_provirus"]:
        return "provirus"
    if x["dist_is"] != "" and int(x["dist_is"]) <= 1000:
        return "IS within 1 kb"
    return "none"


for x in rows:
    x["context_class"] = klass(x)
cols = list(rows[0].keys())
with open(OUT + "/arg_context.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for x in rows:
        fh.write("\t".join(str(x[c]) for c in cols) + "\n")

# ───── 阳性对照: ICE 货舱 34 行必须被判在元件内 ─────
cargo = tsv(G + "/ice/elements_cargo.tsv")
key = {(x["accession"], x["start"], x["stop"], x["symbol"]): x for x in rows}
miss = []
for c in cargo:
    k = (c["accession"], int(c["start"]), int(c["stop"]), c["amr_symbol"])
    if k not in key:
        # 坐标顺序可能反过来
        k2 = (c["accession"], min(int(c["start"]), int(c["stop"])), max(int(c["start"]), int(c["stop"])), c["amr_symbol"])
        if k2 not in key:
            miss.append(("not_found",) + k)
            continue
        k = k2
    if not key[k]["in_element"]:
        miss.append(("not_in_element",) + k)
print("阳性对照: 货舱表 %d 行, 未被判在元件内/找不到: %d" % (len(cargo), len(miss)), miss[:6])

# ───── 零模型 ─────
tests = [("ICE/IME/dCONJ", ELEM, "element", 0), ("provirus", PROV, "provirus", 0), ("IS within 1 kb", IS, "is", 1000), ("IS within 5 kb", IS, "is", 5000), ("integron", INT, "integron", 0)]
null_rows = []
for grp in ("class D (intrinsic lineage)", "class D (acquired-type)", "qnrA", "other AMR"):
    for loc in ("chromosome", "plasmid"):
        sel = [x for x in rows if x["group"] == grp and x["location"] == loc]
        if not sel:
            continue
        for name, store, kind, d in tests:
            if kind == "integron" and not done:
                continue
            ps, obs, n = [], 0, 0
            for x in sel:
                if kind == "provirus" and not x["has_geNomad"] or kind == "is" and not x["has_isescan"]:
                    continue
                ivs = store.get((x["accession"], x["contig"]), [])
                p = cover_fraction(ivs, x["replicon_bp"], int(x["stop"]) - int(x["start"]) + 1, d, True) if ivs else 0.0
                ps.append(p)
                n += 1
                if kind == "element":
                    hit = bool(x["in_element"])
                elif kind == "provirus":
                    hit = bool(x["in_provirus"])
                elif kind == "integron":
                    hit = bool(x["in_integron"])
                else:
                    hit = x["dist_is"] != "" and int(x["dist_is"]) <= d
                obs += int(hit)
            dist = poisson_binomial(ps)
            cdf = np.cumsum(dist)
            q_lo, q_hi = int(np.searchsorted(cdf, 0.025)), int(np.searchsorted(cdf, 0.975))
            null_rows.append(dict(group=grp, location=loc, test=name, n_genes=n, observed=obs, expected=float(sum(ps)), null_lo=q_lo, null_hi=q_hi, p_ge=float(dist[obs:].sum()), p_le=float(dist[:obs + 1].sum())))
with open(OUT + "/arg_null_expect.tsv", "w") as fh:
    c2 = ["group", "location", "test", "n_genes", "observed", "expected", "null_lo", "null_hi", "p_ge", "p_le"]
    fh.write("\t".join(c2) + "\n")
    for r in null_rows:
        fh.write("\t".join(("%.6g" % r[c]) if isinstance(r[c], float) else str(r[c]) for c in c2) + "\n")

tab = collections.Counter((x["group"], x["location"], x["context_class"]) for x in rows)
summ = dict(n_amr_cds=len(rows), n_genomes=len({x["accession"] for x in rows}), integron_done=done, n_integron_genomes=n_integron_genomes, n_calin_rows_ignored=n_calin, integrons_complete_or_In0=sum(len(v) for v in INT.values()),
            by_group_location={"%s|%s" % k: v for k, v in sorted(collections.Counter((x["group"], x["location"]) for x in rows).items())},
            by_class={"%s|%s|%s" % k: v for k, v in sorted(tab.items())}, positive_control_missing=miss, n_cargo_rows=len(cargo), no_geNomad=no_geno, no_isescan=no_is)
json.dump(summ, open(OUT + "/arg_summary.json", "w"), ensure_ascii=False, indent=1)
print("== 分组 × 复制子 × 元件类别 ==")
for g in ("class D (intrinsic lineage)", "class D (acquired-type)", "qnrA", "other AMR"):
    for loc in ("chromosome", "plasmid"):
        c = {k[2]: v for k, v in tab.items() if k[0] == g and k[1] == loc}
        if c:
            print("  %-28s %-10s n=%3d  %s" % (g, loc, sum(c.values()), dict(sorted(c.items()))))
print("== 零模型 ==")
for r in null_rows:
    print("%-28s %-10s %-15s n=%3d obs=%3d exp=%6.2f  P(>=obs)=%.3g  P(<=obs)=%.3g" % (r["group"], r["location"], r["test"], r["n_genes"], r["observed"], r["expected"], r["p_ge"], r["p_le"]))
