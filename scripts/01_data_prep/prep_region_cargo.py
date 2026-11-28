#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT : v10 evidence/mobile/bounded_regions_99.tsv(99 个有边界的接合/可动员区域) · 03_results/f4ctx/arg_context.tsv(515 个耐药 CDS, 已判元件类别) · gi/isescan(全基因组 IS)
        03_results/f4ctx/integron(IntegronFinder, 仅 complete / In0) · v12 03_results/f4/atlas_rows.tsv(区域顺序与系统类型, 沿用 v11)
OUTPUT: 03_results/f5ctx/{region_cargo.tsv, region_cargo_stats.json}

问题: 99 个接合/可动员区域(ICE · IME · 退化元件 · 质粒上的接合区)里, 哪些带耐药基因, 带什么? 单元 = 区域。
逐区域: 区域内耐药 CDS 数(按药物类别), 区域内 IS 数(ISEScan, 与区域重叠者), 整合酶数(区域表自带 n_integrase), 区域内整合子(IntegronFinder complete/In0)。
注意: 区域是『系统核心 + 整合酶扩边』的操作性边界(下界), 货舱可能延伸到边界外; 只数落在边界内的。
"""
import collections, csv, json, os, sys
G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = V + "/03_results/f5ctx"
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, V + "/05_scripts")
from ctxlib import tsv, load_proviruses_is, circ_gap, split_wrap, load_replicons, circular_span   # noqa: E402
from vstyle import drug_group   # noqa: E402
reg = tsv(G + "/GigaScience_revision_v10_20260930/evidence/mobile/bounded_regions_99.tsv")
atlas = tsv(V + "/03_results/f4/atlas_rows.tsv")
arg = tsv(V + "/03_results/f4ctx/arg_context.tsv")
accs = sorted({r["accession"] for r in reg})
PROV, IS, ng, ni = load_proviruses_is(accs)
rep = load_replicons(accs)
INT = collections.defaultdict(list)
idir = V + "/03_results/f4ctx/integron"
for acc in accs:
    p = "%s/%s/Results_Integron_Finder_%s/%s.integrons" % (idir, acc, acc, acc)
    if os.path.exists(p):
        byid = collections.defaultdict(list)
        for line in open(p):
            if line.startswith("#") or line.startswith("ID_integron"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[10] in ("complete", "In0"):
                byid[(f[1], f[0])].append((int(f[3]), int(f[4])))
        for (rp, ident), v in byid.items():
            for pc in circular_span(v, rep[(acc, rp)][0]):
                INT[(acc, rp)].append(pc)
rows = []
byamr = collections.defaultdict(list)
for a in arg:
    byamr[(a["accession"], a["contig"])].append(a)
aid = {r["element"]: r for r in atlas}
assert len(aid) == 99, len(aid)
for r in reg:
    L = int(r["replicon_bp"])
    ivs = split_wrap(int(r["bound_start"]), int(r["bound_stop"]), L)
    def inside(a, b):
        return any(circ_gap(a, b, s, e, L, True) == 0 for s, e in ivs)
    acc, ctg = r["accession"], r["replicon"]
    args = [a for a in byamr.get((acc, ctg), []) if inside(int(a["start"]), int(a["stop"]))]
    iss = [x for x in IS.get((acc, ctg), []) if inside(x[0], x[1])]
    ints = [x for x in INT.get((acc, ctg), []) if inside(x[0], x[1])]
    dg = collections.Counter(drug_group(a["drug_class"]) for a in args)
    rows.append(dict(element=r["element"], accession=acc, replicon=ctg, model=r["model"], type=r["type"], location=r["location"], species=r["species"], bound_bp=int(r["bound_bp"]), n_integrase=int(r["n_integrase"]),
                     n_arg=len(args), n_arg_acquired=sum(1 for a in args if a["group"] == "other AMR"), n_arg_classD_intrinsic=sum(1 for a in args if a["group"] == "class D (intrinsic lineage)"),
                     n_arg_qnrA=sum(1 for a in args if a["group"] == "qnrA"), n_is=len(iss), n_integron=len(ints), has_isescan=int(acc not in ni),
                     drugs=";".join("%s:%d" % kv for kv in sorted(dg.items())), symbols=";".join(sorted({a["symbol"] for a in args}))))
cols = list(rows[0].keys())
with open(OUT + "/region_cargo.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for x in rows:
        fh.write("\t".join(str(x[c]) for c in cols) + "\n")
by_loc = collections.defaultdict(lambda: collections.Counter())
for x in rows:
    by_loc[x["location"]]["regions"] += 1
    by_loc[x["location"]]["with_arg"] += int(x["n_arg"] > 0)
    by_loc[x["location"]]["arg_cds"] += x["n_arg"]
    by_loc[x["location"]]["with_integron"] += int(x["n_integron"] > 0)
    by_loc[x["location"]]["with_is"] += int(x["n_is"] > 0)
st = dict(n_regions=len(rows), by_location={k: dict(v) for k, v in by_loc.items()},
          classD_intrinsic_inside_regions=sum(x["n_arg_classD_intrinsic"] for x in rows), qnrA_inside_regions=sum(x["n_arg_qnrA"] for x in rows),
          acquired_inside_regions=sum(x["n_arg_acquired"] for x in rows),
          with_arg=[(x["element"][-34:], x["location"], x["model"], x["n_arg"], x["symbols"]) for x in rows if x["n_arg"] > 0], no_isescan=ni)
json.dump(st, open(OUT + "/region_cargo_stats.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps({k: v for k, v in st.items() if k != "with_arg"}, ensure_ascii=False))
for w in st["with_arg"]: print(w)
