#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT : 03_results/f4ctx/arg_context.tsv(515 个耐药 CDS) · amr/amrfinder_all.tsv(STRESS 行: qacEdelta1 · mer 等, 只用来标注岛内成分) · annot/<acc>/<acc>.gff3(Bakta, 完整基因组)
        gi/isescan/<acc>/fna/<acc>.fna.tsv · 03_results/f4ctx/integron/<acc>/Results_Integron_Finder_<acc>/<acc>.integrons · v10 evidence/mobile/bounded_regions_99.tsv
OUTPUT: 03_results/f4ctx/islands/{islands.tsv, sv_rows.tsv, sv_genes.tsv, sv_links.tsv, stats.json}

获得性耐药基因(非 OXA 谱系、非 qnrA)按位置成『耐药岛』(同一复制子上相邻 <= 10 kb 的耐药 CDS 并成一个岛), 每个岛取 ±3 kb 窗口, 窗口内有名成分按位置排成的串 =
结构类型(SV): 耐药基因名 · IS 家族(ISEScan) · 整合酶 intI(IntegronFinder) · Bakta 转座酶/整合酶产物; 骨架/假想蛋白不进定义; 朝向统一(多数耐药基因在 '+' 链)。
序列相似度只用来画同源带。
"""
import collections, csv, gzip, json, os, re, subprocess, sys
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = V + "/03_results/f4ctx/islands"
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, V + "/05_scripts")
from ctxlib import tsv, load_replicons, load_elements, circ_gap, split_wrap   # noqa: E402
from vstyle import drug_group   # noqa: E402
BLASTN = "${CONDA_PREFIX:-/opt/conda}/bin/blastn"
GAP, FLANK = 10000, 3000

arg = tsv(V + "/03_results/f4ctx/arg_context.tsv")
oth = [a for a in arg if a["group"] == "other AMR"]
accs = sorted({a["accession"] for a in oth})
rep = load_replicons(accs)
ELEM = load_elements()
strs = collections.defaultdict(list)           # STRESS 行(消毒剂/金属): 岛内成分标注
for r in tsv(G + "/amr/amrfinder_all.tsv"):
    if r["Name"] in set(accs) and r["Type"] == "STRESS":
        strs[(r["Name"], r["Contig id"])].append(dict(start=min(int(r["Start"]), int(r["Stop"])), stop=max(int(r["Start"]), int(r["Stop"])), strand=r["Strand"], symbol=r["Element symbol"], cls="STRESS"))
MGE = re.compile(r"transposase|integrase|recombinase|resolvase|\bIS\d+\b|insertion sequence|\bISS\w+|\bTn\d+|invertase", re.I)
XER = re.compile(r"\bXer[CD]\b|tyrosine recombinase Xer", re.I)


def gff_feats(acc):
    out = collections.defaultdict(list)
    for line in open("%s/annot/%s/%s.gff3" % (G, acc, acc)):
        if line.startswith("#") or line.startswith(">"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] not in ("CDS", "tRNA", "ncRNA", "tmRNA"):
            continue
        at = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        out[f[0]].append(dict(start=int(f[3]), end=int(f[4]), strand=f[6], typ=f[2], gene=at.get("gene", ""), prod=at.get("product", "")))
    return out


def seq_of(acc):
    d, nm, buf = {}, None, []
    for line in open("%s/annot/%s/%s.fna" % (G, acc, acc)):
        if line.startswith(">"):
            if nm:
                d[nm] = "".join(buf)
            nm, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if nm:
        d[nm] = "".join(buf)
    return d


INT = collections.defaultdict(list)
for acc in accs:
    p = "%s/03_results/f4ctx/integron/%s/Results_Integron_Finder_%s/%s.integrons" % (V, acc, acc, acc)
    if os.path.exists(p):
        for line in open(p):
            if line.startswith("#") or line.startswith("ID_integron"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[10] in ("complete", "In0") and f[7] == "protein" and f[8] == "intI":
                INT[(acc, f[1])].append((int(f[3]), int(f[4]), f[5]))
ISE = collections.defaultdict(list)
for acc in accs:
    p = "%s/gi/isescan/%s/fna/%s.fna.tsv" % (G, acc, acc)
    if os.path.exists(p):
        for r in tsv(p):
            a, b = sorted((int(r["isBegin"]), int(r["isEnd"])))
            ISE[(acc, r["seqID"])].append((a, b, r["family"]))

islands = []
by_rep = collections.defaultdict(list)
for a in oth:
    by_rep[(a["accession"], a["contig"])].append(a)
for (acc, ctg), lst in by_rep.items():
    lst = sorted(lst, key=lambda a: int(a["start"]))
    cur = [lst[0]]
    for a in lst[1:]:
        if int(a["start"]) - int(cur[-1]["stop"]) <= GAP:
            cur.append(a)
        else:
            islands.append((acc, ctg, cur))
            cur = [a]
    islands.append((acc, ctg, cur))
gff = {acc: gff_feats(acc) for acc in accs}
rows = []
for k, (acc, ctg, lst) in enumerate(islands):
    L, loc = rep[(acc, ctg)]
    lo = max(1, int(lst[0]["start"]) - FLANK)
    hi = min(L, int(lst[-1]["stop"]) + FLANK)
    comp = []
    for a in lst:
        comp.append((int(a["start"]), int(a["stop"]), "ARG:" + a["symbol"], a["drug_class"]))
    for s_ in strs.get((acc, ctg), []):
        if lo <= s_["start"] <= hi:
            comp.append((s_["start"], s_["stop"], "STRESS:" + s_["symbol"], "STRESS"))
    for (a, b, fam) in ISE.get((acc, ctg), []):
        if b >= lo and a <= hi:
            comp.append((a, b, "IS:" + fam, "IS"))
    for (a, b, st) in INT.get((acc, ctg), []):
        if b >= lo and a <= hi:
            comp.append((a, b, "intI", "intI"))
    comp.sort()
    # 多数耐药基因在 '-' 链则整岛翻转(只改顺序与方向, 不改成分)
    nminus = sum(1 for a in lst if a.get("strand", "+") == "-")
    names = [c[2] for c in comp]
    flip = False
    sig = " ".join(names)
    rev = " ".join(reversed(names))
    if rev < sig:                                     # 以字典序较小者为规范方向, 保证同一结构只有一个签名
        flip = True
        sig = rev
    rows.append(dict(island=k, accession=acc, replicon=ctg, location=loc, start=lo, end=hi, n_arg=len(lst), genes=";".join(a["symbol"] for a in lst), signature=sig, flip=int(flip),
                     n_is=sum(1 for c in comp if c[2].startswith("IS:")), has_intI=int(any(c[2] == "intI" for c in comp)), species=lst[0]["species"],
                     in_element=int(any(a["in_element"] for a in lst))))
cols = list(rows[0].keys())
with open(OUT + "/islands.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")
sv = collections.defaultdict(list)
for r in rows:
    sv[r["signature"]].append(r)
svl = sorted(sv.items(), key=lambda kv: -len(kv[1]))
print("islands:", len(rows), "SV 类型:", len(svl), " 覆盖 ARG CDS:", sum(r["n_arg"] for r in rows))
print("by location:", collections.Counter(r["location"] for r in rows))
for sg, rs in svl[:14]:
    sp_ = dict(collections.Counter(r["species"].replace("Shewanella ", "S. ") for r in rs).most_common(3))
    print("%3d  %-9s %s | %s" % (len(rs), "/".join(sorted({r["location"][:3] for r in rs})), sg[:110], sp_))
n2 = [(sg, len(rs)) for sg, rs in svl if len(rs) >= 2]
print("签名出现 >=2 次的结构类型:", len(n2), " 涵盖的岛:", sum(n for _, n in n2), "/", len(rows))
json.dump(dict(n_islands=len(rows), n_sv=len(svl), top=[(sg, len(rs)) for sg, rs in svl[:30]]), open(OUT + "/stats.json", "w"), ensure_ascii=False, indent=1)
