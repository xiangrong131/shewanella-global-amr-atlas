#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT : 03_results/f3locus/sv/{sv_rows, sv_genes, sv_windows, occupancy}.tsv · f3locus/windows/{ids.fna, window_map.tsv, windows.tsv, bakta/win.tsv} · f3locus/states.tsv
        03_results/f3ctx/ref_tn1999/{clinical_windows.fna, clinical_meta.tsv, bakta/clin.tsv, isescan/clinical_windows.fna.tsv}(PLSDB 临床 blaOXA-48 质粒窗口)
        03_results/f3ctx/{hits_context, gc_context}.tsv · 03_results/f4ctx/is_ecdf.tsv
OUTPUT: 03_results/f3fig/{rows, genes, links, occupancy, ecdf, gc, stats}.tsv|json  —— 图 3 直接读这些表

图 3 的行(显示顺序): OXA-55-like 行 · OXA-548-like 行 · OXA-900-like 行 · OXA-48-like 行(紧邻临床质粒, 同源带才有意义) · 临床 blaOXA-48 质粒 3 条(PLSDB) · 非 OXA 等位(黏附素簇 · 空位点 · 其它)。
坐标: 以 D 类酶基因起点为 0(非 OXA 行以 pcp 内侧端点 + 全体 OXA 行 pcp→OXA 的平均偏移对齐)。
同源带: 相邻显示行两两 blastn(>=200 bp, >=65% 一致)。
"""
import collections, csv, json, os, re, subprocess, sys
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
L = V + "/03_results/f3locus"
S = L + "/sv"
W = L + "/windows"
C = V + "/03_results/f3ctx"
R = C + "/ref_tn1999"
OUT = V + "/03_results/f3fig"
os.makedirs(OUT, exist_ok=True)
BLASTN = "${CONDA_PREFIX:-/opt/conda}/bin/blastn"


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


sv_rows = {r["sv_id"]: r for r in tsv(S + "/sv_rows.tsv")}
sv_genes = collections.defaultdict(list)
for g in tsv(S + "/sv_genes.tsv"):
    sv_genes[g["sv_id"]].append(g)
wmap = {b: a for a, b in [l.rstrip("\n").split("\t") for l in open(W + "/window_map.tsv")][1:]}
seqs, cur = {}, None
for line in open(W + "/ids.fna"):
    if line.startswith(">"):
        cur = line[1:].strip()
        seqs[cur] = []
    else:
        seqs[cur].append(line.strip())
# v23: 代表窗口向下游延长(prep_f3_ext.py + run_bakta_f3ext.sh): 接缝(调控因子外端)左侧用原注释, 右侧用延长窗口的 Bakta 注释; 窗口序列也换成延长的(同源带要能画到下游)
EXTD = L + "/ext"
ext_genes = collections.defaultdict(list)
for g_ in tsv(EXTD + "/ext_genes.tsv"):
    ext_genes[g_["sv_id"]].append(g_)
for sid_, gs_ in ext_genes.items():
    sv_genes[sid_] = gs_
ext_seq, cur_ = {}, None
for line in open(EXTD + "/ext_windows.fna"):
    if line.startswith(">"):
        cur_ = line[1:].strip()
        ext_seq[cur_] = []
    else:
        ext_seq[cur_].append(line.strip())
ext_seq = {k: "".join(v) for k, v in ext_seq.items()}
assert set(ext_seq) == set(ext_genes), "延长窗口与延长注释的行不是同一批"
ORDER_SV = ["SV01", "SV02", "SV05", "SV06", "SV07", "SV08", "SV03", "SV04"]
ORDER_CL = ["NC_019154.1", "NZ_CP045282.1", "NZ_AP019556.1"]
ORDER_NO = ["SV10", "SV09", "SV11", "SV12", "SV13"]
NAME_CL = {"NC_019154.1": "pOXA-48 (IncL)", "NZ_CP045282.1": "pLAU-OXA48", "NZ_AP019556.1": "pMTY-OXA48"}
LIN_NAME = {"OXA-55-like": "OXA-55-like", "OXA-548-like": "OXA-548-like", "OXA-900-like": "OXA-900-like", "OXA-48-like": "OXA-48-like"}


def row_label(r):
    a, lin, mge = r["allele"], r["lineage"], r["mge"]
    if a == "OXA":
        base = lin
        if mge != "-":
            base += " + IS" if "ISShes" in mge or "IS" in mge else " + transposase"
        return base
    return {"adhesin": "Adhesin cluster", "empty": "Empty site", "other": "Other insertion", "OXA+adhesin": "OXA + adhesin"}[a] + (" + IS" if mge != "-" else "")


rows, genes, rep_seqs = [], [], {}
BLOCK = {}
# ── Shewanella 行 ──
offs = []
for sid in ORDER_SV + ORDER_NO:
    gs = sv_genes[sid]
    ox = [g for g in gs if g["cls"] == "OXA"]
    if ox and sv_rows[sid]["allele"] in ("OXA",):
        offs.append(int(ox[0]["start"]))
OFF = float(np.median(offs))                     # pcp 内侧端点 → OXA 起点的典型距离(bp)
for sid in ORDER_SV + ORDER_NO:
    r = sv_rows[sid]
    gs = sv_genes[sid]
    ox = [g for g in gs if g["cls"] == "OXA"]
    shift = int(ox[0]["start"]) if (ox and r["allele"] == "OXA") else OFF
    rows.append(dict(row_id=sid, kind="shewanella", label=row_label(r), allele=r["allele"], lineage=r["lineage"], n_genomes=int(r["n_genomes"]), n_projects=int(r["n_projects"]), n_species=int(r["n_species"]),
                     shift=shift, block="OXA allele" if sid in ORDER_SV else "Other alleles", rep=r["rep_accession"], species=r["rep_species"], mge=r["mge"]))
    for g in gs:
        genes.append(dict(row_id=sid, start=int(g["start"]) - shift, end=int(g["end"]) - shift, strand=g["strand"], label=g["label"], cls=g["cls"], product=g["product"], typ=g["typ"]))
    rep_seqs[sid] = ext_seq[sid] if sid in ext_seq else "".join(seqs[wmap[r["rep_window"]]])
    assert (not sid in ext_seq) or ext_seq[sid].startswith("".join(seqs[wmap[r["rep_window"]]])[:500]), "%s: 延长窗口的左端与原窗口不同" % sid
    # 序列坐标原点: 代表窗口里 pcp 内侧端点(sv_genes 以它为 0) → 窗口位置 = x0; 需要它来换同源带坐标
# ── 临床行 ──
meta = {m["accession"]: m for m in tsv(R + "/clinical_meta.tsv")}
cl_seq = {}
cur = None
for line in open(R + "/clinical_windows.fna"):
    if line.startswith(">"):
        cur = line[1:].strip().split("|")[0]
        cl_seq[cur] = []
    else:
        cl_seq[cur].append(line.strip())
cl_feats = collections.defaultdict(list)
cname = [l[1:].strip().split("|")[0] for l in open(R + "/clinical_windows.fna") if l.startswith(">")]
cmap = {"contig_%d" % (i + 1): n for i, n in enumerate(cname)}          # Bakta 把含 '|' 的头改成 contig_N(按文件顺序)
for line in open(R + "/bakta/clin.tsv"):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 8:
        continue
    cl_feats[cmap[f[0]]].append(dict(st=int(f[2]), en=int(f[3]), strand=f[4], typ=f[1], gene=f[6], prod=f[7]))
isw = collections.defaultdict(list)
for r in tsv(R + "/isescan/clinical_windows.fna.tsv"):
    a, b = sorted((int(r["isBegin"]), int(r["isEnd"])))
    isw[r["seqID"].split("|")[0]].append((a, b, r["family"], r["cluster"]))
MGE = re.compile(r"transposase|integrase|recombinase|resolvase|\bIS\d+\b|insertion sequence|\bISS\w+|\bTn\d+|invertase", re.I)
for acc in ORDER_CL:
    seq = "".join(cl_seq[acc])
    fs = cl_feats[acc]
    oxa = [f for f in fs if f["typ"] == "cds" and "beta-lactamase" in f["prod"] and "OXA" in f["prod"]]
    assert oxa, "临床窗口 %s 里没有 OXA CDS" % acc
    x0 = oxa[0]["st"]
    rows.append(dict(row_id=acc, kind="clinical", label=NAME_CL[acc], allele="OXA", lineage="clinical", n_genomes=0, n_projects=0, n_species=0, shift=x0, block="Clinical plasmids", rep=acc, species="Enterobacterales", mge=""))
    for f in fs:
        cls = "OXA" if f is oxa[0] else ("MGE" if (f["typ"] == "cds" and MGE.search(f["prod"])) else "other")
        genes.append(dict(row_id=acc, start=f["st"] - x0, end=f["en"] - x0, strand=f["strand"], label=("OXA" if cls == "OXA" else (re.sub(r"^IS\d+ family ", "", f["prod"])[:30] if cls == "MGE" else "")), cls=cls,
                          product=f["prod"][:70], typ=f["typ"]))
    for a, b, fam, cl in isw.get(acc, []):
        genes.append(dict(row_id=acc, start=a - x0, end=b - x0, strand="+", label=fam, cls="IS", product="ISEScan %s %s" % (fam, cl), typ="IS"))
    rep_seqs[acc] = seq
    # 窗口坐标 x0: 用于同源带换算
    rows[-1]["x0"] = x0
for r in rows:
    if r["kind"] == "shewanella":
        r["x0"] = None
# Shewanella 行: 同源带坐标原点 = 代表窗口里 pcp 内侧端点 + shift 之后的 0; sv_genes 的坐标已是「相对 pcp 内侧端点」, 窗口位置 = coord + pcp_end
# 需要代表窗口的 pcp_end(窗口坐标). 这里从 sv_genes 里 label == pcp 的基因反推: 窗口位置 = (相对坐标) + pcp_end, pcp_end = - (pcp 基因 end 的相对坐标) ... 直接重新从 states/windows 算:
st = {s["accession"]: s for s in tsv(L + "/states.tsv")}
wm = {m["window"]: m for m in tsv(W + "/windows.tsv")}
for r in rows:
    if r["kind"] != "shewanella":
        continue
    w = [x for x in tsv(S + "/sv_rows.tsv") if x["sv_id"] == r["row_id"]][0]["rep_window"]
    m, s = wm[w], st[wm[w]["accession"]]
    a2, b2, orient = int(m["lo"]), int(m["hi"]), m["orient"]
    tow = (lambda p: p - a2 + 1) if orient == "+" else (lambda p: b2 - p + 1)
    pcp_end = max(tow(int(s["pcp_lo"])), tow(int(s["pcp_hi"])))
    r["x0"] = pcp_end + r["shift"]               # 窗口位置 = 显示坐标 + x0

# ── 相邻显示行同源带 ──
display = [r["row_id"] for r in rows if r["block"] in ("OXA allele", "Clinical plasmids")] + [r["row_id"] for r in rows if r["block"] == "Other alleles"]
# 先 OXA allele, 再 Clinical, 再 Other(与 rows 列表一致): 重排 rows 为 display 顺序
byid = {r["row_id"]: r for r in rows}
rows = [byid[i] for i in display]
# 同源带只在『箭头画到的范围』内找: 窗口序列比最后一个被注释的 CDS 长(被窗口切断的大基因 Bakta 不报, 如 4 kb 的 AccADCB), 不裁的话带会越过行尾
span = {}
for r in rows:
    gs_ = [g for g in genes if g["row_id"] == r["row_id"] and g["typ"] in ("cds", "IS")]
    lo = int(min(g["start"] for g in gs_)) + int(r["x0"])
    hi = int(max(g["end"] for g in gs_)) + int(r["x0"])
    lo, hi = max(lo, 1), min(hi, len(rep_seqs[r["row_id"]]))
    span[r["row_id"]] = (lo, hi)
links = []
for i in range(len(rows) - 1):
    a, b = rows[i], rows[i + 1]
    if a["block"] != b["block"] and not (a["block"] == "OXA allele" and b["block"] == "Clinical plasmids"):
        continue                                   # 非 OXA 块与前面的块之间不画带
    if a["block"] == "Clinical plasmids" and b["block"] == "Clinical plasmids":
        continue                                   # 临床质粒之间的骨架相似不是本图的问题, 不画
    qf, sf = OUT + "/_q.fna", OUT + "/_s.fna"
    for rid, fn in ((a["row_id"], qf), (b["row_id"], sf)):
        lo_, hi_ = span[rid]
        with open(fn, "w") as fh:
            fh.write(">%s\n%s\n" % (rid, rep_seqs[rid][lo_ - 1:hi_]))
    out = subprocess.run([BLASTN, "-query", qf, "-subject", sf, "-evalue", "1e-5", "-outfmt", "6 qstart qend sstart send pident length", "-max_hsps", "50"], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                         text=True).stdout
    for line in out.strip().split("\n"):
        if not line:
            continue
        qs, qe, ss, se, pid, ln = line.split("\t")
        pid, ln = float(pid), int(ln)
        if ln >= 200 and pid >= 65:
            oa, ob = span[a["row_id"]][0] - 1, span[b["row_id"]][0] - 1     # 裁剪后坐标 → 窗口坐标
            if b["block"] == "Clinical plasmids" and (ln > 2500 or abs(int(qs) + oa - a["x0"]) > 4000):
                continue                           # 临床行只画 OXA 单元附近的同源带, 不画质粒骨架(窗口里 Shewanella 一侧的侧翼与其不同源)
            links.append(dict(row_a=a["row_id"], row_b=b["row_id"], a0=int(qs) + oa - a["x0"], a1=int(qe) + oa - a["x0"], b0=int(ss) + ob - b["x0"], b1=int(se) + ob - b["x0"], pid=pid, length=ln))
for fn in (OUT + "/_q.fna", OUT + "/_s.fna"):
    if os.path.exists(fn):
        os.remove(fn)

# ── 占据矩阵、GC、ECDF 直接复制/整理 ──
occ = tsv(S + "/occupancy.tsv")
gc = tsv(C + "/gc_context.tsv")
hits = {h["seq_id"]: h for h in tsv(C + "/hits_context.tsv")}
ecdf = tsv(V + "/03_results/f4ctx/is_ecdf.tsv")
# OXA-48-like 单独(独立审阅: 关键问题是 OXA-48 样基因, 不是合并的 D 类酶): 只画观测的 ECDF, 零模型带见 Class D 合并组; 分母 = 有 ISEScan 结果的命中
h48 = [h for h in tsv(C + "/hits_context.tsv") if h["lineage"] == "OXA-48-like" and h["has_isescan"] == "1"]
d48 = [int(h["dist_is"]) for h in h48 if h["dist_is"] != ""]
for d_ in sorted({float(e["d_kb"]) for e in ecdf if e["group"] == "Class D intrinsic"}):
    ecdf.append(dict(group="OXA-48-like intrinsic", d_kb="%.4f" % d_, observed="%.5f" % (sum(1 for x in d48 if x <= d_ * 1000.0) / float(len(h48))), null_lo="", null_hi="", null_mean="", n=len(h48)))
# 临床 blaOXA-48 质粒窗口(普查, prep_clinical_census.py): 到最近 IS 的距离的 ECDF; 窗口半宽 5 kb, 再远的是删失, 所以只画到 5 kb
cen = tsv(R + "/census/census_hits.tsv")
gaps = []
for r_ in cen:
    g_ = [int(r_[s_ + "_gap"]) for s_ in ("left", "right") if r_[s_ + "_gap"] != ""]
    gaps.append(0 if r_["overlap_is"] else (min(g_) if g_ else None))
for d_ in sorted({float(e["d_kb"]) for e in ecdf if e["group"] == "Class D intrinsic" and float(e["d_kb"]) <= 5.0}):
    ecdf.append(dict(group="Clinical blaOXA-48", d_kb="%.4f" % d_, observed="%.5f" % (sum(1 for g_ in gaps if g_ is not None and g_ <= d_ * 1000.0) / float(len(cen))), null_lo="", null_hi="", null_mean="", n=len(cen)))


# 核心基因对照(独立审阅 #5: 「随机放置」的对照里有大量附属 DNA, 座位本来就在保守的核心区): 看家基因锚点(ctxlib.HK_RE)到最近 IS 的距离, 同一网格, 只画观测
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ctxlib
core_d = []
for acc_ in [l.strip() for l in open(G + "/ice/complete.txt") if l.strip()]:
    ip_ = "%s/gi/isescan/%s/fna/%s.fna.tsv" % (G, acc_, acc_)
    if not os.path.exists(ip_) or not ctxlib.has_annot(acc_):
        continue
    reps_ = {}
    for l_ in open("%s/ice/replicon/%s.tsv" % (G, acc_)):
        f_ = l_.rstrip("\n").split("\t")
        reps_[f_[0]] = (int(f_[1]), f_[2] != "linear")
    iss_ = collections.defaultdict(list)
    for r_ in tsv(ip_):
        a_, b_ = sorted((int(r_["isBegin"]), int(r_["isEnd"])))
        iss_[r_["seqID"]].append((a_, b_, "", "", ""))
    for ctg_, cs_, ce_ in ctxlib.load_core_anchors(acc_):
        L_, circ_ = reps_[ctg_]
        g_, _w = ctxlib.nearest(iss_.get(ctg_, []), cs_, ce_, L_, circ_)
        core_d.append(g_ if g_ is not None else 10 ** 12)
for d_ in sorted({float(e["d_kb"]) for e in ecdf if e["group"] == "Class D intrinsic"}):
    ecdf.append(dict(group="Core genes", d_kb="%.4f" % d_, observed="%.5f" % (sum(1 for x in core_d if x <= d_ * 1000.0) / float(len(core_d))), null_lo="", null_hi="", null_mean="", n=len(core_d)))

# 同一阈值(1.5 kb)下四条曲线各有多少比例的基因在 IS 旁(独立审阅: 图注里 1.5 / 5 / 1 kb 三个阈值不可比): 分母 = 有 ISEScan 结果的基因, 临床 = 全部窗口
ac_ = tsv(V + "/03_results/f4ctx/arg_context.tsv")


def _w15(rs):
    rs = [r for r in rs if r["has_isescan"] == "1"]
    return [sum(1 for r in rs if r["dist_is"] != "" and int(r["dist_is"]) <= 1500), len(rs)]


w15 = {"Other AMR": _w15([r for r in ac_ if r["group"] == "other AMR"]), "Class D intrinsic": _w15([r for r in ac_ if r["group"] == "class D (intrinsic lineage)"]),
       "OXA-48-like intrinsic": _w15([h for h in tsv(C + "/hits_context.tsv") if h["lineage"] == "OXA-48-like"]),
       "Clinical blaOXA-48": [sum(1 for g_ in gaps if g_ is not None and g_ <= 1500), len(cen)], "Core genes": [sum(1 for x in core_d if x <= 1500), len(core_d)]}


def wr(name, rs, cols):
    with open(OUT + "/" + name, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for x in rs:
            fh.write("\t".join(str(x[c]) for c in cols) + "\n")


wr("rows.tsv", rows, ["row_id", "kind", "label", "allele", "lineage", "n_genomes", "n_projects", "n_species", "shift", "x0", "block", "rep", "species", "mge"])
wr("genes.tsv", genes, ["row_id", "start", "end", "strand", "label", "cls", "product", "typ"])
wr("links.tsv", links, ["row_a", "row_b", "a0", "a1", "b0", "b1", "pid", "length"])
wr("occupancy.tsv", occ, ["group", "gene", "side", "n_with", "n_assessable", "n_windows", "frac"])
wr("gc.tsv", gc, ["seq_id", "accession", "lineage", "location", "gene_gc", "genome_gc", "window_gc", "cds_pctile", "tile_pctile", "n_cds", "n_tiles"])
wr("ecdf.tsv", ecdf, ["group", "d_kb", "observed", "null_lo", "null_hi", "null_mean", "n"])
stats = dict(n_rows=len(rows), off_bp=OFF, n_links=len(links), blocks=dict(collections.Counter(r["block"] for r in rows)),
             n_sv_genomes=sum(r["n_genomes"] for r in rows if r["kind"] == "shewanella"), within_1500=w15)
json.dump(stats, open(OUT + "/stats.json", "w"), indent=1)
print(json.dumps(stats))
for r in rows:
    print(r["row_id"], r["block"], r["label"], r["n_genomes"], r["shift"], r["x0"])
