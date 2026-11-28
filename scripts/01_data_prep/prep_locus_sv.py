#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT : 03_results/f3locus/{states.tsv, windows/windows.tsv, windows/window_map.tsv, windows/bakta/win.tsv, windows/ids.fna} · 可选 windows/isescan 的 IS 表(存在才读)
OUTPUT: 03_results/f3locus/sv/{sv_windows.tsv, sv_rows.tsv, sv_genes.tsv, sv_links.tsv, occupancy.tsv, sv_stats.json, mge_audit.tsv}

D 类酶座位(pcp —— [等位] —— reg)的结构变体(SV)目录。单元 = 座位窗口(每基因组一个), 先按『等位』再按『等位内可动成分』分组:
  等位   OXA          两锚之间只有 D 类酶(按谱系分 OXA-55/48/548/900-like)
         adhesin      两锚之间是另一个 6 基因簇(Sigma-54 调控因子 · 黏附素 · C39 肽酶 · curlin 相关蛋白 · 转运蛋白)
         empty        两锚之间没有 CDS
         other        其余
  可动成分   两锚之间(及窗口内)出现的转座酶/整合酶类 CDS(产物名关键词, 去掉 XerC/XerD; 命中的产物名全部列入 mge_audit.tsv 供人审)
SV = (等位, 谱系, 锚间可动成分签名)。按注释定义结构, 不按序列相似度聚类(同源带只用来画)。
每个 SV 给: 基因组数 · BioProject 数 · 物种数; 代表窗口取该 SV 里「两端都不被截」且长度居中者(优先完整基因组)。
占据矩阵: 物种组 × 座位基因, 值 = 在该物种组『可判定』的窗口里含该基因的比例(窗口在该基因所在一侧被截断时不计入分母)。
"""
import collections, csv, json, os, re, subprocess, sys
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
L = V + "/03_results/f3locus"
W = L + "/windows"
OUT = L + "/sv"
os.makedirs(OUT, exist_ok=True)
BLASTN = "${CONDA_PREFIX:-/opt/conda}/bin/blastn"


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


meta = {m["window"]: m for m in tsv(W + "/windows.tsv")}
wmap = [l.rstrip("\n").split("\t") for l in open(W + "/window_map.tsv")][1:]
win2wid = {b: a for a, b in wmap}
states = {s["accession"]: s for s in tsv(L + "/states.tsv")}
qc = {r["accession"]: r for r in tsv(G + "/backbone/cohort_qc.tsv")}

# ───── Bakta 特征 ─────
feats = collections.defaultdict(list)
for line in open(W + "/bakta/win.tsv"):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 8:
        continue
    seq, typ, st, en, strand, lt, gene, prod = f[:8]
    wid = "W%04d" % int(seq.split("_")[1])
    feats[wid].append(dict(st=int(st), en=int(en), strand=strand, typ=typ, gene=gene, prod=prod))
for k in feats:
    feats[k].sort(key=lambda x: (x["st"], x["en"]))

MGE = re.compile(r"transposase|integrase|recombinase|resolvase|\bIS\d+\b|insertion sequence|\bISS\w+|\bTn\d+|invertase", re.I)
XER = re.compile(r"\bXer[CD]\b|tyrosine recombinase Xer", re.I)
BACK = [("gshB", re.compile(r"Glutathione synthetase", re.I)), ("rsmE", re.compile(r"small subunit methyltransferase E", re.I)),
        ("endA", re.compile(r"deoxyribonuclease", re.I)), ("sprT", re.compile(r"\bSprT\b", re.I)), ("pcp", re.compile(r"Peptidase C15", re.I)),
        ("accADCB", re.compile(r"Acetyl-CoA carboxylase multifunctional", re.I))]
ALT = [("Fis regulator", re.compile(r"Sigma[- ]?54", re.I)), ("adhesin", re.compile(r"^Adhesin$", re.I)), ("C39 peptidase", re.compile(r"Peptidase C39", re.I)),
       ("curlin-assoc.", re.compile(r"Curlin", re.I)), ("transporter", re.compile(r"^Transporter$", re.I))]


def label_of(f, oxa_iv, reg_iv, pcp_iv):
    p = f["prod"]
    if f["typ"] == "tRNA":
        return "tRNA", "tRNA"
    if f["typ"] != "cds":
        return f["typ"], "other"
    if "beta-lactamase" in p and ("OXA" in p or "class D" in p) and min(f["en"], oxa_iv[1]) - max(f["st"], oxa_iv[0]) > 0.5 * (f["en"] - f["st"]):
        return "OXA", "OXA"
    if MGE.search(p) and not XER.search(p):
        nm = re.sub(r"^(IS\d+ family )?", "", p)
        return nm[:36], "MGE"
    for nm, rx in BACK:
        if rx.search(p):
            return nm, "backbone"
    for nm, rx in ALT:
        if rx.search(p):
            return nm, "alt"
    if abs(f["st"] - reg_iv[0]) < 40 and abs(f["en"] - reg_iv[1]) < 100:
        return "regulator", "backbone"
    if abs(f["st"] - pcp_iv[0]) < 40 and abs(f["en"] - pcp_iv[1]) < 100:
        return "pcp", "backbone"
    return ("" if p.lower() in ("hypothetical protein", "") else p[:30]), "other"


# ───── ISEScan(窗口) ─────
ISW = collections.defaultdict(list)
isp = W + "/isescan/ids.fna.tsv"
if os.path.exists(isp):
    for r in tsv(isp):
        a, b = sorted((int(r["isBegin"]), int(r["isEnd"])))
        ISW[r["seqID"]].append((a, b, r["family"], r["cluster"]))

# ───── 逐窗口 ─────
rows, genes_all, audit = [], {}, collections.Counter()
for win, m in meta.items():
    wid = win2wid[win]
    s = states[m["accession"]]
    a2, b2, orient = int(m["lo"]), int(m["hi"]), m["orient"]
    tow = (lambda p: p - a2 + 1) if orient == "+" else (lambda p: b2 - p + 1)
    pcp = sorted([tow(int(s["pcp_lo"])), tow(int(s["pcp_hi"]))])
    reg = sorted([tow(int(s["reg_lo"])), tow(int(s["reg_hi"]))])
    oxa = sorted([tow(int(s["oxa_lo"])), tow(int(s["oxa_hi"]))]) if s["oxa_lo"] else (0, 0)
    lab = []
    for f in feats[wid]:
        nm, cl = label_of(f, oxa, reg, pcp)
        lab.append(dict(f, label=nm, cls=cl))
        if cl == "MGE":
            audit[(f["prod"][:60], "XER" if XER.search(f["prod"]) else "")] += 1
    inside = [g for g in lab if g["typ"] == "cds" and g["st"] >= pcp[1] - 20 and g["en"] <= reg[0] + 20 and g["cls"] not in ("backbone",) and g["label"] != "pcp"]
    inside_cls = [g for g in inside if g["cls"] != "OXA"]
    mge_in = sorted({g["label"] for g in inside if g["cls"] == "MGE"})
    is_in = sorted({f for (a, b, f, c) in ISW.get(wid, []) if b >= pcp[1] and a <= reg[0]})
    is_out = sorted({f for (a, b, f, c) in ISW.get(wid, []) if not (b >= pcp[1] and a <= reg[0])})
    n_trna = sum(1 for g in lab if g["typ"] == "tRNA")
    mge_win = sorted({g["label"] for g in lab if g["cls"] == "MGE"})
    alt_hits = {g["label"] for g in lab if g["cls"] == "alt"}
    if m["state"] in ("oxa_at_locus", "oxa_at_locus_extra"):
        allele = "OXA"
    elif m["state"] == "empty_site":
        allele = "empty"
    else:
        allele = "adhesin" if {"adhesin", "C39 peptidase"} <= alt_hits else "other"
    if allele == "OXA" and {"adhesin", "C39 peptidase"} <= alt_hits:
        allele = "OXA+adhesin"
    sv = "%s|%s|%s" % (allele, s["oxa_lineage"] or "-", "+".join(mge_in) if mge_in else "-")
    prj = qc[m["accession"]]["bioproject"]
    rows.append(dict(window=win, wid=wid, accession=m["accession"], species=m["species"], project=prj, level=m["level"], state=m["state"], allele=allele, lineage=s["oxa_lineage"], sv=sv,
                     mge_in_interval=";".join(mge_in), mge_in_window=";".join(mge_win), is_in_interval=";".join(is_in), is_outside_interval=";".join(is_out), n_trna=n_trna, left_trunc=m["left_trunc"], right_trunc=m["right_trunc"], length=int(m["length"]), gap_bp=m["gap_bp"],
                     n_cds_in_interval=len(inside)))
    genes_all[win] = (lab, pcp, reg, oxa)

# ───── SV 汇总 ─────
by = collections.defaultdict(list)
for r in rows:
    by[r["sv"]].append(r)
order_allele = {"OXA": 0, "OXA+adhesin": 1, "adhesin": 2, "empty": 3, "other": 4}
order_lin = {"OXA-55-like": 0, "OXA-48-like": 1, "OXA-548-like": 2, "OXA-900-like": 3, "-": 9, "": 9}
svs = sorted(by, key=lambda k: (order_allele[k.split("|")[0]], order_lin.get(k.split("|")[1], 9), k.split("|")[2] != "-", -len(by[k])))
sv_rows = []
for i, k in enumerate(svs):
    rs = by[k]
    ok = [r for r in rs if not int(r["left_trunc"]) and not int(r["right_trunc"])]
    cand = ok if ok else rs
    comp = [r for r in cand if r["level"] in ("Complete Genome", "Chromosome")] or cand
    med = float(np.median([r["length"] for r in comp]))
    rep = min(comp, key=lambda r: abs(r["length"] - med))
    sp = collections.Counter(r["species"] for r in rs)
    sv_rows.append(dict(sv_id="SV%02d" % (i + 1), sv=k, allele=k.split("|")[0], lineage=k.split("|")[1], mge=k.split("|")[2], n_genomes=len(rs), n_projects=len({r["project"] for r in rs}),
                        n_species=len(sp), top_species=";".join("%s:%d" % (a, b) for a, b in sp.most_common(4)), n_complete_windows=len(ok), rep_window=rep["window"], rep_accession=rep["accession"],
                        rep_species=rep["species"]))
svid = {r["sv"]: r["sv_id"] for r in sv_rows}
for r in rows:
    r["sv_id"] = svid[r["sv"]]
cols = ["sv_id", "sv", "allele", "lineage", "mge", "n_genomes", "n_projects", "n_species", "top_species", "n_complete_windows", "rep_window", "rep_accession", "rep_species"]
with open(OUT + "/sv_rows.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in sv_rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")
cols = ["window", "accession", "species", "project", "level", "state", "allele", "lineage", "sv_id", "sv", "mge_in_interval", "mge_in_window", "is_in_interval", "is_outside_interval", "n_trna", "left_trunc", "right_trunc", "length", "gap_bp", "n_cds_in_interval"]
with open(OUT + "/sv_windows.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")
with open(OUT + "/mge_audit.tsv", "w") as fh:
    fh.write("product\tfilter\tn_cds\n")
    for (p, x), c in audit.most_common():
        fh.write("%s\t%s\t%d\n" % (p, x, c))

# ───── 代表行的基因表(窗口坐标; 以 pcp 内侧端点为 0 对齐) ─────
gcols = ["sv_id", "row", "start", "end", "strand", "label", "cls", "product", "typ"]
with open(OUT + "/sv_genes.tsv", "w") as fh:
    fh.write("\t".join(gcols) + "\n")
    for i, r in enumerate(sv_rows):
        lab, pcp, reg, oxa = genes_all[r["rep_window"]]
        x0 = pcp[1]
        for g in lab:
            fh.write("\t".join(str(v) for v in (r["sv_id"], i, g["st"] - x0, g["en"] - x0, g["strand"], g["label"], g["cls"], g["prod"][:70], g["typ"])) + "\n")
# 代表窗口序列(给 blastn 画同源带)
seqs = {}
cur = None
for line in open(W + "/ids.fna"):
    if line.startswith(">"):
        cur = line[1:].strip()
        seqs[cur] = []
    else:
        seqs[cur].append(line.strip())
with open(OUT + "/rep_windows.fna", "w") as fh:
    for r in sv_rows:
        fh.write(">%s\n%s\n" % (r["sv_id"], "".join(seqs[win2wid[r["rep_window"]]])))
# 相邻行两两 blastn
links = []
for i in range(len(sv_rows) - 1):
    a, b = sv_rows[i]["sv_id"], sv_rows[i + 1]["sv_id"]
    qf, sf = OUT + "/_q.fna", OUT + "/_s.fna"
    for sid, fn in ((a, qf), (b, sf)):
        with open(fn, "w") as fh:
            fh.write(">%s\n%s\n" % (sid, "".join(seqs[win2wid[[r for r in sv_rows if r["sv_id"] == sid][0]["rep_window"]]])))
    out = subprocess.run([BLASTN, "-query", qf, "-subject", sf, "-evalue", "1e-5", "-outfmt", "6 qstart qend sstart send pident length", "-max_hsps", "50"], stdout=subprocess.PIPE,
                         stderr=subprocess.PIPE, text=True).stdout
    la, lb = genes_all[sv_rows[i]["rep_window"]], genes_all[sv_rows[i + 1]["rep_window"]]
    xa, xb = la[1][1], lb[1][1]
    for line in out.strip().split("\n"):
        if not line:
            continue
        qs, qe, ss, se, pid, ln = line.split("\t")
        pid, ln = float(pid), int(ln)
        if ln >= 200 and pid >= 65:
            links.append(dict(row_a=i, row_b=i + 1, a0=int(qs) - xa, a1=int(qe) - xa, b0=int(ss) - xb, b1=int(se) - xb, pid=pid, length=ln))
for fn in (OUT + "/_q.fna", OUT + "/_s.fna"):
    os.remove(fn)
with open(OUT + "/sv_links.tsv", "w") as fh:
    fh.write("row_a\trow_b\ta0\ta1\tb0\tb1\tpid\tlength\n")
    for l in links:
        fh.write("\t".join(str(l[c]) for c in ("row_a", "row_b", "a0", "a1", "b0", "b1", "pid", "length")) + "\n")

# ───── 占据矩阵 ─────
SP_MIN = 8
spc = collections.Counter(r["species"] for r in rows)
GENES = [("gshB", "L"), ("rsmE", "L"), ("endA", "L"), ("sprT", "L"), ("pcp", "L"), ("OXA", "M"), ("Fis regulator", "M"), ("adhesin", "M"), ("C39 peptidase", "M"), ("curlin-assoc.", "M"),
         ("regulator", "R")]
occ = []
named = [s for s, n in spc.most_common() if n >= SP_MIN and s != "unassigned"]
groups = named + ["unassigned", "Other species"]
for grp in groups:
    rs = [r for r in rows if (r["species"] == grp if grp in named + ["unassigned"] else (r["species"] not in named and r["species"] != "unassigned"))]
    for gname, side in GENES:
        num = den = 0
        for r in rs:
            lab, pcp, reg, oxa = genes_all[r["window"]]
            lt, rt = int(r["left_trunc"]), int(r["right_trunc"])
            if side == "L" and lt:
                continue
            if side == "R" and rt:
                continue
            if side == "M" and (lt or rt):
                continue
            den += 1
            if gname == "regulator":
                has = any(g["label"] == "regulator" for g in lab)
            else:
                has = any(g["label"] == gname for g in lab)
            num += int(has)
        occ.append(dict(group=grp, gene=gname, side=side, n_with=num, n_assessable=den, n_windows=len(rs), frac=(num / den) if den else ""))
with open(OUT + "/occupancy.tsv", "w") as fh:
    fh.write("group\tgene\tside\tn_with\tn_assessable\tn_windows\tfrac\n")
    for o in occ:
        fh.write("\t".join(str(o[c]) for c in ("group", "gene", "side", "n_with", "n_assessable", "n_windows", "frac")) + "\n")

# ───── 等位随物种固定吗: 物种内多数等位占比 + 留出整个 BioProject 的预测 ─────
rng = np.random.default_rng(20261001)
def lopo_acc(sp_of, rws):
    ok = tot = 0
    for i, r in enumerate(rws):
        peers = [x for j, x in enumerate(rws) if j != i and sp_of[j] == sp_of[i] and x["project"] != r["project"]]
        if not peers:
            continue
        pred = collections.Counter(x["allele"] for x in peers).most_common(1)[0][0]
        ok += int(pred == r["allele"])
        tot += 1
    return ok, tot
sp_real = [r["species"] for r in rows]
ok, tot = lopo_acc(sp_real, rows)
base = collections.Counter(r["allele"] for r in rows).most_common(1)[0]
perm = []
for _ in range(199):
    sh = list(sp_real)
    rng.shuffle(sh)
    o, t = lopo_acc(sh, rows)
    perm.append(o / t if t else float("nan"))
sp_n = collections.Counter(sp_real)
pur_num = pur_den = 0
sp_purity = {}
for sp, n in sp_n.items():
    if n < 5 or sp == "unassigned":
        continue
    c = collections.Counter(r["allele"] for r in rows if r["species"] == sp)
    pur_num += c.most_common(1)[0][1]
    pur_den += n
    sp_purity[sp] = (n, c.most_common(1)[0][0], c.most_common(1)[0][1] / n)
n_is_win = sum(1 for r in rows if r["is_in_interval"] or r["is_outside_interval"])
stats_extra = dict(lopo_accuracy=ok / tot, lopo_n=tot, lopo_perm_mean=float(np.nanmean(perm)), lopo_perm_max=float(np.nanmax(perm)), majority_baseline=(base[0], base[1] / len(rows)),
                   species_purity_weighted=pur_num / pur_den, species_purity_n=pur_den, species_purity={k: v for k, v in sorted(sp_purity.items(), key=lambda kv: -kv[1][0])[:25]},
                   n_windows_with_isescan_IS=n_is_win, n_isescan_IS=sum(len(v) for v in ISW.values()), window_bp_total=sum(r["length"] for r in rows),
                   n_windows_with_trna=sum(1 for r in rows if r["n_trna"]),
                   is_in_interval=dict(collections.Counter(r["is_in_interval"] for r in rows if r["is_in_interval"])))
stats = dict(n_windows=len(rows), n_sv=len(sv_rows), allele_counts=dict(collections.Counter(r["allele"] for r in rows)), by_sv={r["sv_id"]: (r["sv"], r["n_genomes"], r["n_projects"], r["n_species"]) for r in sv_rows},
             n_mge_cds=sum(audit.values()), mge_product_names=len(audit), isescan_used=bool(ISW), **stats_extra)
json.dump(stats, open(OUT + "/sv_stats.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(stats, ensure_ascii=False, indent=1)[:2500])
