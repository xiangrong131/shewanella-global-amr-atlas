#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v23: 图 3 c / 补充图 S6 a 代表窗口向下游延长(只为显示)。
原因(用户 2026-10-10『3c 的很多 contig 右侧的 CDS 画的信息很少到底是怎么回事』): 原座位窗口 = 两锚内侧间隔 + 左延 5.5 kb + 右延 4.5 kb(prep_locus_windows.py),
  Bakta(Pyrodigal)不报被窗口切断的基因, 而右延的 4.5 kb 正好落在一个长基因 / acc 操纵子里 → 代表窗口在调控因子之后几乎什么都没有(不是『没有基因』, 是『被切断的基因没被注释』)。
做法: 左端不动(所以原来所有基因的坐标不变), 把这 13 个代表窗口右延 EXT_BP, 重新用 Bakta 注释(run_bakta_f3ext.sh), 读回后与 sv_genes.tsv 逐基因核对。
INPUT : 03_results/f3locus/{states.tsv, sv/sv_rows.tsv, sv/sv_genes.tsv, windows/windows.tsv} · ~/2data/shewanella_global/genomes/<acc>.fna.gz · (genes 模式)f3locus/ext/bakta/ext.tsv
OUTPUT: windows 模式 → 03_results/f3locus/ext/{ext_windows.fna, ext_windows.tsv}(随后 run_bakta_f3ext.sh = 长任务, 产物视为输入)
        genes 模式   → 03_results/f3locus/ext/ext_genes.tsv(与 sv_genes.tsv 同坐标约定: 以 pcp 内侧端点为 0)
用法: python prep_f3_ext.py windows | genes
"""
import collections, csv, gzip, os, re, subprocess, sys

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
L = V + "/03_results/f3locus"
OUT = L + "/ext"
os.makedirs(OUT, exist_ok=True)
EXT_SV = ["SV01", "SV02", "SV05", "SV06", "SV07", "SV08", "SV03", "SV04", "SV10", "SV09", "SV11", "SV12", "SV13"]          # prep_f3_locus.py 的 ORDER_SV + ORDER_NO: 图 3 c 画其中 7 行, 补充图 S6 a 画全部 13 行(同一条规则, 行与行才可比)
EXT_BP = 8000                                                               # 右延: 原窗口右端再延 8 kb(右端落在 OXA 起点下游 ≥ 13.5 kb, 图只画到 +12.5 kb)
COMP = str.maketrans("ACGTacgtNnRYKMSWBDHVrykmswbdhv", "TGCAtgcaNnYRMKSWVHDByrmkswvhdb")


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_fasta_gz(p):
    d, name, buf = {}, None, []
    with gzip.open(p, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    d[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        d[name] = "".join(buf)
    return d


sv_rows = {r["sv_id"]: r for r in tsv(L + "/sv/sv_rows.tsv")}
win = {m["window"]: m for m in tsv(L + "/windows/windows.tsv")}
mode = sys.argv[1] if len(sys.argv) > 1 else ""

if mode == "windows":
    meta = []
    with open(OUT + "/ext_windows.fna", "w") as fo:
        for sid in EXT_SV:
            m = win[sv_rows[sid]["rep_window"]]
            sq = read_fasta_gz("%s/genomes/%s.fna.gz" % (G, m["accession"]))[m["contig"]]
            n_ctg = len(sq)
            lo, hi, orient = int(m["lo"]), int(m["hi"]), m["orient"]
            if orient == "+":                                              # 标准朝向 = 原链: 右侧 = 高坐标
                lo2, hi2 = lo, min(hi + EXT_BP, n_ctg)
                trunc = int(hi + EXT_BP > n_ctg)
            else:                                                          # 取了反向互补: 标准右侧 = 低坐标
                lo2, hi2 = max(lo - EXT_BP, 1), hi
                trunc = int(lo - EXT_BP < 1)
            w = sq[lo2 - 1:hi2]
            if orient == "-":
                w = w.translate(COMP)[::-1]
            fo.write(">%s\n" % sid)
            for i in range(0, len(w), 100):
                fo.write(w[i:i + 100] + "\n")
            meta.append(dict(sv_id=sid, accession=m["accession"], contig=m["contig"], lo=lo, hi=hi, orient=orient, lo_ext=lo2, hi_ext=hi2, length_orig=int(m["length"]), length_ext=len(w), right_trunc_ext=trunc))
            assert len(w) == (hi2 - lo2 + 1)
            assert len(w) >= int(m["length"])
    cols = list(meta[0].keys())
    with open(OUT + "/ext_windows.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in meta:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    for r in meta:
        print("%s %s %s: %d → %d bp, 右端%s" % (r["sv_id"], r["accession"], r["orient"], r["length_orig"], r["length_ext"], "被 contig 端截" if r["right_trunc_ext"] else "未截"))
    sys.exit(0)

assert mode == "genes", "用法: prep_f3_ext.py windows|genes"
states = {s["accession"]: s for s in tsv(L + "/states.tsv")}
ew = {r["sv_id"]: r for r in tsv(OUT + "/ext_windows.tsv")}
# ── Bakta 特征(Bakta 把序列头改成 contig_N, 按 ext_windows.fna 的顺序) ──
feats = collections.defaultdict(list)
for line in open(OUT + "/bakta/ext.tsv"):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 8:
        continue
    seq, typ, st, en, strand, lt, gene, prod = f[:8]
    feats[EXT_SV[int(seq.split("_")[1]) - 1]].append(dict(st=int(st), en=int(en), strand=strand, typ=typ, gene=gene, prod=prod, tag=lt))
for k in feats:
    feats[k].sort(key=lambda x: (x["st"], x["en"]))
prot, cur = {}, None
for line in open(OUT + "/bakta/ext.faa"):
    if line.startswith(">"):
        cur = line[1:].split()[0]
        prot[cur] = []
    else:
        prot[cur].append(line.strip())
prot = {k: "".join(v) for k, v in prot.items()}
BLASTP = "${CONDA_PREFIX:-/opt/conda}/bin/blastp"
# ── 标签函数: 与 prep_locus_sv.py 的 label_of 逐字相同(下面对原窗口范围内的基因逐个核对, 防两份漂移) ──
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


# ── accADCB: Bakta 在有的行里叫 'Acetyl-CoA carboxylase multifunctional enzyme AccADCB', 在另几行里叫 hypothetical protein(同一个 4.5 kb 基因, 同一位置; 个别行被移码断成 2–3 段) →
#    同一个基因在各行里要同标签 / 同颜色(读者靠颜色认同源): 用 blastp 把『>= 200 aa 的 hypothetical』与已命名的 AccADCB 比, 一致度 >= 70% 且比对长度 >= 查询长度的 80% 才改判
ACC = re.compile(r"Acetyl-CoA carboxylase multifunctional", re.I)
ref_tags = [f["tag"] for sid in EXT_SV for f in feats[sid] if f["typ"] == "cds" and ACC.search(f["prod"])]
assert ref_tags, "延长注释里没有任何一行把 accADCB 叫出来, 无法做同源改判"
cand = [(sid, f) for sid in EXT_SV for f in feats[sid] if f["typ"] == "cds" and f["prod"].lower() == "hypothetical protein" and len(prot[f["tag"]]) >= 200]
relabel = set()
if cand:
    with open(OUT + "/_ref.faa", "w") as fh:
        fh.write(">REF\n%s\n" % prot[ref_tags[0]])
    with open(OUT + "/_q.faa", "w") as fh:
        for sid, f in cand:
            fh.write(">%s\n%s\n" % (f["tag"], prot[f["tag"]]))
    out = subprocess.run([BLASTP, "-query", OUT + "/_q.faa", "-subject", OUT + "/_ref.faa", "-evalue", "1e-30", "-outfmt", "6 qseqid pident length qlen slen", "-max_hsps", "1"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True).stdout
    for line in out.strip().split("\n"):
        if not line:
            continue
        q, pid, ln, qlen, slen = line.split("\t")
        if float(pid) >= 70.0 and int(ln) >= 0.8 * int(qlen):
            relabel.add(q)
    for fn in (OUT + "/_ref.faa", OUT + "/_q.faa"):
        os.remove(fn)
print("accADCB: 已命名 %d 个; hypothetical 且 >= 200 aa 的 %d 个里, 与 accADCB 同源(>= 70%% 一致、比对 >= 查询长度的 80%%)而改判 %d 个" % (len(ref_tags), len(cand), len(relabel)))
for sid in EXT_SV:
    for f in feats[sid]:
        if f["tag"] in relabel:
            f["prod"] = "Acetyl-CoA carboxylase multifunctional enzyme AccADCB (blastp-assigned)"
old = collections.defaultdict(list)
for g in tsv(L + "/sv/sv_genes.tsv"):
    old[g["sv_id"]].append(g)
# 接缝 = 右锚(调控因子)的外端: 接缝及其左侧用原注释(与 v22 之前的图逐基因相同, 不受 Pyrodigal 训练集差异影响: 同一个基因在 160 kb 的训练集上有时被叫到另一条链);
# 接缝右侧原窗口只剩 4.5 kb 且落在 accADCB 里(被切断的基因没被注释, 个别行还有一串反链的小假 ORF), 整个换成延长注释。
rows_out, n_left, n_right, n_dropped = [], 0, 0, 0
for sid in EXT_SV:
    m = win[sv_rows[sid]["rep_window"]]
    s = states[m["accession"]]
    a2, b2, orient = int(m["lo"]), int(m["hi"]), m["orient"]
    tow = (lambda p: p - a2 + 1) if orient == "+" else (lambda p: b2 - p + 1)
    pcp = sorted([tow(int(s["pcp_lo"])), tow(int(s["pcp_hi"]))])
    reg = sorted([tow(int(s["reg_lo"])), tow(int(s["reg_hi"]))])
    oxa = sorted([tow(int(s["oxa_lo"])), tow(int(s["oxa_hi"]))]) if s["oxa_lo"] else (0, 0)
    x0 = pcp[1]
    cut = reg[1] - x0                                              # 接缝(相对 pcp 内侧端点)
    L_orig, L_ext = int(m["length"]), int(ew[sid]["length_ext"])
    lab = []
    for f in feats[sid]:
        nm, cl = label_of(f, oxa, reg, pcp)
        lab.append(dict(f, label=nm, cls=cl, rs=f["st"] - x0, re=f["en"] - x0))
    left = [g for g in old[sid] if int(g["end"]) <= cut + 30]
    dropped = [g for g in old[sid] if int(g["end"]) > cut + 30]
    right = [g for g in lab if g["rs"] >= cut - 30 and g["re"] > cut + 30]
    acc_ = [g for g in right if g["label"] == "accADCB"]
    assert right and acc_ and acc_[0]["rs"] - cut < 3500, "%s: 接缝右侧没有 accADCB(或离接缝 > 3.5 kb)" % sid
    n_left += len(left)
    n_right += len(right)
    n_dropped += len(dropped)
    for g in left:
        rows_out.append((sid, g["start"], g["end"], g["strand"], g["label"], g["cls"], g["product"], g["typ"]))
    for g in right:
        rows_out.append((sid, g["rs"], g["re"], g["strand"], g["label"], g["cls"], g["prod"][:70], g["typ"]))
    print("%s: 窗口 %d → %d bp; 接缝 +%d bp(调控因子外端); 左侧原基因 %d 个保留, 右侧原窗口里的 %d 个(无名小 ORF)被换掉, 新增右侧基因 %d 个: %s" % (
        sid, L_orig, L_ext, cut, len(left), len(dropped), len(right), "; ".join(("%s" % (g["label"] or g["prod"][:14])) for g in right)))
rows_out.sort(key=lambda r: (EXT_SV.index(r[0]), int(r[1]), int(r[2])))
with open(OUT + "/ext_genes.tsv", "w") as fh:
    fh.write("sv_id\tstart\tend\tstrand\tlabel\tcls\tproduct\ttyp\n")
    for r in rows_out:
        fh.write("\t".join(str(v) for v in r) + "\n")
print("合计: 接缝左侧保留原基因 %d 个; 右侧换成延长注释 %d 个(原窗口里被换掉 %d 个)" % (n_left, n_right, n_dropped))
