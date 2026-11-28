#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT : 03_results/f4ctx/{arg_context, arg_null_expect, islands/islands}.tsv · 03_results/f3ctx/hits_context.tsv(D 类酶谱系) · 03_results/f3locus/sv/sv_rows.tsv
        annot/<acc>/<acc>.{gff3,fna}(Bakta) · gi/isescan · 03_results/f4ctx/integron
OUTPUT: 03_results/f4fig/{matrix_rows, matrix_species, matrix_cells, null_rows, struct_curves, isl_rows, isl_genes, isl_links}.tsv · stats.json

图 4 · 获得性耐药基因由什么携带。
  a 逐耐药基因(行) × 复制子构成 / 元件类别构成(100% 堆叠条) × 物种(检出 CDS 数)
  b 观测对随机放置零模型: 每类耐药基因里落在 整合子 / ICE·IME / IS 1 kb 内 的比例(淡带 = 零模型 95% 范围, 竖刻度 = 观测)
  c 耐药岛的结构类型(SV)行: 有名成分按位置排成的串; 重复出现的类型 + 最大的几个岛
  d 结构类型累积覆盖: 座位窗口(13 种结构 / 1,269 个窗口) vs 耐药岛(64 种 / 72 个)
行选择规则(写进图注): 获得性类耐药基因按符号出现 >= 4 个 CDS 者逐行显示, 其余并为『其它基因』一行; 固有类(D 类酶四个谱系 + qnrA)各占一行。
"""
import collections, csv, json, os, re, subprocess, sys
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = V + "/03_results/f4fig"
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, V + "/05_scripts")
from ctxlib import tsv   # noqa: E402
from vstyle import drug_group, DRUG_ORDER   # noqa: E402
BLASTN = "${CONDA_PREFIX:-/opt/conda}/bin/blastn"
MINROW = 6

arg = tsv(V + "/03_results/f4ctx/arg_context.tsv")
hits = tsv(V + "/03_results/f3ctx/hits_context.tsv")
# D 类酶谱系: 按坐标重叠把 arg_context 的 class D 行对到 hits_context
hh = collections.defaultdict(list)
for h in hits:
    hh[(h["accession"], h["replicon"])].append((int(h["start"]), int(h["stop"]), h["lineage"]))
for a in arg:
    a["lineage"] = ""
    if a["group"].startswith("class D"):
        for s, e, lin in hh.get((a["accession"], a["contig"]), []):
            if min(e, int(a["stop"])) - max(s, int(a["start"])) + 1 >= 0.5 * (int(a["stop"]) - int(a["start"]) + 1):
                a["lineage"] = lin
        assert a["lineage"], a
SPG = ["Shewanella algae", "Shewanella xiamenensis", "Shewanella putrefaciens", "Shewanella seohaensis", "Shewanella chilikensis", "Shewanella baltica"]


def spg(s):
    return s if s in SPG else "Other species"


def rowkey(a):
    if a["group"] == "class D (intrinsic lineage)":
        return ("Intrinsic", a["lineage"], "class D")
    if a["group"] == "qnrA":
        return ("Intrinsic", "qnrA", "QUINOLONE")
    return ("Acquired", a["symbol"], drug_group(a["drug_class"]))


cnt = collections.Counter(rowkey(a) for a in arg)
rows_out, cells = [], []
order = []
for lin in ("OXA-55-like", "OXA-48-like", "OXA-548-like", "OXA-900-like"):
    order.append(("Intrinsic", lin, "class D"))
order.append(("Intrinsic", "qnrA", "QUINOLONE"))
acq = collections.defaultdict(list)
for (blk, sym, dg), n in cnt.items():
    if blk == "Acquired" and n >= MINROW:
        acq[dg].append((sym, n))
for dg in DRUG_ORDER:
    for sym, n in sorted(acq.get(dg, []), key=lambda x: (-x[1], x[0])):
        order.append(("Acquired", sym, dg))
shown = set(order)
n_other_sym = len({a["symbol"] for a in arg if rowkey(a) not in shown})
order.append(("Acquired", "other genes", "mixed"))
lab_other = "%d other genes" % n_other_sym
CTXS = ["integron", "ICE/IME/dCONJ", "IS within 1 kb", "none"]
for i, k in enumerate(order):
    if k[1] == "other genes":
        sel = [a for a in arg if rowkey(a) not in shown]
    else:
        sel = [a for a in arg if rowkey(a) == k]
    c_loc = collections.Counter(a["location"] for a in sel)
    c_ctx = collections.Counter(a["context_class"] for a in sel)
    rows_out.append(dict(row=i, block=k[0], label=lab_other if k[1] == "other genes" else k[1], drug=k[2], n=len(sel), n_plasmid=c_loc["plasmid"], n_chromosome=c_loc["chromosome"],
                         n_integron=c_ctx["integron"], n_ice=c_ctx["ICE/IME/dCONJ"], n_is=c_ctx["IS within 1 kb"], n_none=c_ctx["none"], n_provirus=c_ctx["provirus"]))
    cs = collections.Counter(spg(a["species"]) for a in sel)
    for g in SPG + ["Other species"]:
        cells.append(dict(row=i, group=g, n=cs.get(g, 0)))
assert sum(r["n"] for r in rows_out) == len(arg) == 515, sum(r["n"] for r in rows_out)
assert all(r["n_plasmid"] + r["n_chromosome"] == r["n"] and r["n_integron"] + r["n_ice"] + r["n_is"] + r["n_none"] + r["n_provirus"] == r["n"] for r in rows_out)


def wr(name, rs, cols):
    with open(OUT + "/" + name, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for x in rs:
            fh.write("\t".join(str(x[c]) for c in cols) + "\n")


wr("matrix_rows.tsv", rows_out, ["row", "block", "label", "drug", "n", "n_plasmid", "n_chromosome", "n_integron", "n_ice", "n_is", "n_none", "n_provirus"])
wr("matrix_cells.tsv", cells, ["row", "group", "n"])
# ── b: 零模型 ──
nul = tsv(V + "/03_results/f4ctx/arg_null_expect.tsv")
want = [("class D (intrinsic lineage)", "chromosome", "Class D intrinsic"), ("qnrA", "chromosome", "qnrA"), ("other AMR", "chromosome", "Other AMR"), ("other AMR", "plasmid", "Other AMR"),
        ("class D (acquired-type)", "plasmid", "Acquired-type class D")]
nr = []
for g, loc, lab in want:
    for t in ("integron", "ICE/IME/dCONJ", "IS within 1 kb"):
        r = [x for x in nul if x["group"] == g and x["location"] == loc and x["test"] == t][0]
        n = int(r["n_genes"])
        nr.append(dict(group=lab, location=loc, test=t, n=n, observed=int(r["observed"]), obs_frac=int(r["observed"]) / n, expected=float(r["expected"]), null_lo=int(r["null_lo"]) / n, null_hi=int(r["null_hi"]) / n,
                       p_ge=float(r["p_ge"]), p_le=float(r["p_le"])))
# 组成是否「外来」: 二核苷酸签名 δ 的长度相近 CDS 百分位 >= 0.95 的基因占比(prep_signature.py); 零模型 = 典型基因, 即二项(n, 0.05) 的 95% 范围
from scipy.stats import binom
sig = tsv(V + "/03_results/f3ctx/signature_context.tsv")
n_sig_skipped = {}
for g, loc, lab in want:
    sg_ = [x for x in sig if x["group"] == g and x["location"] == loc]
    n = len(sg_)
    k = sum(1 for x in sg_ if float(x["pctile"]) >= 0.95)
    n_ctx = int([x for x in nul if x["group"] == g and x["location"] == loc and x["test"] == "integron"][0]["n_genes"])
    assert 0 <= n_ctx - n <= 10, (g, loc, n, n_ctx)             # 签名表是元件上下文表的子集: 差的是很小的质粒(复制子上可比的 CDS 不足 30 个)里的基因, 只有 other AMR 质粒组有, 数写进 stats
    n_sig_skipped[(g, loc)] = n_ctx - n
    nr.append(dict(group=lab, location=loc, test="Atypical signature", n=n, observed=k, obs_frac=k / n, expected=0.05 * n, null_lo=binom.ppf(0.025, n, 0.05) / n, null_hi=binom.ppf(0.975, n, 0.05) / n,
                   p_ge=float(binom.sf(k - 1, n, 0.05)), p_le=float(binom.cdf(k, n, 0.05))))
wr("null_rows.tsv", nr, ["group", "location", "test", "n", "observed", "obs_frac", "expected", "null_lo", "null_hi", "p_ge", "p_le"])
# ── d: 结构类型累积覆盖 ──
sv = tsv(V + "/03_results/f3locus/sv/sv_rows.tsv")
loc_counts = sorted((int(r["n_genomes"]) for r in sv), reverse=True)
isl = tsv(V + "/03_results/f4ctx/islands/islands.tsv")
isl_counts = sorted(collections.Counter(r["signature"] for r in isl).values(), reverse=True)
sc = []
for lab, cs in (("OXA locus windows", loc_counts), ("ARG islands", isl_counts)):
    tot, run = float(sum(cs)), 0
    for k, c in enumerate(cs, 1):
        run += c
        sc.append(dict(group=lab, rank=k, n=c, cum=run / tot, n_units=int(tot), n_types=len(cs)))
# 抽样对照(独立审阅: 座位 13 种/1,269 个窗口 与 岛 64 种/72 个单元数不同, 不能直接比): 从座位窗口里无放回随机抽 len(isl) 个, 999 次, 逐名次取累积覆盖的均值
sw_ = tsv(V + "/03_results/f3locus/sv/sv_windows.tsv")
sv_ids = [r["sv_id"] for r in sw_]
rng_ = np.random.default_rng(20261001)
R_ = 14
acc_, nty_ = np.zeros(R_), []
for _b in range(999):
    pk_ = rng_.choice(len(sv_ids), size=len(isl), replace=False)
    c_ = sorted(collections.Counter(sv_ids[i] for i in pk_).values(), reverse=True)
    cu_ = np.cumsum(c_) / float(len(isl))
    acc_ += np.concatenate([cu_, np.ones(R_ - len(cu_))])[:R_]
    nty_.append(len(c_))
for k_ in range(R_):
    sc.append(dict(group="OXA locus windows (sampled)", rank=k_ + 1, n="", cum=acc_[k_] / 999.0, n_units=len(isl), n_types="%.2f" % float(np.mean(nty_))))
wr("struct_curves.tsv", sc, ["group", "rank", "n", "cum", "n_units", "n_types"])

# ── c: 耐药岛行: 重复出现的结构(>=2 个岛, 且 >=2 个耐药基因) + 耐药基因最多的几个岛 ──
by_sig = collections.defaultdict(list)
for r in isl:
    by_sig[r["signature"]].append(r)
rec = [(sg, rs) for sg, rs in by_sig.items() if len(rs) >= 2 and int(rs[0]["n_arg"]) >= 2]
rec.sort(key=lambda kv: (-len(kv[1]), -int(kv[1][0]["n_arg"])))
big = sorted([r for r in isl if len(by_sig[r["signature"]]) == 1], key=lambda r: -int(r["n_arg"]))[:3]
pick = [(sg, rs) for sg, rs in rec]
have = {sg for sg, _ in pick}
# ICE/IME/dCONJ 边界内的耐药岛(按结构类型去重)也进图: 这是『ICE 上带不带耐药基因』的直接图像
for sg, rs in by_sig.items():
    if sg not in have and any(r["in_element"] == "1" for r in rs):
        pick.append((sg, [r for r in rs if r["in_element"] == "1"] or rs))
        have.add(sg)
pick += [(r["signature"], [r]) for r in big if r["signature"] not in have]
chosen = []
for sg, rs in pick:
    rep = sorted(rs, key=lambda r: -(int(r["end"]) - int(r["start"])))[0]
    chosen.append((sg, rs, rep))
chosen.sort(key=lambda t: (int(t[2]["end"]) - int(t[2]["start"]) > 40000, -len(t[1]), -int(t[2]["n_arg"])))      # 先 <=40 kb(同一比例尺)再更大的
print("island rows:", len(chosen), "recurrent:", len(rec), "largest singletons:", len(big))
# 注释: Bakta GFF3 + ISEScan + intI
MGE = re.compile(r"transposase|integrase|recombinase|resolvase|\bIS\d+\b|insertion sequence|\bISS\w+|\bTn\d+|invertase", re.I)
XER = re.compile(r"\bXer[CD]\b|tyrosine recombinase Xer", re.I)


def bakta_names(acc):
    """Bakta 把 contig 改名成 contig_N(按输入顺序)。按 ice/replicon/<acc>.tsv 的顺序映射回原 ID, 并用序列长度逐条核对。"""
    reps = [l.rstrip("\n").split("\t") for l in open("%s/ice/replicon/%s.tsv" % (G, acc))]
    return {"contig_%d" % (i + 1): (r[0], int(r[1])) for i, r in enumerate(reps)}


def read_fna(acc):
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
    bm = bakta_names(acc)
    out = {}
    for k, v in d.items():
        orig, L = bm[k]
        assert len(v) == L, (acc, k, orig, len(v), L)
        out[orig] = v
    return out


COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
isl_rows, isl_genes, seqs = [], [], {}
mge_prod = collections.Counter()                                   # 被产物名关键词判成 MGE 的 CDS: 逐名列出, 供核对分类器精度
argrows = collections.defaultdict(list)
for a in arg:
    argrows[(a["accession"], a["contig"])].append(a)
strs = collections.defaultdict(list)
for r in tsv(G + "/amr/amrfinder_all.tsv"):
    if r["Type"] == "STRESS":
        strs[(r["Name"], r["Contig id"])].append((min(int(r["Start"]), int(r["Stop"])), max(int(r["Start"]), int(r["Stop"])), r["Element symbol"], r["Subtype"]))
for ci, (sg, rs, rep) in enumerate(chosen):
    acc, ctg, lo, hi = rep["accession"], rep["replicon"], int(rep["start"]), int(rep["end"])
    fna = read_fna(acc)[ctg]
    flip = int(rep["flip"])
    sub = fna[lo - 1:hi]
    L = len(sub)
    gff = []
    bm = bakta_names(acc)
    for line in open("%s/annot/%s/%s.gff3" % (G, acc, acc)):
        if line.startswith("#") or line.startswith(">"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[0] not in bm or bm[f[0]][0] != ctg or f[2] != "CDS":
            continue
        s_, e_ = int(f[3]), int(f[4])
        if e_ >= lo and s_ <= hi:
            at = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            gff.append(dict(s=s_, e=e_, strand=f[6], prod=at.get("product", ""), gene=at.get("gene", "")))
    ar = [(int(a["start"]), int(a["stop"]), a["symbol"], drug_group(a["drug_class"])) for a in argrows[(acc, ctg)] if a["group"] == "other AMR" and lo <= int(a["start"]) <= hi]
    st_ = [(s_, e_, sy, sb) for (s_, e_, sy, sb) in strs[(acc, ctg)] if lo <= s_ <= hi]
    el = sorted({(a["in_element"], a["in_element_type"]) for a in argrows[(acc, ctg)] if a["group"] == "other AMR" and lo <= int(a["start"]) <= hi and a["in_element"]})     # 岛内耐药基因所在的 ICE/IME 区域 id 与类型
    assert bool(el) == (rep["in_element"] == "1"), (acc, ctg, lo, hi, el, rep["in_element"])
    n_str = len(by_sig[sg])                                                         # 这个结构共有多少个岛 / 其中多少个落在 ICE 边界内
    n_ice = sum(1 for r_ in by_sig[sg] if r_["in_element"] == "1")
    is_ = [(a_, b_, r_["family"]) for r_ in tsv("%s/gi/isescan/%s/fna/%s.fna.tsv" % (G, acc, acc)) if r_["seqID"] == ctg for a_, b_ in [sorted((int(r_["isBegin"]), int(r_["isEnd"])))] if b_ >= lo and a_ <= hi]
    inn = []
    p = "%s/03_results/f4ctx/integron/%s/Results_Integron_Finder_%s/%s.integrons" % (V, acc, acc, acc)
    if os.path.exists(p):
        for line in open(p):
            f = line.rstrip("\n").split("\t")
            if len(f) > 10 and f[1] == ctg and f[7] == "protein" and f[8] == "intI" and f[10] in ("complete", "In0") and lo <= int(f[3]) <= hi:
                inn.append((int(f[3]), int(f[4])))

    def cvt(a, b):
        x0, x1 = a - lo, b - lo + 1
        if flip:
            x0, x1 = L - x1, L - x0
        return x0, x1

    feats = []
    for g in gff:
        cls = "other"
        label = ""
        ov = [x for x in ar if min(x[1], g["e"]) - max(x[0], g["s"]) > 0.5 * (g["e"] - g["s"])]
        ovs = [x for x in st_ if min(x[1], g["e"]) - max(x[0], g["s"]) > 0.5 * (g["e"] - g["s"])]
        if ov:
            cls, label = "ARG:" + ov[0][3], ov[0][2]
        elif ovs:
            cls, label = "STRESS", ovs[0][2]
        elif MGE.search(g["prod"]) and not XER.search(g["prod"]):
            cls, label = "MGE", ""
            mge_prod[g["prod"]] += 1
        if any(min(b_, g["e"]) - max(a_, g["s"]) > 0.5 * (g["e"] - g["s"]) for a_, b_ in inn):
            cls, label = "intI", "intI"
        x0, x1 = cvt(g["s"], g["e"])
        strand = g["strand"] if not flip else ("-" if g["strand"] == "+" else "+")
        feats.append(dict(row=ci, start=x0, end=x1, strand=strand, cls=cls, label=label, typ="cds"))
    for a_, b_, fam in is_:
        x0, x1 = cvt(max(a_, lo), min(b_, hi))
        feats.append(dict(row=ci, start=x0, end=x1, strand="+", cls="IS", label=fam, typ="IS"))
    isl_genes += feats
    seq = sub if not flip else sub[::-1].translate(COMP)
    seqs[ci] = seq
    sp = collections.Counter(r["species"].replace("Shewanella ", "S. ") for r in rs)
    isl_rows.append(dict(row=ci, signature=sg, n_islands=len(rs), n_arg=int(rep["n_arg"]), location=rep["location"], species=";".join("%s:%d" % kv for kv in sp.most_common(3)), accession=acc, replicon=ctg,
                         length=L, in_element=rep["in_element"], genes=rep["genes"], big=int(L > 40000), has_intI=rep["has_intI"],
                         element=";".join(e for e, _ in el), element_type=";".join(sorted({t for _, t in el})), n_structure=n_str, n_in_element=n_ice))
for r_ in isl_rows:                                   # S4 = 没有任何岛落在 ICE 边界内的结构; S5 = 该结构的所有岛都落在 ICE 边界内(图 S4 / S5 的分界靠这条核验, 不靠肉眼)
    assert (r_["n_in_element"] == r_["n_structure"]) if r_["in_element"] == "1" else (r_["n_in_element"] == 0), r_
# 相邻行 blastn
links = []
for i in range(len(isl_rows) - 1):
    if isl_rows[i]["big"] != isl_rows[i + 1]["big"]:
        continue
    qf, sf = OUT + "/_q.fna", OUT + "/_s.fna"
    open(qf, "w").write(">a\n%s\n" % seqs[i])
    open(sf, "w").write(">b\n%s\n" % seqs[i + 1])
    out = subprocess.run([BLASTN, "-query", qf, "-subject", sf, "-evalue", "1e-10", "-outfmt", "6 qstart qend sstart send pident length", "-max_hsps", "30"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True).stdout
    for line in out.strip().split("\n"):
        if not line:
            continue
        qs, qe, ss, se, pid, ln = line.split("\t")
        if int(ln) >= 300 and float(pid) >= 80:
            links.append(dict(row_a=i, row_b=i + 1, a0=int(qs), a1=int(qe), b0=int(ss), b1=int(se), pid=float(pid), length=int(ln)))
for fn in (OUT + "/_q.fna", OUT + "/_s.fna"):
    if os.path.exists(fn):
        os.remove(fn)
wr("isl_rows.tsv", isl_rows, ["row", "signature", "n_islands", "n_arg", "location", "species", "accession", "replicon", "length", "in_element", "genes", "big", "has_intI", "element", "element_type", "n_structure", "n_in_element"])
wr("isl_genes.tsv", isl_genes, ["row", "start", "end", "strand", "cls", "label", "typ"])
with open(OUT + "/mge_audit.tsv", "w") as fh:
    fh.write("product\tn_cds\n")
    for k_, v_ in sorted(mge_prod.items(), key=lambda kv: (-kv[1], kv[0])):
        fh.write("%s\t%d\n" % (k_, v_))
wr("isl_links.tsv", links, ["row_a", "row_b", "a0", "a1", "b0", "b1", "pid", "length"])
# ── v20: F5 d 的行选择与同源带 —— 家族 2(floR · sul2 · aph(3'')-Ib · aph(6)-Id)的代表岛里长度 <= 15 kb 者(同一比例尺), 质粒岛在前、其后按岛数再按长度;
#    选法写成规则, 不手写行号; 相邻行 blastn(与上面同一参数)。F4 a 已经画了带 blaNDM-1 的岛, 这里不再重复画 ──
FAM2 = {"floR", "sul2", "aph(3'')-Ib", "aph(6)-Id"}
pick_d = sorted([r for r in isl_rows if FAM2 <= set(r["genes"].split(";")) and int(r["length"]) <= 15000], key=lambda r: (r["location"] != "plasmid", -int(r["n_islands"]), int(r["length"]), int(r["row"])))
F5D_PICK = [int(r["row"]) for r in pick_d]
assert 3 <= len(F5D_PICK) <= 4, F5D_PICK
links_d = []
for a_, b_ in zip(F5D_PICK[:-1], F5D_PICK[1:]):
    qf, sf = OUT + "/_q.fna", OUT + "/_s.fna"
    open(qf, "w").write(">a\n%s\n" % seqs[a_])
    open(sf, "w").write(">b\n%s\n" % seqs[b_])
    out = subprocess.run([BLASTN, "-query", qf, "-subject", sf, "-evalue", "1e-10", "-outfmt", "6 qstart qend sstart send pident length", "-max_hsps", "30"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True).stdout
    for line in out.strip().split("\n"):
        if not line:
            continue
        qs, qe, ss, se, pid, ln = line.split("\t")
        if int(ln) >= 300 and float(pid) >= 80:
            links_d.append(dict(row_a=a_, row_b=b_, a0=int(qs), a1=int(qe), b0=int(ss), b1=int(se), pid=float(pid), length=int(ln)))
for fn in (OUT + "/_q.fna", OUT + "/_s.fna"):
    if os.path.exists(fn):
        os.remove(fn)
wr("isl_links_d.tsv", links_d, ["row_a", "row_b", "a0", "a1", "b0", "b1", "pid", "length"])
with open(OUT + "/isl_pick_d.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("pos\trow\n")
    for k_, r_ in enumerate(F5D_PICK):
        fh.write("%d\t%d\n" % (k_, r_))
stats = dict(sig_skipped={"%s|%s" % k: v for k, v in n_sig_skipped.items()}, n_rows=len(rows_out), n_acquired_symbols=len({a["symbol"] for a in arg if a["group"] == "other AMR"}), n_other_symbols=n_other_sym, min_row_cds=MINROW,
             n_islands=len(isl), n_sv_islands=len(by_sig), n_isl_rows=len(isl_rows), n_isl_links=len(links), locus_types=len(loc_counts), locus_windows=sum(loc_counts))
json.dump(stats, open(OUT + "/stats.json", "w"), indent=1)
print(json.dumps(stats))
for r in isl_rows:
    print(r["row"], r["n_islands"], r["n_arg"], r["location"], r["species"], r["length"], r["signature"][:100])
