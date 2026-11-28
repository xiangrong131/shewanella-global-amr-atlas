#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v20 · blaNDM 遗传环境的结构类型(SV)与每类代表窗口的最近 PLSDB 质粒区段。
INPUT : 03_results/f_ndm1/windows/{windows.tsv, bakta/win.tsv, isescan/ids.fna.tsv, ids.fna} · amr/amrfinder_all.tsv(AMR / STRESS 命中) · 03_results/f_ndm1/{win_plsdb.tsv, plsdb_raw.tsv}
        · PLSDB sequences.fasta(+.fai)
OUTPUT: 03_results/f_ndm1/sv/{sv_windows.tsv, sv_types.tsv, ndm_feats.tsv, mge_audit.tsv, rep_windows.fna, ref_regions.fna, ref_regions.tsv, sv_stats.json}

SV = (U, D): U = blaNDM 左侧最近的有名成分(aph(3')-VI / 整合子骨架或盒式耐药基因 / IS / 无 = contig 在此断开),
             D = ble 右侧最近的有名成分(trpF 模块 / IS / 耐药基因 / 无)。按注释定义结构, 不按序列聚类(同源带只用来画)。
草图装配里 blaNDM 多落在 3–7 kb 的小 contig 上(窗口两端都被截断), 所以 U / D 为「无」只表示 contig 在此断开, 不表示那里没有别的东西; 每个类型都报「窗口两端都不被截」的个数。
每类代表 = 优先两端都不被截、其次最长、其次完整基因组、最后登记号最小(确定性)。
代表窗口的最近 PLSDB 质粒区段 = win_plsdb.tsv 的最佳质粒(覆盖最大 → 一致度最高 → 登记号最小)里覆盖 blaNDM 基因的那段 HSP 合并区间, 朝向取与窗口同向。
MGE 判定用产物名关键词(记忆 feedback_keyword_classifier_precision_audit): 被判成 MGE 的全部产物名逐条写进 mge_audit.tsv 供人审。
"""
import collections, csv, json, os, re, sys

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
N = V + "/03_results/f_ndm1"
W = N + "/windows"
OUT = N + "/sv"
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, V + "/05_scripts")
from vstyle import drug_group   # noqa: E402
FAI = "${HOME}/database/plasmid_db/01_plsdb/sequences.fasta"
MINID = 95.0
COMP = str.maketrans("ACGTacgtNnRYKMSWBDHVrykmswbdhv", "TGCAtgcaNnYRMKSWVHDByrmkswvhdb")
MGE = re.compile(r"transposase|integrase|recombinase|resolvase|\bIS\d+\b|insertion sequence|\bISS\w+|\bTn\d+|invertase|IS, phage", re.I)
XER = re.compile(r"\bXer[CD]\b|tyrosine recombinase Xer", re.I)
MODULE = [("trpF", re.compile(r"phosphoribosyl\)anthranilate isomerase", re.I)), ("dsbD", re.compile(r"DsbD|DsbC", re.I)), ("cutA", re.compile(r"Periplasmic divalent cation", re.I)),
          ("groES", re.compile(r"GroES", re.I))]


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def rc(s):
    return s.translate(COMP)[::-1]


wins = tsv(W + "/windows.tsv")
meta = {w["wid"]: w for w in wins}
# ── Bakta ──
feats = collections.defaultdict(list)
for line in open(W + "/bakta/win.tsv"):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 8:
        continue
    seq, typ, st, en, strand, lt, gene, prod = f[:8]
    wid = "N%04d" % int(seq.split("_")[1])
    feats[wid].append(dict(st=int(st), en=int(en), strand=strand, typ=typ, gene=gene, prod=prod))
# ── ISEScan ──
ISW = collections.defaultdict(list)
for r in tsv(W + "/isescan/ids.fna.tsv"):
    a, b = sorted((int(r["isBegin"]), int(r["isEnd"])))
    ISW[r["seqID"]].append((a, b, r["family"]))
# ── AMRFinder(同 contig 上落在窗口内的 AMR / STRESS 命中, 转窗口坐标) ──
amr_by = collections.defaultdict(list)
for r in tsv(G + "/amr/amrfinder_all.tsv"):
    if r["Type"] in ("AMR", "STRESS"):
        amr_by[(r["Name"], r["Contig id"])].append(r)


def to_win(m, p):
    lo, hi, orient = int(m["lo"]), int(m["hi"]), m["orient"]
    return p - lo + 1 if orient == "+" else hi - p + 1


rows, all_feats, mge_audit = [], [], collections.Counter()
for w in wins:
    wid = w["wid"]
    L = int(w["length"])
    lo, hi = int(w["lo"]), int(w["hi"])
    labs = []
    hits = []
    for r in amr_by.get((w["accession"], w["contig"]), []):
        s_, e_ = sorted((int(r["Start"]), int(r["Stop"])))
        if e_ < lo or s_ > hi:
            continue
        a, b = sorted((to_win(w, s_), to_win(w, e_)))
        hits.append((a, b, r["Element symbol"], r["Type"], drug_group(r["Class"]) if r["Type"] == "AMR" else "STRESS"))
    for f in sorted(feats[wid], key=lambda x: (x["st"], x["en"])):
        cls, lab, tok = "other", "", ""
        if f["typ"] == "cds":
            ov = [h for h in hits if min(h[1], f["en"]) - max(h[0], f["st"]) > 0.5 * (f["en"] - f["st"])]
            if ov:
                h = ov[0]
                cls, lab = ("ARG:" + h[4], h[2]) if h[3] == "AMR" else ("STRESS", h[2])
                tok = "NDM" if h[2].startswith("blaNDM") else h[2]
            elif re.search(r"integron integrase IntI|^intI1$", f["prod"] + "|" + f["gene"]):
                cls, lab, tok = "intI", "intI1", "intI1"
            elif MGE.search(f["prod"]) and not XER.search(f["prod"]):
                cls, tok = "MGE", "IS"
                mge_audit[f["prod"]] += 1
            else:
                for nm, rx in MODULE:
                    if rx.search(f["prod"]):
                        tok = nm
                        break
        all_feats.append(dict(wid=wid, start=f["st"], end=f["en"], strand=f["strand"], cls=cls, label=lab, typ=f["typ"], tok=tok, product=f["prod"][:80]))
    for a, b, fam in ISW.get(wid, []):
        all_feats.append(dict(wid=wid, start=a, end=b, strand="+", cls="IS", label=fam, typ="IS", tok="", product="ISEScan " + fam))
    # 类型: U / D
    ft = sorted([x for x in all_feats if x["wid"] == wid and x["tok"]], key=lambda x: (x["start"], x["end"]))
    ndm = [x for x in ft if x["tok"] == "NDM"]
    assert len(ndm) == 1, (wid, len(ndm))
    c = (ndm[0]["start"] + ndm[0]["end"]) / 2.0
    ble = [x for x in ft if x["tok"] == "ble"]
    assert len(ble) == 1, (wid, "ble", len(ble))
    left = [x for x in ft if (x["start"] + x["end"]) / 2.0 < c]
    right = [x for x in ft if (x["start"] + x["end"]) / 2.0 > (ble[0]["start"] + ble[0]["end"]) / 2.0]
    ARGS_TOK = lambda t: t not in ("NDM", "ble", "IS", "trpF", "dsbD", "cutA", "groES", "")
    if not left:
        U = "end"
    else:
        t0 = left[-1]["tok"]
        U = "aph(3')-VI" if t0 == "aph(3')-VI" else ("IS" if t0 == "IS" else "ARG/integron")
    if not right:
        D = "end"
    else:
        t1 = right[0]["tok"]
        D = "trpF module" if t1 in ("trpF", "dsbD", "cutA", "groES") else ("IS" if t1 == "IS" else "ARG/integron")
    tokens_all = [x["tok"] for x in ft]
    rows.append(dict(wid=wid, accession=w["accession"], species=w["species"], project=w["project"], level=w["level"], length=L, left_trunc=w["left_trunc"], right_trunc=w["right_trunc"],
                     U=U, D=D, sv="%s | %s" % (U, D), has_sul1=int("sul1" in tokens_all), has_intI1=int("intI1" in tokens_all), has_aph=int("aph(3')-VI" in tokens_all), has_trpF=int("trpF" in tokens_all),
                     n_arg=len({x["label"] for x in all_feats if x["wid"] == wid and x["cls"].startswith("ARG:")}),
                     args=";".join(sorted({x["label"] for x in all_feats if x["wid"] == wid and x["cls"].startswith("ARG:") and not x["label"].startswith("blaNDM")})),
                     is_families=";".join(sorted({x["label"] for x in all_feats if x["wid"] == wid and x["typ"] == "IS"}))))
# ── 类型汇总 ──
by = collections.defaultdict(list)
for r in rows:
    by[r["sv"]].append(r)
LV = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}
types = []
for k, rs in sorted(by.items(), key=lambda kv: (-len(kv[1]), kv[0])):
    full = [r for r in rs if not int(r["left_trunc"]) and not int(r["right_trunc"])]
    rep = sorted(rs, key=lambda r: (0 if r in full else 1, -r["length"], LV.get(r["level"], 9), r["accession"]))[0]
    sp = collections.Counter(r["species"].replace("Shewanella ", "S. ") for r in rs)
    pj = collections.Counter(r["project"] for r in rs)
    types.append(dict(sv=k, U=rs[0]["U"], D=rs[0]["D"], n_genomes=len(rs), n_projects=len(pj), top_project=pj.most_common(1)[0][0], top_project_n=pj.most_common(1)[0][1], n_species=len(sp),
                      species=";".join("%s:%d" % kv for kv in sp.most_common(5)), n_untruncated=len(full), n_complete=sum(1 for r in rs if r["level"] == "Complete Genome"),
                      n_sul1_or_intI1=sum(1 for r in rs if r["has_sul1"] or r["has_intI1"]), n_trpF=sum(r["has_trpF"] for r in rs), rep_wid=rep["wid"], rep_accession=rep["accession"], rep_length=rep["length"]))
for r in rows:
    r["sv_rank"] = [t["sv"] for t in types].index(r["sv"]) + 1
cols = ["wid", "accession", "species", "project", "level", "length", "left_trunc", "right_trunc", "U", "D", "sv", "sv_rank", "has_sul1", "has_intI1", "has_aph", "has_trpF", "n_arg", "args", "is_families"]
with open(OUT + "/sv_windows.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")
tcols = ["sv", "U", "D", "n_genomes", "n_projects", "top_project", "top_project_n", "n_species", "species", "n_untruncated", "n_complete", "n_sul1_or_intI1", "n_trpF", "rep_wid", "rep_accession", "rep_length"]
with open(OUT + "/sv_types.tsv", "w") as fh:
    fh.write("\t".join(tcols) + "\n")
    for t in types:
        fh.write("\t".join(str(t[c]) for c in tcols) + "\n")
fcols = ["wid", "start", "end", "strand", "cls", "label", "typ", "tok", "product"]
with open(OUT + "/ndm_feats.tsv", "w") as fh:
    fh.write("\t".join(fcols) + "\n")
    for x in all_feats:
        fh.write("\t".join(str(x[c]) for c in fcols) + "\n")
with open(OUT + "/mge_audit.tsv", "w") as fh:
    fh.write("product\tn_cds\n")
    for p_, n_ in sorted(mge_audit.items(), key=lambda kv: (-kv[1], kv[0])):
        fh.write("%s\t%d\n" % (p_, n_))
# ── 代表窗口序列 + 最近 PLSDB 质粒区段 ──
seqs, cur = {}, None
for line in open(W + "/ids.fna"):
    if line.startswith(">"):
        cur = line[1:].strip()
        seqs[cur] = []
    else:
        seqs[cur].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
plsdb = {r["wid"]: r for r in tsv(N + "/win_plsdb.tsv")}
fai = {}
for line in open(FAI + ".fai"):
    f = line.split("\t")
    fai[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))


def fetch(a, lo=None, hi=None):
    ln, off, lb, lw = fai[a]
    with open(FAI, "rb") as fin:
        fin.seek(off)
        nbytes = ln + (ln // lb) * (lw - lb) + (lw - lb)
        s = fin.read(nbytes).decode().replace("\n", "").replace("\r", "")[:ln]
    return s if lo is None else s[lo - 1:hi]


hsp = collections.defaultdict(list)
need = {t["rep_wid"]: plsdb[t["rep_wid"]]["best_acc"] for t in types if plsdb[t["rep_wid"]]["best_acc"]}
for line in open(N + "/plsdb_raw.tsv"):
    q, s, pid, aln, qs, qe, ss, se, ev, bs, sl = line.rstrip("\n").split("\t")
    if q in need and need[q] == s and float(pid) >= MINID:
        hsp[q].append((int(qs), int(qe), int(ss), int(se), float(pid), int(aln)))
reg_rows = []
with open(OUT + "/rep_windows.fna", "w") as fo, open(OUT + "/ref_regions.fna", "w") as fr:
    for i, t in enumerate(types):
        q = t["rep_wid"]
        w = meta[q]
        fo.write(">%s\n%s\n" % ("T%02d" % (i + 1), seqs[q]))
        if q not in hsp:
            continue
        gl, gh = int(w["gene_lo"]), int(w["gene_hi"])
        g_h = [h for h in hsp[q] if min(h[1], gh) - max(h[0], gl) >= 0.5 * (gh - gl)]
        if not g_h:
            continue
        gref = max(g_h, key=lambda h: (h[5], h[4]))
        minus = gref[2] > gref[3]
        # 与基因 HSP 同向的 HSP 里, 在质粒上与基因 HSP 相距 <= 窗口长度的, 取合并区间
        same = [h for h in hsp[q] if (h[2] > h[3]) == minus]
        sl_ = [(min(h[2], h[3]), max(h[2], h[3])) for h in same]
        glo, ghi = min(gref[2], gref[3]), max(gref[2], gref[3])
        near = [(a, b) for a, b in sl_ if a <= ghi + int(w["length"]) and b >= glo - int(w["length"])]
        a0, b0 = min(a for a, _ in near), max(b for _, b in near)
        seq = fetch(plsdb[q]["best_acc"], a0, b0)
        if minus:
            seq = rc(seq)
        name = "R%02d" % (i + 1)
        fr.write(">%s\n%s\n" % (name, seq))
        reg_rows.append(dict(ref="R%02d" % (i + 1), type_id="T%02d" % (i + 1), sv=t["sv"], rep_wid=q, plasmid=plsdb[q]["best_acc"], genus=plsdb[q]["best_genus"], species=plsdb[q]["best_species"],
                             plasmid_len=plsdb[q]["best_len"], start=a0, end=b0, minus=int(minus), length=len(seq), best_cov=plsdb[q]["best_cov"], best_pid=plsdb[q]["best_pid"]))
rcols = ["ref", "type_id", "sv", "rep_wid", "plasmid", "genus", "species", "plasmid_len", "start", "end", "minus", "length", "best_cov", "best_pid"]
with open(OUT + "/ref_regions.tsv", "w") as fh:
    fh.write("\t".join(rcols) + "\n")
    for r in reg_rows:
        fh.write("\t".join(str(r[c]) for c in rcols) + "\n")
stats = dict(n_windows=len(rows), n_types=len(types), n_untruncated=sum(1 for r in rows if not int(r["left_trunc"]) and not int(r["right_trunc"])),
             n_sul1_or_intI1=sum(1 for r in rows if r["has_sul1"] or r["has_intI1"]), n_aph=sum(r["has_aph"] for r in rows), n_trpF=sum(r["has_trpF"] for r in rows),
             n_mge_cds=sum(mge_audit.values()), n_mge_product_names=len(mge_audit), n_ref_regions=len(reg_rows),
             by_U=dict(collections.Counter(r["U"] for r in rows)), by_D=dict(collections.Counter(r["D"] for r in rows)))
json.dump(stats, open(OUT + "/sv_stats.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(stats, ensure_ascii=False))
for t in types:
    print("%-34s n=%2d proj=%2d (top %s %d) sp=%d untrunc=%d complete=%d  rep=%s %s %d bp" % (t["sv"], t["n_genomes"], t["n_projects"], t["top_project"], t["top_project_n"], t["n_species"], t["n_untruncated"], t["n_complete"], t["rep_wid"], t["rep_accession"], t["rep_length"]))
