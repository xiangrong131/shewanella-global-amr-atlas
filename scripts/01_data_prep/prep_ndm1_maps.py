#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v20 · F4 a 的线性基因图数据: 每类 blaNDM 结构(n >= MIN_TYPE 个基因组)的代表窗口 + 它最近的 PLSDB 质粒区段, 成对排行, 相邻两行 blastn 同源带。
INPUT : 03_results/f_ndm1/sv/{sv_types.tsv, ndm_feats.tsv, ref_regions.tsv, ref_regions.fna, rep_windows.fna, bakta_ref/ref.tsv, isescan_ref/ref_regions.fna.tsv, amr_ref.tsv} · windows/windows.tsv
OUTPUT: 03_results/f_ndm1/maps/{rows.tsv, genes.tsv, links.tsv, maps_stats.json}

坐标一律取「相对 blaNDM 起点的位置(bp)」, 画图时所有行按 blaNDM 起点对齐成一列; 窗口为 blaNDM ± 10 kb, 参考区段超出的部分截掉。
入选规则(预先定): 类型的窗口数 >= MIN_TYPE(=8; 第 5 与第 6 名之间 8 与 3 不并列)。参考行的耐药基因 / 消毒剂 / 金属标签来自对区段跑的 AMRFinderPlus(同一命令 -n --plus), 与 Shewanella 行同一把尺子。
"""
import collections, csv, json, os, re, subprocess

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
N = V + "/03_results/f_ndm1"
S = N + "/sv"
OUT = N + "/maps"
os.makedirs(OUT, exist_ok=True)
import sys
sys.path.insert(0, V + "/05_scripts")
from vstyle import drug_group   # noqa: E402
BLASTN = "${CONDA_PREFIX:-/opt/conda}/bin/blastn"
MIN_TYPE, HALF = 8, 10000
MGE = re.compile(r"transposase|integrase|recombinase|resolvase|\bIS\d+\b|insertion sequence|\bISS\w+|\bTn\d+|invertase|IS, phage", re.I)
XER = re.compile(r"\bXer[CD]\b|tyrosine recombinase Xer", re.I)


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_fa(p):
    d, cur = {}, None
    for line in open(p):
        if line.startswith(">"):
            cur = line[1:].split()[0]
            d[cur] = []
        else:
            d[cur].append(line.strip())
    return {k: "".join(v) for k, v in d.items()}


types = [t for t in tsv(S + "/sv_types.tsv") if int(t["n_genomes"]) >= MIN_TYPE]
allt = tsv(S + "/sv_types.tsv")
assert 3 <= len(types) <= 8 and (len(types) == len(allt) or int(allt[len(types)]["n_genomes"]) < MIN_TYPE)
refs = {r["type_id"]: r for r in tsv(S + "/ref_regions.tsv")}
mob = {r["sample_id"].split()[0]: r for r in tsv(N + "/mobtyper.tsv")}                  # 最近质粒的 MOB-typer 分型(run_mobtyper_ndm1.sh)


def rep_label(acc):
    """复制子型标签: 取 Inc 型(不取 rep_cluster_*)前两个; 没有 Inc 型就写 no Inc type。"""
    incs = list(dict.fromkeys(x for x in mob[acc]["rep_type(s)"].split(",") if x.startswith("Inc")))
    return "/".join(incs[:2]) if incs else "no Inc type"


types = [t for t in tsv(S + "/sv_types.tsv") if int(t["n_genomes"]) >= MIN_TYPE]
allt = tsv(S + "/sv_types.tsv")
assert 3 <= len(types) <= 8 and (len(types) == len(allt) or int(allt[len(types)]["n_genomes"]) < MIN_TYPE)
refs = {r["type_id"]: r for r in tsv(S + "/ref_regions.tsv")}
mob = {r["sample_id"].split()[0]: r for r in tsv(N + "/mobtyper.tsv")}                  # 最近质粒的 MOB-typer 分型(run_mobtyper_ndm1.sh)


def rep_label(acc):
    """复制子型标签: 取 Inc 型(不取 rep_cluster_*)前两个; 没有 Inc 型就写 no Inc type。"""
    incs = [x for x in mob[acc]["rep_type(s)"].split(",") if x.startswith("Inc")]
    return "/".join(dict.fromkeys(incs).keys().__iter__().__class__ and list(dict.fromkeys(incs))[:2]) if incs else "no Inc type"

wins = {w["wid"]: w for w in tsv(N + "/windows/windows.tsv")}
feat = collections.defaultdict(list)
for f in tsv(S + "/ndm_feats.tsv"):
    feat[f["wid"]].append(f)
wseq, rseq = read_fa(S + "/rep_windows.fna"), read_fa(S + "/ref_regions.fna")
import hashlib
_md5 = hashlib.md5(open(S + "/ref_regions.fna", "rb").read()).hexdigest()
assert open(S + "/ref_annotation_input.md5").read().strip() == _md5, "参考区段的 Bakta / ISEScan / AMRFinder 产物不是对当前 ref_regions.fna 跑的(重跑 run_bakta_ndm1_ref.sh): 缓存的长任务产物会静默过期"
# ── 参考区段的 Bakta / ISEScan / AMRFinder ──
ref_ids = list(rseq)                                  # Bakta 的 contig_N 按输入顺序
rb = collections.defaultdict(list)
for line in open(S + "/bakta_ref/ref.tsv"):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 8:
        continue
    rid = ref_ids[int(f[0].split("_")[1]) - 1]
    rb[rid].append(dict(st=int(f[2]), en=int(f[3]), strand=f[4], typ=f[1], gene=f[6], prod=f[7]))
ris = collections.defaultdict(list)
isp = S + "/isescan_ref/ref_regions.fna.tsv"
for r in tsv(isp):
    a, b = sorted((int(r["isBegin"]), int(r["isEnd"])))
    ris[r["seqID"]].append((a, b, r["family"]))
ramr = collections.defaultdict(list)
for r in tsv(S + "/amr_ref.tsv"):
    ramr[r["Contig id"]].append((int(r["Start"]), int(r["Stop"]), r["Element symbol"], r["Type"], drug_group(r["Class"]) if r["Type"] == "AMR" else "STRESS"))


def ref_feats(rid):
    out = []
    for f in sorted(rb[rid], key=lambda x: (x["st"], x["en"])):
        if f["typ"] != "cds":
            continue
        cls, lab = "other", ""
        ov = [h for h in ramr[rid] if min(h[1], f["en"]) - max(h[0], f["st"]) > 0.5 * (f["en"] - f["st"])]
        if ov:
            h = ov[0]
            cls, lab = ("ARG:" + h[4], h[2]) if h[3] == "AMR" else ("STRESS", h[2])
        elif re.search(r"integron integrase IntI|^intI1$", f["prod"] + "|" + f["gene"]):
            cls, lab = "intI", "intI1"
        elif MGE.search(f["prod"]) and not XER.search(f["prod"]):
            cls = "MGE"
        out.append(dict(start=f["st"], end=f["en"], strand=f["strand"], cls=cls, label=lab, typ="cds"))
    for a, b, fam in ris.get(rid, []):
        out.append(dict(start=a, end=b, strand="+", cls="IS", label=fam, typ="IS"))
    return out


rows, genes, links, seq_for_blast = [], [], [], {}
for ti, t in enumerate(types):
    wid = t["rep_wid"]
    w = wins[wid]
    tid = "T%02d" % (allt.index(t) + 1)
    ref = refs[tid]
    # ── Shewanella 代表行: 相对 blaNDM 起点 ──
    g0 = int(w["gene_lo"])
    wf = [dict(start=int(f["start"]) - g0, end=int(f["end"]) - g0, strand=f["strand"], cls=f["cls"], label=f["label"], typ=("IS" if f["typ"] == "IS" else "cds")) for f in feat[wid]
          if f["typ"] in ("cds", "IS")]
    L = int(w["length"])
    ra = 2 * ti
    rows.append(dict(row=ra, kind="shewanella", type_id=tid, sv=t["sv"], n_genomes=t["n_genomes"], n_projects=t["n_projects"], n_species=t["n_species"], accession=t["rep_accession"], species=w["species"],
                     level=w["level"], x_lo=1 - g0, x_hi=L - g0, left_trunc=w["left_trunc"], right_trunc=w["right_trunc"], plasmid="", genus="", pid="", cov="", length=L, rep=""))
    # ── 参考行 ──
    rid = ref["ref"]
    ndm = [h for h in ramr[rid] if h[2].startswith("blaNDM")]
    assert len(ndm) >= 1, rid
    # 区段里可能有不止一个 blaNDM(串联): 取与代表窗口里 blaNDM 周围最像的那个 —— 这里取离区段中点最近者(区段是以基因 HSP 为核心合并的)
    mid = len(rseq[rid]) / 2.0
    nd = min(ndm, key=lambda h: abs((h[0] + h[1]) / 2.0 - mid))
    g1 = nd[0]
    rf = [dict(start=f["start"] - g1, end=f["end"] - g1, strand=f["strand"], cls=f["cls"], label=f["label"], typ=f["typ"]) for f in ref_feats(rid)]
    # 截到与窗口同样的范围(blaNDM ± HALF)
    lo, hi = -HALF, (nd[1] - nd[0]) + HALF
    rf = [f for f in rf if f["end"] >= lo and f["start"] <= hi]
    RL = len(rseq[rid])
    rows.append(dict(row=ra + 1, kind="plsdb", type_id=tid, sv=t["sv"], n_genomes="", n_projects="", n_species="", accession=ref["plasmid"], species=ref["species"], level="", x_lo=max(1 - g1, lo),
                     x_hi=min(RL - g1, hi), left_trunc="0", right_trunc="0", plasmid=ref["plasmid"], genus=ref["genus"], pid=ref["best_pid"], cov=ref["best_cov"], length=RL, rep=rep_label(ref["plasmid"])))
    for f in wf:
        genes.append(dict(row=ra, **f))
    for f in rf:
        genes.append(dict(row=ra + 1, **f))
    seq_for_blast[ra] = (wseq["T%02d" % (allt.index(t) + 1)], g0)
    seq_for_blast[ra + 1] = (rseq[rid], g1)
# ── 同源带: 每对(Shewanella 行, 其参考行) ──
for ti in range(len(types)):
    ra = 2 * ti
    qf, sf = OUT + "/_q.fna", OUT + "/_s.fna"
    open(qf, "w").write(">a\n%s\n" % seq_for_blast[ra][0])
    open(sf, "w").write(">b\n%s\n" % seq_for_blast[ra + 1][0])
    out = subprocess.run([BLASTN, "-query", qf, "-subject", sf, "-evalue", "1e-10", "-dust", "no", "-outfmt", "6 qstart qend sstart send pident length", "-max_hsps", "60"],
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True).stdout
    g0, g1 = seq_for_blast[ra][1], seq_for_blast[ra + 1][1]
    for line in out.strip().split("\n"):
        if not line:
            continue
        qs, qe, ss, se, pid, ln = line.split("\t")
        qs, qe, ss, se, ln, pid = int(qs), int(qe), int(ss), int(se), int(ln), float(pid)
        if ss > se or ln < 300 or pid < 90.0:
            continue
        links.append(dict(row_a=ra, row_b=ra + 1, a0=qs - g0, a1=qe - g0, b0=ss - g1, b1=se - g1, pid=pid, length=ln))
for fn in (OUT + "/_q.fna", OUT + "/_s.fna"):
    if os.path.exists(fn):
        os.remove(fn)


def wr(name, rs, cols):
    with open(OUT + "/" + name, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for x in rs:
            fh.write("\t".join(("%.4f" % x[c]) if isinstance(x[c], float) else str(x[c]) for c in cols) + "\n")


wr("rows.tsv", rows, ["row", "kind", "type_id", "sv", "n_genomes", "n_projects", "n_species", "accession", "species", "level", "x_lo", "x_hi", "left_trunc", "right_trunc", "plasmid", "genus", "pid", "cov", "length", "rep"])
wr("genes.tsv", genes, ["row", "start", "end", "strand", "cls", "label", "typ"])
wr("links.tsv", links, ["row_a", "row_b", "a0", "a1", "b0", "b1", "pid", "length"])
stats = dict(n_types_drawn=len(types), n_rows=len(rows), n_genes=len(genes), n_links=len(links), min_type=MIN_TYPE, half=HALF, types=[t["sv"] for t in types],
             drawn_genomes=sum(int(t["n_genomes"]) for t in types), all_genomes=sum(int(t["n_genomes"]) for t in allt))
json.dump(stats, open(OUT + "/maps_stats.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(stats, ensure_ascii=False))
for r in rows:
    print(r["row"], r["kind"], r["type_id"], r["sv"], r["accession"], r["x_lo"], r["x_hi"], "trunc", r["left_trunc"], r["right_trunc"])
