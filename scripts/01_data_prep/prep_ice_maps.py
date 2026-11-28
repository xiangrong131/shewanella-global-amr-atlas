#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
带耐药岛的 ICE 的整元件比较图: 6 个不同 ICE 的整段(80–130 kb)基因排布、骨架模块(整合酶 · 松弛酶 · T4SS 接合模块)与耐药货舱, 相邻行之间的同源带。
INPUT : 03_results/f4fig/isl_rows.tsv(in_element=1 的岛所在的 ICE) · v10 evidence/mobile/bounded_regions_99.tsv(区域边界) · annot/<acc>/<acc>.gff3(Bakta) · gi/fna/<acc>.fna ·
        gi/isescan/<acc>/fna/<acc>.fna.tsv · 03_results/f4ctx/arg_context.tsv(耐药 CDS 的药物类别) · 03_results/f4net/isl_nodes.tsv(岛所在的相似网络社区)
OUTPUT: 03_results/f5ice/{ice_rows.tsv, ice_genes.tsv, ice_links.tsv, ice_regions.fna, ice_stats.json}

问题(用户 2026-10-01: 「OXA-48 是否在特殊的遗传元件上? ICE?」的另一半): 耐药基因进过 ICE 的少数几例, 是同一个 ICE 骨架上装了不同的货舱吗? 货舱落在骨架的哪个位置?
行 = 一个 ICE 区域(v10 区域目录的边界; 跨原点的区域按展开后的坐标); 行方向统一: 整合酶(最长的『integrase』CDS)靠左, 否则整行翻转(序列取反向互补, 基因链向同步翻转)。
基因类(互斥): 整合酶 · 松弛酶(relaxase/MOB)· T4SS 接合模块(conjugal transfer / type IV secretion / Tra·Trb·Vir 蛋白 / coupling protein)· 耐药(AMRFinderPlus, 按药物类别)· IS(ISEScan 区间)· 整合子整合酶 intI · 其它 CDS。
产物名关键词分类, 命中的全部产物名逐条写进 ice_stats.json 里供人审(与 mge_audit.tsv 同一做法)。同源带: 相邻行 blastn(>= 85% 一致、>= 500 bp)。
"""
import collections, csv, json, os, re, subprocess, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sigcore import bakta_map

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
V10 = G + "/GigaScience_revision_v10_20260930"
OUT = V + "/03_results/f5ice"
BLASTN = "${CONDA_PREFIX:-/opt/conda}/bin/blastn"
os.makedirs(OUT, exist_ok=True)
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
INT_RX = re.compile(r"integrase", re.I)
INTI_RX = re.compile(r"integron integrase|class 1 integron|\bIntI\b", re.I)
RELAX_RX = re.compile(r"relaxase|\bMOB[A-Z]?\b|TraI\b|conjugative relaxase", re.I)
T4_RX = re.compile(r"conjugal transfer|conjugative transfer|type IV secretion|\bTra[A-Za-z]\b|\bTrb[A-Za-z]\b|\bVir[BD]\d*\b|coupling protein|\bTraG\b|pilus assembly|mating pair|TrbL|conjugation", re.I)
MGE_RX = re.compile(r"transposase|insertion sequence|\bIS\d+|resolvase|invertase|recombinase", re.I)
XER = re.compile(r"\bXer[CD]\b|tyrosine recombinase Xer", re.I)


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_fasta(p):
    d, name, buf = {}, None, []
    for line in open(p):
        if line.startswith(">"):
            if name:
                d[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name:
        d[name] = "".join(buf)
    return d


def rc(s):
    return s.translate(COMP)[::-1]


regs = {r["system_id"]: r for r in tsv(V10 + "/evidence/mobile/bounded_regions_99.tsv")}
isl_rows = [r for r in tsv(V + "/03_results/f4fig/isl_rows.tsv") if r["in_element"] == "1"]
elems = sorted({r["element"] for r in isl_rows})
nodes = tsv(V + "/03_results/f4net/isl_nodes.tsv")
args = tsv(V + "/03_results/f4ctx/arg_context.tsv")
rows, genes, seqs, audit = [], [], {}, collections.Counter()
for e in elems:
    rg = regs[e]
    acc, rep, L = rg["accession"], rg["replicon"], int(rg["replicon_bp"])
    s0, s1 = int(rg["bound_start"]), int(rg["bound_stop"])
    wraps = s0 > s1
    Lr = (L - s0 + 1 + s1) if wraps else (s1 - s0 + 1)
    off = (lambda p: (p - s0) % L)                                      # 展开坐标(0 起)
    inside = (lambda a, b: (off(a) < Lr) and (off(b) < Lr) and off(a) <= off(b) + (0 if not wraps else L))
    fa = read_fasta("%s/gi/fna/%s.fna" % (G, acc))[rep]
    seq = (fa[s0 - 1:] + fa[:s1]) if wraps else fa[s0 - 1:s1]
    assert len(seq) == Lr, (e, len(seq), Lr)
    bm = {v[0]: k for k, v in bakta_map(acc).items()}
    ctg_b = bm[rep]
    feats = []
    for line in open("%s/annot/%s/%s.gff3" % (G, acc, acc)):
        if line.startswith("#") or line.startswith(">"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[0] != ctg_b or f[2] not in ("CDS", "tRNA"):
            continue
        a, b = int(f[3]), int(f[4])
        if not (off(a) < Lr and off(b) < Lr and off(a) <= off(b)):
            continue
        m = re.search(r"(?:^|;)product=([^;]*)", f[8])
        feats.append(dict(a=off(a), b=off(b), strand=f[6], typ=f[2], prod=(m.group(1) if m else "")))
    # ARG: 以 arg_context 的坐标(同一基因组同一复制子)覆盖到 CDS
    ar = [(off(int(x["start"])), off(int(x["stop"])), x["symbol"], x["drug_class"]) for x in args if x["accession"] == acc and x["contig"] == rep and x["group"] != "class D (intrinsic lineage)"
          and off(min(int(x["start"]), int(x["stop"]))) < Lr and off(max(int(x["start"]), int(x["stop"]))) < Lr]
    ar = [(min(a, b), max(a, b), s, d) for a, b, s, d in ar]
    isr = [r for r in tsv("%s/gi/isescan/%s/fna/%s.fna.tsv" % (G, acc, acc)) if r["seqID"] == rep]
    iss = []
    for r in isr:
        a, b = sorted((int(r["isBegin"]), int(r["isEnd"])))
        if off(a) < Lr and off(b) < Lr and off(a) <= off(b):
            iss.append((off(a), off(b), r["family"]))
    # 整合酶: 区域里最长的 integrase CDS(不含 intI)
    ints = [f for f in feats if f["typ"] == "CDS" and INT_RX.search(f["prod"]) and not INTI_RX.search(f["prod"]) and not XER.search(f["prod"])]
    flip = False
    if ints:
        big = max(ints, key=lambda f: f["b"] - f["a"])
        flip = ((big["a"] + big["b"]) / 2.0) > Lr / 2.0
    tr = (lambda x: Lr - 1 - x) if flip else (lambda x: x)
    if flip:
        seq = rc(seq)
    rid = len(rows)
    isl_in = [n for n in nodes if n["accession"] == acc and n["replicon"] == rep and inside(int(n["start"]), int(n["end"]))]          # 只数坐标落在该 ICE 区域内的岛
    sp = [r["species"] for r in isl_rows if r["element"] == e][0]
    for f in feats:
        a, b = tr(f["a"]), tr(f["b"])
        a, b = min(a, b), max(a, b)
        st = f["strand"] if not flip else ("-" if f["strand"] == "+" else "+")
        if f["typ"] == "tRNA":
            genes.append(dict(row=rid, start=a, end=b, strand=st, cls="tRNA", label="", typ="tRNA"))
            continue
        p = f["prod"]
        ov = [x for x in ar if min(f["b"], x[1]) - max(f["a"], x[0]) > 0.5 * (f["b"] - f["a"] + 1)]
        if ov:
            cls, lab = "ARG:" + ov[0][3], ov[0][2]
        elif INTI_RX.search(p):
            cls, lab = "intI", "intI"
        elif INT_RX.search(p) and not XER.search(p):
            cls, lab = "Integrase", "int"
        elif RELAX_RX.search(p):
            cls, lab = "Relaxase", "MOB"
        elif T4_RX.search(p):
            cls, lab = "T4SS", ""
        elif MGE_RX.search(p) and not XER.search(p):
            cls, lab = "MGE", ""
        else:
            cls, lab = "other", ""
        if cls in ("Integrase", "Relaxase", "T4SS", "MGE", "intI"):
            audit[(cls, p[:60])] += 1
        genes.append(dict(row=rid, start=a, end=b, strand=st, cls=cls, label=lab, typ="cds"))
    for a, b, fam in iss:
        a2, b2 = tr(a), tr(b)
        genes.append(dict(row=rid, start=min(a2, b2), end=max(a2, b2), strand="+", cls="IS", label=fam, typ="IS"))
    seqs[rid] = seq
    nA = sum(1 for g in genes if g["row"] == rid and g["cls"].startswith("ARG:"))
    rows.append(dict(row=rid, element=e, accession=acc, replicon=rep, location=rg["location"], species=sp, system=("T4SS-G" if "typeG" in e else "T4SS-F"), length=Lr, flipped=int(flip), wraps=int(wraps),
                     n_integrase=len(ints), n_arg=nA, n_island=len(isl_in), t4ss_genes=sum(1 for g in genes if g["row"] == rid and g["cls"] == "T4SS")))
# 行序: 染色体 ICE 在前, 质粒在后; 同类里按长度
order = sorted(rows, key=lambda r: (0 if r["location"] == "chromosome" else 1, r["length"], r["element"]))
new_id = {r["row"]: i for i, r in enumerate(order)}
for r in rows:
    r["row"] = new_id[r["row"]]
for g in genes:
    g["row"] = new_id[g["row"]]
seqs = {new_id[k]: v for k, v in seqs.items()}
rows.sort(key=lambda r: r["row"])
with open(OUT + "/ice_regions.fna", "w") as fh:
    for i in sorted(seqs):
        fh.write(">row%d\n%s\n" % (i, seqs[i]))
links = []
for i in range(len(rows) - 1):
    qa, sb = OUT + "/_a.fna", OUT + "/_b.fna"
    open(qa, "w").write(">a\n%s\n" % seqs[i]); open(sb, "w").write(">b\n%s\n" % seqs[i + 1])
    out = subprocess.run([BLASTN, "-query", qa, "-subject", sb, "-evalue", "1e-10", "-dust", "no", "-outfmt", "6 qstart qend sstart send pident length", "-max_hsps", "100"], capture_output=True, text=True, check=True).stdout
    for line in out.strip().splitlines():
        qs, qe, ss, se, pid, ln = line.split("\t")
        if float(pid) >= 85.0 and int(ln) >= 500 and int(ss) < int(se):             # 只取同向的比对(整行已统一朝向); 反向的是倒位, 另算
            links.append(dict(row_a=i, row_b=i + 1, a0=min(int(qs), int(qe)), a1=max(int(qs), int(qe)), b0=int(ss), b1=int(se), pid=float(pid), length=int(ln)))
for fn in (OUT + "/_a.fna", OUT + "/_b.fna"):
    os.remove(fn)


def wr(name, rs, cols):
    with open(OUT + "/" + name, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for x in rs:
            fh.write("\t".join(str(x[c]) for c in cols) + "\n")


wr("ice_rows.tsv", rows, ["row", "element", "accession", "replicon", "location", "species", "system", "length", "flipped", "wraps", "n_integrase", "n_arg", "n_island", "t4ss_genes"])
wr("ice_genes.tsv", genes, ["row", "start", "end", "strand", "cls", "label", "typ"])
wr("ice_links.tsv", links, ["row_a", "row_b", "a0", "a1", "b0", "b1", "pid", "length"])
json.dump(dict(n_ice=len(rows), elements=[r["element"] for r in rows], n_links=len(links), audit=[["%s|%s" % k, v] for k, v in sorted(audit.items(), key=lambda kv: -kv[1])[:60]]), open(OUT + "/ice_stats.json", "w"), ensure_ascii=False, indent=1)
print("ICE %d 个, 同源带 %d 条" % (len(rows), len(links)))
for r in rows:
    print(r)
print([k for k, v in audit.most_common(25)])
