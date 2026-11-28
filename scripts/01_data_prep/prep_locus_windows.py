#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT : 03_results/f3locus/states.tsv · genomes/<acc>.fna.gz
OUTPUT: 03_results/f3locus/windows/{all.fna, windows.tsv, subset.fna}

座位窗口 = 两锚内侧间隔 + 向外各延 FLANK 的序列, 统一朝向(pcp 在左、读作 '<'; 与 F3 d 的代表行同向)。
  左延 LEFT_EXT(含 gshB-rsmE-endA-sprT, 代表行里 pcp 左侧约 5.3 kb), 右延 RIGHT_EXT(含调控因子、hyp、AccADCB 起始)。
  只取 contig 够长(两端都不被截)的窗口; 被截的窗口也保留并标 left_trunc / right_trunc(座位图上画成断边), 不混进『完整窗口』计数。
窗口名 = acc|contig|lo-hi|orient|state(orient = + 表示原链、- 表示取了反向互补)。
"""
import csv, gzip, os
G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = V + "/03_results/f3locus/windows"
os.makedirs(OUT, exist_ok=True)
LEFT_EXT, RIGHT_EXT = 5500, 4500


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


COMP = str.maketrans("ACGTacgtNnRYKMSWBDHVrykmswbdhv", "TGCAtgcaNnYRMKSWVHDByrmkswvhdb")


def rc(s):
    return s.translate(COMP)[::-1]


S = tsv(V + "/03_results/f3locus/states.tsv")
use = [s for s in S if s["state"] in ("oxa_at_locus", "oxa_at_locus_extra", "empty_site", "other_insertion")]
meta = []
with open(OUT + "/all.fna", "w") as fo:
    for s in use:
        seqs = read_fasta_gz("%s/genomes/%s.fna.gz" % (G, s["accession"]))
        sq = seqs[s["contig"]]
        L = len(sq)
        lo_i, hi_i = int(s["interval_lo"]), int(s["interval_hi"])      # 两锚内侧端点(1-based, 升序)
        pcp_lo, pcp_hi, reg_lo, reg_hi = int(s["pcp_lo"]), int(s["pcp_hi"]), int(s["reg_lo"]), int(s["reg_hi"])
        minus_pcp = s["strand"] == "-"                                   # pcp 在 '-' 链 → 座位向高坐标延伸, 原链即标准朝向
        if minus_pcp:
            a, b = pcp_lo - LEFT_EXT, reg_hi + RIGHT_EXT
        else:
            a, b = reg_lo - RIGHT_EXT, pcp_hi + LEFT_EXT
        lt, rt = a < 1, b > L
        a2, b2 = max(a, 1), min(b, L)
        w = sq[a2 - 1:b2]
        orient = "+"
        if not minus_pcp:
            w = rc(w)
            orient = "-"
            lt, rt = rt, lt                                              # 反向后左右互换
        name = "%s|%s|%d-%d|%s|%s" % (s["accession"], s["contig"], a2, b2, orient, s["state"])
        fo.write(">%s\n" % name)
        for i in range(0, len(w), 100):
            fo.write(w[i:i + 100] + "\n")
        meta.append(dict(window=name, accession=s["accession"], species=s["species"], state=s["state"], contig=s["contig"], lo=a2, hi=b2, orient=orient, length=len(w),
                         left_trunc=int(lt), right_trunc=int(rt), gap_bp=s["gap_bp"], oxa_lineage=s["oxa_lineage"], level=s["level"], project=s["project"]))
cols = list(meta[0].keys())
with open(OUT + "/windows.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for m in meta:
        fh.write("\t".join(str(m[c]) for c in cols) + "\n")
print("windows:", len(meta), " truncated(left/right):", sum(m["left_trunc"] for m in meta), sum(m["right_trunc"] for m in meta))
