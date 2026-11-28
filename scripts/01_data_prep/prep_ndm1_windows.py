#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v20 · blaNDM 的遗传环境窗口。
INPUT : amr/amrfinder_all.tsv(blaNDM-1 84 条 + blaNDM 2 条, 全部在 QC PASS 基因组) · genomes/<acc>.fna.gz · backbone/cohort_qc.tsv
OUTPUT: 03_results/f_ndm1/windows/{windows.tsv, all.fna, ids.fna, window_map.tsv}

窗口 = blaNDM 基因左右各延 FLANK bp, 统一朝向使 blaNDM 在 '+' 链(图上从左读到右); 窗口被 contig 末端截断时照样保留并标 left_trunc / right_trunc
(草图装配里 blaNDM 常落在 3–7 kb 的小 contig 上 —— 装配在 IS 处断开, 这个事实本身要写进图注, 不能把短 contig 的窗口当成完整结构)。
窗口名 = acc|contig|lo-hi|orient; ids.fna 用短 ID(Bakta / ISEScan 对含 | 的名字会改写), 对照表 window_map.tsv。
"""
import csv, gzip, os

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = V + "/03_results/f_ndm1/windows"
os.makedirs(OUT, exist_ok=True)
FLANK = 10000
COMP = str.maketrans("ACGTacgtNnRYKMSWBDHVrykmswbdhv", "TGCAtgcaNnYRMKSWVHDByrmkswvhdb")


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta_gz(p, want):
    d, name, buf = {}, None, []
    with gzip.open(p, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name in want:
                    d[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name in want:
        d[name] = "".join(buf)
    return d


qc = {r["accession"]: r for r in tsv(G + "/backbone/cohort_qc.tsv")}
amr = [r for r in tsv(G + "/amr/amrfinder_all.tsv") if r["Type"] == "AMR" and r["Element symbol"].startswith("blaNDM")]
amr.sort(key=lambda r: (r["Name"], r["Contig id"], int(r["Start"])))
assert len(amr) == 86 and all(qc[r["Name"]]["qc_status"] == "PASS" for r in amr), len(amr)
assert len({r["Name"] for r in amr}) == 86                       # 每个基因组只有一个 blaNDM 命中
meta, n = [], 0
with open(OUT + "/all.fna", "w") as fo, open(OUT + "/ids.fna", "w") as fi, open(OUT + "/window_map.tsv", "w") as fm:
    fm.write("wid\twindow\n")
    for r in amr:
        acc, ctg, s, e, strand = r["Name"], r["Contig id"], int(r["Start"]), int(r["Stop"]), r["Strand"]
        sq = read_fasta_gz("%s/genomes/%s.fna.gz" % (G, acc), {ctg})[ctg]
        L = len(sq)
        a, b = s - FLANK, e + FLANK
        lt, rt = a < 1, b > L
        a2, b2 = max(a, 1), min(b, L)
        w = sq[a2 - 1:b2]
        orient = "+"
        gs, ge = s - a2 + 1, e - a2 + 1                          # 基因在窗口里的 1-based 位置(原链)
        if strand == "-":
            w = rc(w)
            orient = "-"
            lt, rt = rt, lt
            gs, ge = len(w) - ge + 1, len(w) - gs + 1
        n += 1
        wid = "N%04d" % n
        name = "%s|%s|%d-%d|%s" % (acc, ctg, a2, b2, orient)
        for fh, nm in ((fo, name), (fi, wid)):
            fh.write(">%s\n" % nm)
            for i in range(0, len(w), 100):
                fh.write(w[i:i + 100] + "\n")
        fm.write("%s\t%s\n" % (wid, name))
        q = qc[acc]
        meta.append(dict(window=name, wid=wid, accession=acc, species=q["ani_species"], project=q["bioproject"], level=q["assembly_level"], niche=q["niche"], country=q["geo_loc_name"], year=q["collection_date"][:4],
                         contig=ctg, contig_len=L, gene_start=s, gene_stop=e, strand=strand, symbol=r["Element symbol"], lo=a2, hi=b2, orient=orient, length=len(w), gene_lo=gs, gene_hi=ge,
                         left_trunc=int(lt), right_trunc=int(rt), pident=r["% Identity to reference"], pcov=r["% Coverage of reference"]))
cols = list(meta[0].keys())
with open(OUT + "/windows.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for m in meta:
        fh.write("\t".join(str(m[c]) for c in cols) + "\n")
print("windows:", len(meta), " truncated left/right:", sum(m["left_trunc"] for m in meta), sum(m["right_trunc"] for m in meta),
      " both-sided complete:", sum(1 for m in meta if not m["left_trunc"] and not m["right_trunc"]),
      " window length median:", sorted(m["length"] for m in meta)[len(meta) // 2])
