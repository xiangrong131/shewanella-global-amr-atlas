#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT : PLSDB 2025(database/plasmid_db/01_plsdb/sequences.fasta + .fai) · 03_results/f3locus/queries.faa(OXA-48-like 代表蛋白, 用 tblastn 定位基因)
OUTPUT: 03_results/f3ctx/ref_tn1999/{clinical.fna, clinical_windows.fna, clinical_meta.tsv}

临床 blaOXA-48 质粒作比较行(『可动态的 OXA-48 长什么样』): NC_019154.1 (K. pneumoniae IncL pOXA-48, 61.9 kb) · NZ_CP045282.1 (pLAU-OXA48, 27.0 kb) · NZ_AP019556.1 (pMTY17822_OXA48, 7.9 kb)。
取 blaOXA-48 基因为中心 ±LEN 的窗口(环形质粒绕回), 朝向统一成基因在 '+' 链。这三条是 PLSDB 里 671 个 blaOXA-48(>=99.5% 一致)质粒里按大小挑的三档代表, 不是对 671 个的普查。
"""
import os, subprocess, sys
G = "${SHEWANELLA_DATA_DIR:-./data}"
PL = "${HOME}/database/plasmid_db/01_plsdb/sequences.fasta"
OUT = G + "/v12_pipeline/03_results/f3ctx/ref_tn1999"
ACC = ["NC_019154.1", "NZ_CP045282.1", "NZ_AP019556.1"]
LEN = 9000
fai = {}
for line in open(PL + ".fai"):
    f = line.rstrip("\n").split("\t")
    fai[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))
def get(acc):
    n, off, lw, lb = fai[acc]
    with open(PL, "rb") as fh:
        fh.seek(off)
        raw = fh.read(n + (n // lw) * (lb - lw) + 2).decode().replace("\n", "")
    return raw[:n]
seqs = {a: get(a) for a in ACC}
with open(OUT + "/clinical.fna", "w") as fh:
    for a, s in seqs.items():
        fh.write(">%s\n%s\n" % (a, s))
q = [l for l in open(G + "/v12_pipeline/03_results/f3locus/queries.faa")]
oxa48 = None
for i, l in enumerate(q):
    if l.startswith(">oxa_OXA48"):
        oxa48 = q[i + 1]
open(OUT + "/_q.faa", "w").write(">oxa48\n" + oxa48)
res = subprocess.run(["${CONDA_PREFIX:-/opt/conda}/bin/tblastn", "-query", OUT + "/_q.faa", "-subject", OUT + "/clinical.fna", "-evalue", "1e-30", "-outfmt", "6 sseqid pident length sstart send"],
                     stdout=subprocess.PIPE, text=True).stdout
print(res)
COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")
rows = []
with open(OUT + "/clinical_windows.fna", "w") as fo:
    for line in res.strip().split("\n"):
        sid, pid, ln, ss, se = line.split("\t")
        ss, se = int(ss), int(se)
        if sid in [r[0] for r in rows]:
            continue
        s = seqs[sid]
        n = len(s)
        a, b = min(ss, se), max(ss, se)
        mid = (a + b) // 2
        lo, hi = mid - LEN, mid + LEN
        ext = s + s + s
        w = ext[n + lo - 1:n + hi]
        if min(len(s), 2 * LEN) < 2 * LEN:       # 小质粒: 窗口大于质粒本身 → 取整条质粒按基因居中重排
            k = (mid - 1) % n
            w = (s[k:] + s[:k]) if False else ext[n + mid - 1 - n // 2:n + mid - 1 + n - n // 2]
        minus = se < ss
        if minus:
            w = w[::-1].translate(COMP)
        rows.append((sid, n, a, b, "-" if minus else "+", len(w)))
        fo.write(">%s|%d-%d|%s\n%s\n" % (sid, a, b, "-" if minus else "+", w))
print(rows)
with open(OUT + "/clinical_meta.tsv", "w") as fh:
    fh.write("accession\tplasmid_bp\toxa_start\toxa_stop\toxa_strand\twindow_bp\n")
    for r in rows:
        fh.write("\t".join(str(x) for x in r) + "\n")
os.remove(OUT + "/_q.faa")
