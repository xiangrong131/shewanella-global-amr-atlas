#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v26 · F4 c 的长任务(不进 run_all_v12.sh; 产物视为输入, prep_f4_origin.py 核对 STAMP): blaNDM-1(windows.tsv 里 symbol == blaNDM-1 的 84 个携带者)所在的序列里,
完整基因组的复制子(10 条, 不论大小)与草图 contig 中长度 >= 100 kb 的(6 条), 共 16 条, 对 PLSDB 2025 做 blastn(复制子是染色体的只取 blaNDM-1 两侧各 130 kb)。
INPUT : 03_results/f_ndm1/windows/windows.tsv(每个携带者基因组一行: contig · contig_len · gene_start / gene_stop)· genomes/<acc>.fna.gz · 03_results/plsdb_blast/plsdb2025(BLAST 库; run_plsdb_blastdb.sh)
OUTPUT: 03_results/f_ndm1/origin_blast/{queries.tsv, STAMP.json, queries/<acc>.fna, <acc>.tsv}
        <acc>.tsv = 该序列对 PLSDB 的全部 HSP(一致度 >= 90%, 长度 >= 500 bp), 按 (sseqid, qstart, qend, sstart, send) 排序 —— 排序之后与线程数 / 调度无关, 逐字节可复现。
用法: python3 run_f4_origin_blast.py        (已有的结果按 queries.tsv 里的 md5 判断; 查询序列变了才重跑; 约 10 分钟 / 16 条, 服务器负载高时更久)
为什么要整条序列而不是只看 blaNDM-1 附近 20 kb: 图 4 c 要回答的是『这条复制子的哪些片段与别的属的质粒一致』, 窗口(a 画的 20 kb)只是其中一段。
"""
import csv, gzip, hashlib, json, math, os, subprocess, sys

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = V + "/03_results/f_ndm1/origin_blast"
BLASTN = "${CONDA_PREFIX:-/opt/conda}/bin/blastn"
BLASTDBCMD = "${CONDA_PREFIX:-/opt/conda}/bin/blastdbcmd"
DB = V + "/03_results/plsdb_blast/plsdb2025"
MIN_CONTIG = 100000                      # 草图 contig 入选的长度下限(完整基因组的复制子不设下限)
HALF = 130000                            # 染色体取 blaNDM-1 两侧各 130 kb(与 v25 的 c 同一把尺)
MIN_ID, MIN_LEN, EVALUE = 90, 500, "1e-20"
FMT = "6 qseqid sseqid pident length qstart qend sstart send bitscore slen qlen"
os.makedirs(OUT + "/queries", exist_ok=True)


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fasta_get(path, want):
    name, seq = None, []
    with gzip.open(path, "rt") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if name == want:
                    return "".join(seq)
                name, seq = ln[1:].split()[0], []
            else:
                seq.append(ln.strip())
    if name == want:
        return "".join(seq)
    raise KeyError(want)


def md5(b):
    return hashlib.md5(b).hexdigest()


# 入选: blaNDM-1 携带者(symbol == blaNDM-1; 另有 2 个 blaNDM 等位未解的窗口不是携带者)里, 完整基因组的 blaNDM-1 复制子(不论大小)与长度 >= 100 kb 的草图 contig
W = [r for r in tsv(V + "/03_results/f_ndm1/windows/windows.tsv") if r["symbol"] == "blaNDM-1" and (r["level"] == "Complete Genome" or int(r["contig_len"]) >= MIN_CONTIG)]
W.sort(key=lambda r: r["accession"])
assert len(W) == 16 and sum(1 for r in W if r["level"] == "Complete Genome") == 10, ("入选序列数应为 16(10 个完整基因组的复制子 + 6 条 >= 100 kb 的草图 contig)", len(W))
qrows = []
for r in W:
    L = int(r["contig_len"])
    p = (int(r["gene_start"]) + int(r["gene_stop"])) / 2.0               # blaNDM-1 的中点(contig 坐标, 与 v25 的 ndm_mid 同一定义)
    seq = fasta_get("%s/genomes/%s.fna.gz" % (G, r["accession"]), r["contig"])
    assert len(seq) == L, (r["accession"], len(seq), L)
    if L > 1000000:                                                        # 染色体: 环状取 p 两侧各 HALF
        s0 = (int(math.floor(p)) - HALF) % L                               # 窗口第 1 个碱基在染色体上的 0 起下标
        q = (seq + seq)[s0: s0 + 2 * HALF]
        assert len(q) == 2 * HALF
        pq = float(HALF) + (p - math.floor(p))                              # 窗口坐标: 中点落在 HALF + 小数部分
    else:
        s0, q, pq = 0, seq, p
    fa = "%s/queries/%s.fna" % (OUT, r["accession"])
    body = ">%s\n" % r["accession"] + "".join(q[i:i + 80] + "\n" for i in range(0, len(q), 80))
    qrows.append(dict(accession=r["accession"], contig=r["contig"], contig_len=L, ndm_mid=p, window_start=s0, query_len=len(q), ndm_mid_in_query=pq, md5=md5(body.encode()), level=r["level"]))
    with open(fa, "w") as fh:
        fh.write(body)
cols = ["accession", "contig", "contig_len", "ndm_mid", "window_start", "query_len", "ndm_mid_in_query", "md5", "level"]
old = {}
if os.path.exists(OUT + "/queries.tsv"):
    old = {r["accession"]: r for r in tsv(OUT + "/queries.tsv")}
with open(OUT + "/queries.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\t".join(cols) + "\n")
    for q in qrows:
        fh.write("\t".join(str(q[c]) for c in cols) + "\n")
keep = {q["accession"] for q in qrows}
for d_, suf in ((OUT, ".tsv"), (OUT + "/queries", ".fna")):                   # 选集变了: 清掉不再属于选集的旧结果与旧查询(避免读到过期文件)
    for fn in sorted(os.listdir(d_)):
        if fn.endswith(suf) and fn != "queries.tsv" and fn[: -len(suf)] not in keep:
            os.remove(d_ + "/" + fn)
            print("removed stale", d_ + "/" + fn)
nrun = 0
for q in qrows:
    out = "%s/%s.tsv" % (OUT, q["accession"])
    if os.path.exists(out) and q["accession"] in old and old[q["accession"]]["md5"] == q["md5"]:
        continue
    raw = out + ".raw"
    cmd = [BLASTN, "-task", "megablast", "-db", DB, "-query", "%s/queries/%s.fna" % (OUT, q["accession"]), "-perc_identity", str(MIN_ID), "-evalue", EVALUE,
           "-max_target_seqs", "200000", "-num_threads", "8", "-outfmt", FMT, "-out", raw]
    subprocess.run(cmd, check=True)
    rows = []
    for ln in open(raw):
        f = ln.rstrip("\n").split("\t")
        if int(f[3]) >= MIN_LEN:
            rows.append((f[1], int(f[4]), int(f[5]), int(f[6]), int(f[7]), ln.rstrip("\n")))
    rows.sort(key=lambda x: x[:5] + (x[5],))
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(FMT.split()[1:]) + "\n")
        for x in rows:
            fh.write(x[5] + "\n")
    os.remove(raw)
    nrun += 1
    print("blastn %s: %d HSP(>= %d bp)" % (q["accession"], len(rows), MIN_LEN), flush=True)
ver = subprocess.run([BLASTN, "-version"], capture_output=True, text=True).stdout.split("\n")[0]
info = subprocess.run([BLASTDBCMD, "-db", DB, "-info"], capture_output=True, text=True).stdout
nseq = [ln for ln in info.split("\n") if "sequences" in ln][0].strip()
stamp = dict(blastn=ver, db=DB, db_info=nseq, task="megablast", perc_identity=MIN_ID, evalue=EVALUE, min_hsp_len=MIN_LEN, view_half_bp=HALF, min_contig_bp=MIN_CONTIG, n_queries=len(qrows),
             queries={q["accession"]: q["md5"] for q in qrows})
json.dump(stamp, open(OUT + "/STAMP.json", "w"), indent=1, sort_keys=True)
print("done: %d 条重跑, %d 条沿用缓存; %s; %s" % (nrun, len(qrows) - nrun, ver, nseq))
