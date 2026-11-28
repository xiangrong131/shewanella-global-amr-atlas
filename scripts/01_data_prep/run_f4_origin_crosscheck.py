#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v26 · F4 c 的独立核对(长任务, 不进 run_all_v12.sh; 台账 N6 读它的产物): 用另一种比对工具(minimap2 -x asm20, 碱基级 -c)把同样 16 条序列对同一个 PLSDB 2025 重比一遍,
与 blastn(run_f4_origin_blast.py)给出的『与别的属的质粒一致』的片段分布对照。两种工具的算法(种子 / 延伸 / 打分)不同, 同一格局出现两次才算站得住。
INPUT : 03_results/f_ndm1/origin_blast/queries/<acc>.fna(同一份查询序列, md5 与 queries.tsv 一致才跑)· PLSDB 2025 的 FASTA(${HOME}/database/plasmid_db/01_plsdb/sequences.fasta)
OUTPUT: 03_results/f_ndm1/origin_blast/crosscheck/{plsdb2025_asm20.mmi, <acc>.paf, STAMP.json}
用法: python3 run_f4_origin_crosscheck.py        (索引与已有 PAF 按 md5 / 查询变化与否沿用; 索引约 10 分钟, 每条序列 1–3 分钟)
参数: minimap2 -x asm20 -c --secondary=yes -N 100000 -p 0.05(保留与主比对得分之比 >= 5% 的次级比对, 其余默认; asm20 = 允许约 5% 的分歧, 对 >= 98% 一致的片段足够灵敏)
"""
import csv, hashlib, json, os, subprocess

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
BL = V + "/03_results/f_ndm1/origin_blast"
OUT = BL + "/crosscheck"
MM = "${CONDA_PREFIX:-/opt/conda}/envs/amramr/bin/minimap2"
FA = "${HOME}/database/plasmid_db/01_plsdb/sequences.fasta"
os.makedirs(OUT, exist_ok=True)


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


q = tsv(BL + "/queries.tsv")
stamp_p = OUT + "/STAMP.json"
old = json.load(open(stamp_p)) if os.path.exists(stamp_p) else {}
mmi = OUT + "/plsdb2025_asm20.mmi"
fa_size = os.path.getsize(FA)
fresh = lambda r: os.path.exists("%s/%s.paf" % (OUT, r["accession"])) and old.get("queries", {}).get(r["accession"]) == r["md5"] and old.get("fasta_bytes") == fa_size
if any(not fresh(r) for r in q) and not (os.path.exists(mmi) and old.get("fasta_bytes") == fa_size):       # 索引只在有 PAF 要重做时才建(约 2 分钟 / 18 GB)
    subprocess.run([MM, "-x", "asm20", "-t", "16", "-d", mmi, FA], check=True)
    print("index built", flush=True)
nrun = 0
for r in q:
    paf = "%s/%s.paf" % (OUT, r["accession"])
    if fresh(r):
        continue
    raw = paf + ".raw"
    subprocess.run([MM, "-x", "asm20", "-c", "--secondary=yes", "-N", "100000", "-p", "0.05", "-t", "8", "-o", raw, mmi, "%s/queries/%s.fna" % (BL, r["accession"])], check=True)
    rows = []
    for ln in open(raw):
        f = ln.rstrip("\n").split("\t")
        rows.append((f[5], int(f[2]), int(f[3]), int(f[7]), int(f[8]), ln.rstrip("\n")))      # sseqid, qstart, qend, sstart, send, 原行
    rows.sort(key=lambda x: x[:5] + (x[5],))                                                   # 排序之后与线程调度无关
    with open(paf, "w", encoding="utf-8", newline="\n") as fh:
        for x in rows:
            fh.write(x[5] + "\n")
    os.remove(raw)
    nrun += 1
    print("minimap2 %s: %d 条比对" % (r["accession"], len(rows)), flush=True)
if os.path.exists(mmi) and os.environ.get("KEEP_INDEX") != "1":                                       # 18 GB 的索引不留(PAF 与 STAMP 是产物, 索引随时可重建)
    os.remove(mmi)
ver = subprocess.run([MM, "--version"], capture_output=True, text=True).stdout.strip()
json.dump(dict(minimap2=ver, preset="asm20", args="-c --secondary=yes -N 100000 -p 0.05", fasta=FA, fasta_bytes=fa_size, queries={x["accession"]: x["md5"] for x in q}), open(stamp_p, "w"), indent=1, sort_keys=True)
print("done: %d 条重跑, %d 条沿用; %s" % (nrun, len(q) - nrun, ver))
