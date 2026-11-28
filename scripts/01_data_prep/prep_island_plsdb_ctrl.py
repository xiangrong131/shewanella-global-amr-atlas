#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
对照: 耐药岛对 PLSDB 的高覆盖匹配有多少是『岛序列几乎全是耐药盒子』的定义产物? —— 随机取**同长度的非耐药染色体片段**, 走与岛完全相同的 megablast 与覆盖口径。
INPUT : 03_results/f4net/isl_nodes.tsv(72 个岛的基因组/长度)· 03_results/f4ctx/arg_context.tsv(耐药 CDS 坐标)· ice/replicon/<acc>.tsv · gi/fna/<acc>.fna
        03_results/plsdb_blast/plsdb2025.*(只读)· PLSDB metadata.tsv(属)
OUTPUT: 03_results/f4net/{ctrl_segments.fna, ctrl_plsdb_raw.tsv, ctrl_plsdb_summary.tsv, ctrl_plsdb_stats.json}
做法(口径写死, 与 prep_island_plsdb.py 同): 每个岛配一个对照片段 = 同一基因组的**染色体**上随机一段、长度同岛长, 避开所有耐药 CDS ±5 kb 与所有岛 ±5 kb(AMRFinder 调用的耐药基因附近不取), 固定种子;
      megablast(E<=1e-20, ≥95% 一致)的 HSP 按 (片段, 质粒) 在片段上合并; 『外部命中』= 覆盖 ≥50% 片段长、且不是自己所在基因组的登录号、质粒属不是 Shewanella;
      报 ≥50% / ≥80% / ≥90% 覆盖的片段数, 与 72 个岛的同口径数字并排。
"""
import collections, csv, json, os, subprocess
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = V + "/03_results/f4net"
DB = V + "/03_results/plsdb_blast/plsdb2025"
META = "${HOME}/database/plasmid_db/01_plsdb/metadata.tsv"
BLASTN = "${CONDA_PREFIX:-/opt/conda}/bin/blastn"
MINID, COV_MIN, THREADS, SEED, MARGIN = 95.0, 0.5, 16, 20261001, 5000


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


def merged_len(ivs):
    ivs = sorted(ivs)
    tot, cs, ce = 0, None, None
    for a, b in ivs:
        if ce is None or a > ce + 1:
            if ce is not None:
                tot += ce - cs + 1
            cs, ce = a, b
        else:
            ce = max(ce, b)
    return tot + (ce - cs + 1 if ce is not None else 0)


nodes = tsv(OUT + "/isl_nodes.tsv")
args = tsv(V + "/03_results/f4ctx/arg_context.tsv")
rng = np.random.default_rng(SEED)
avoid = collections.defaultdict(list)                          # (acc, replicon) -> [(a, b)]
for a in args:
    lo, hi = sorted((int(a["start"]), int(a["stop"])))
    avoid[(a["accession"], a["contig"])].append((lo - MARGIN, hi + MARGIN))
for n in nodes:
    avoid[(n["accession"], n["replicon"])].append((int(n["start"]) - MARGIN, int(n["end"]) + MARGIN))
segs, meta_seg = {}, {}
fa_cache = {}
for n in nodes:
    acc = n["accession"]
    reps = [l.rstrip("\n").split("\t") for l in open("%s/ice/replicon/%s.tsv" % (G, acc))]
    chrom = [r for r in reps if r[2] == "chromosome"]
    assert len(chrom) == 1, (acc, chrom)
    rn, L = chrom[0][0], int(chrom[0][1])
    if acc not in fa_cache:
        fa_cache[acc] = read_fasta("%s/gi/fna/%s.fna" % (G, acc))
    seq = fa_cache[acc][rn]
    ln = int(n["end"]) - int(n["start"]) + 1
    for _ in range(10000):
        st = int(rng.integers(1, L - ln))
        en = st + ln - 1
        if any(not (en < a or st > b) for a, b in avoid[(acc, rn)]):
            continue
        sub = seq[st - 1:en]
        if sub.upper().count("N") > 0.01 * ln:
            continue
        break
    else:
        raise SystemExit("找不到避开耐药基因的对照片段: %s" % n["node"])
    nm = "ctrl_%s" % n["node"]
    segs[nm] = sub
    meta_seg[nm] = (acc, rn, st, en, ln)
with open(OUT + "/ctrl_segments.fna", "w") as fh:
    for k, v in segs.items():
        fh.write(">%s\n%s\n" % (k, v))
raw = OUT + "/ctrl_plsdb_raw.tsv"
if not os.path.exists(raw) or os.path.getsize(raw) == 0:
    cmd = [BLASTN, "-task", "megablast", "-query", OUT + "/ctrl_segments.fna", "-db", DB, "-evalue", "1e-20", "-max_target_seqs", "20000", "-num_threads", str(THREADS),
           "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen", "-out", raw + ".tmp"]
    subprocess.run(cmd, check=True)
    os.replace(raw + ".tmp", raw)
meta = {}
with open(META, encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        meta[r["accession"]] = (r["genus"] or "unclassified")
base = lambda a: a[3:] if a.startswith("NZ_") else a
hsp = collections.defaultdict(list)
for line in open(raw):
    q, s_, pid, aln, qs, qe, ss, se, ev, bs, sl = line.rstrip("\n").split("\t")
    if float(pid) < MINID:
        continue
    a, b = sorted((int(qs), int(qe)))
    hsp[(q, s_)].append((a, b))
best = {k: 0.0 for k in segs}
n_self = 0
for (q, s_), hs in hsp.items():
    cov = merged_len(hs) / float(meta_seg[q][4])
    if cov < COV_MIN:
        continue
    acc = meta_seg[q][0]
    if base(s_) == base(meta_seg[q][1]) or meta.get(s_, "unclassified") == "Shewanella":
        n_self += 1
        continue
    best[q] = max(best[q], cov)
with open(OUT + "/ctrl_plsdb_summary.tsv", "w") as fh:
    fh.write("segment\taccession\treplicon\tstart\tend\tlength\tbest_cov\n")
    for k in segs:
        fh.write("%s\t%s\t%s\t%d\t%d\t%d\t%.4f\n" % ((k,) + meta_seg[k][:2] + meta_seg[k][2:] + (best[k],)))
st = dict(n_segments=len(segs), n_ge50=sum(1 for v in best.values() if v >= 0.5), n_ge80=sum(1 for v in best.values() if v >= 0.8), n_ge90=sum(1 for v in best.values() if v >= 0.9),
          n_hits_to_self_or_shewanella=n_self, margin_bp=MARGIN, seed=SEED, minid=MINID, cov_min=COV_MIN)
json.dump(st, open(OUT + "/ctrl_plsdb_stats.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(st, ensure_ascii=False))
