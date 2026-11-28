#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
72 个获得性耐药岛对 PLSDB 2025 的搜索: 这些岛在别的属的质粒里有没有一样的? 宿主属是谁?
INPUT : 03_results/f4net/islands.fna · 03_results/plsdb_blast/plsdb2025.*(run_plsdb_blastdb.sh) · PLSDB metadata.tsv(accession → 属/种/长度)
OUTPUT: 03_results/f4net/{plsdb_raw.tsv, isl_plsdb_summary.tsv, isl_genus.tsv, plsdb_stats.json}

做法: blastn(megablast, E<=1e-20, 每条 query 最多 20,000 个 subject); 每个 (岛, 质粒) 对只取一致度 >= MINID% 的 HSP 在岛上合并的覆盖碱基数;
『命中』= 覆盖 >= COV_MIN 的岛长(自己所在复制子被 PLSDB 收录的那条与 PLSDB 里的 Shewanella 质粒不算外部命中, 另报个数)。每个岛报: 最佳质粒(覆盖最大)的登记号/属/种/长度/覆盖份额/一致度, 命中质粒数, 命中质粒的宿主属构成;
isl_genus.tsv 是 (岛 × 属) 长表(命中质粒数, 最佳覆盖), 弦图与网络的外部节点由它取。
属名取 PLSDB metadata 的 genus 列; PLSDB 里 Shewanella 自己的质粒另列(自比对组, 不算外部)。
"""
import collections, csv, json, os, subprocess
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = V + "/03_results/f4net"
DB = V + "/03_results/plsdb_blast/plsdb2025"
META = "${HOME}/database/plasmid_db/01_plsdb/metadata.tsv"
BLASTN = "${CONDA_PREFIX:-/opt/conda}/bin/blastn"
MINID, COV_MIN, THREADS = 95.0, 0.5, 16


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


qlen = {}
name, n = None, 0
for line in open(OUT + "/islands.fna"):
    if line.startswith(">"):
        if name:
            qlen[name] = n
        name, n = line[1:].split()[0], 0
    else:
        n += len(line.strip())
qlen[name] = n
raw = OUT + "/plsdb_raw.tsv"
if not os.path.exists(raw) or os.path.getsize(raw) == 0:
    cmd = [BLASTN, "-task", "megablast", "-query", OUT + "/islands.fna", "-db", DB, "-evalue", "1e-20", "-max_target_seqs", "20000", "-num_threads", str(THREADS),
           "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen", "-out", raw + ".tmp"]
    subprocess.run(cmd, check=True)
    os.replace(raw + ".tmp", raw)
meta = {}
with open(META, encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        meta[r["accession"]] = (r["genus"] or "unclassified", r["species"] or "", int(r["length"] or 0), r["description"])
hsp = collections.defaultdict(list)                          # (island, subject) -> [(qs, qe, pid, aln)]
for line in open(raw):
    q, s, pid, aln, qs, qe, ss, se, ev, bs, sl = line.rstrip("\n").split("\t")
    if float(pid) < MINID:
        continue
    a, b = sorted((int(qs), int(qe)))
    hsp[(q, s)].append((a, b, float(pid), int(aln)))
rows = collections.defaultdict(list)                         # island -> [(subject, covered_bp, wpid)]
for (q, s), hs in hsp.items():
    cov = merged_len([(a, b) for a, b, _, _ in hs])
    wp = sum(p * l for _, _, p, l in hs) / float(sum(l for _, _, _, l in hs))
    rows[q].append((s, cov, wp))
ids = sorted(qlen, key=lambda x: int(x[3:]))
isl_rep = {"isl%d" % int(r["island"]): r["replicon"] for r in csv.DictReader(open(V + "/03_results/f4ctx/islands/islands.tsv", encoding="utf-8"), delimiter="\t")}
base = lambda a: a[3:] if a.startswith("NZ_") else a
summ, genus_rows = [], []
for q in ids:
    allr = [r for r in rows.get(q, []) if r[1] >= COV_MIN * qlen[q]]
    n_self = sum(1 for r in allr if base(r[0]) == base(isl_rep[q]))                       # PLSDB 里收了这个岛自己所在的复制子(同一装配), 不算命中
    rs = [r for r in allr if base(r[0]) != base(isl_rep[q]) and meta.get(r[0], ("unclassified",))[0] != "Shewanella"]      # 外部 = 不是自己、也不是 Shewanella 的质粒
    n_shew = sum(1 for r in allr if base(r[0]) != base(isl_rep[q]) and meta.get(r[0], ("unclassified",))[0] == "Shewanella")
    rs.sort(key=lambda r: (-r[1], -r[2], r[0]))
    gcount = collections.Counter(meta.get(s, ("unclassified", "", 0, ""))[0] for s, _, _ in rs)
    best = rs[0] if rs else None
    summ.append(dict(node=q, len=qlen[q], n_self=n_self, n_shewanella_other=n_shew, n_hit_plasmids=len(rs), best_acc=best[0] if best else "", best_genus=meta[best[0]][0] if best else "", best_species=meta[best[0]][1] if best else "",
                     best_len=meta[best[0]][2] if best else 0, best_cov=(best[1] / float(qlen[q])) if best else 0.0, best_pid=best[2] if best else 0.0,
                     top_genera=";".join("%s:%d" % kv for kv in gcount.most_common(6))))
    gbest = {}
    for s, cov, wp in rs:
        g = meta.get(s, ("unclassified", "", 0, ""))[0]
        if g not in gbest or cov > gbest[g][1]:
            gbest[g] = (s, cov, wp)
    for g, c in gcount.items():
        genus_rows.append((q, g, c, gbest[g][1] / float(qlen[q]), gbest[g][2]))
with open(OUT + "/isl_plsdb_summary.tsv", "w") as fh:
    cols = ["node", "len", "n_self", "n_shewanella_other", "n_hit_plasmids", "best_acc", "best_genus", "best_species", "best_len", "best_cov", "best_pid", "top_genera"]
    fh.write("\t".join(cols) + "\n")
    for r in summ:
        fh.write("\t".join(("%.4f" % r[c]) if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
with open(OUT + "/isl_genus.tsv", "w") as fh:
    fh.write("node\tgenus\tn_plasmids\tbest_cov\tbest_pid\n")
    for r in genus_rows:
        fh.write("%s\t%s\t%d\t%.4f\t%.3f\n" % r)
tot_g = collections.Counter()
for q, g, c, cv, pid in genus_rows:
    tot_g[g] += 1
stats = dict(minid=MINID, cov_min=COV_MIN, n_islands=len(ids), n_islands_external_hit=sum(1 for r in summ if r["n_hit_plasmids"] > 0),
             n_islands_cov90=sum(1 for r in summ if r["best_cov"] >= 0.9), n_islands_self_in_plsdb=sum(1 for r in summ if r["n_self"] > 0), n_islands_other_shewanella_plasmid=sum(1 for r in summ if r["n_shewanella_other"] > 0),
             n_islands_external_cov80=sum(1 for r in summ if r["best_cov"] >= 0.8),
             genera_by_islands=dict(tot_g.most_common(25)))
json.dump(stats, open(OUT + "/plsdb_stats.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(stats, ensure_ascii=False))
for r in summ[:12]:
    print(r["node"], r["len"], r["n_hit_plasmids"], r["best_genus"], "%.2f" % r["best_cov"], r["top_genera"][:90])
