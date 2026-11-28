#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v20 · blaNDM 窗口(86 个)对 PLSDB 2025 的搜索: Shewanella 的 NDM-1 模块在别的属的质粒里有没有一样的? 一致度多高、是哪类质粒?
INPUT : 03_results/f_ndm1/windows/{ids.fna, windows.tsv} · 03_results/plsdb_blast/plsdb2025.*(run_plsdb_blastdb.sh) · PLSDB metadata.tsv
OUTPUT: 03_results/f_ndm1/{plsdb_raw.tsv, win_plsdb.tsv, win_genus.tsv, plsdb_stats.json, best_plasmids.fna, best_plasmids.tsv}

做法与 prep_island_plsdb.py 同一把尺子: blastn(megablast, E<=1e-20), 每个 (窗口, 质粒) 对只取一致度 >= MINID% 的 HSP, 在窗口上合并覆盖碱基数;
『命中』= 覆盖 >= COV_MIN 的窗口长 且 **覆盖 blaNDM 基因本身 >= 90%**(命中的质粒自己带 NDM, 不是只凭骨架 / IS 撞上)。
外部 = 不是同一装配自己的复制子、也不是 Shewanella 的质粒(Shewanella 质粒另列个数)。
『一致的质粒有多少』按 **不同的质粒登记号** 数(同一质粒不因多个窗口重复计; 记忆 feedback_group_counts_must_be_distinct_not_summed_over_members)。
最佳质粒 = 覆盖最大 → 一致度最高 → 登记号最小(确定性); 并列的最佳质粒个数一并记下(最佳是否唯一)。
v24: 并列(覆盖与一致度完全相同)的最佳质粒不再只留登记号最小的一个 —— 每个窗口写出并列集合(tied_acc / tied_genera / n_tied_genera), 并列时『最近质粒的属』没有定义;
     并列只出现在被 contig 截断的窗口(短窗口只含 NDM 模块本身, 许多质粒一模一样); 两端都不被截的 13 个窗口最近质粒都唯一。
"""
import collections, csv, json, os, subprocess
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = V + "/03_results/f_ndm1"
W = OUT + "/windows"
DB = V + "/03_results/plsdb_blast/plsdb2025"
META = "${HOME}/database/plasmid_db/01_plsdb/metadata.tsv"
FAI = "${HOME}/database/plasmid_db/01_plsdb/sequences.fasta"
BLASTN = "${CONDA_PREFIX:-/opt/conda}/bin/blastn"
MINID, COV_MIN, GENE_COV, THREADS = 95.0, 0.5, 0.9, 8


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def merged(ivs):
    ivs = sorted(ivs)
    out = []
    for a, b in ivs:
        if out and a <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def cover_of(ivs, lo, hi):
    return sum(max(0, min(b, hi) - max(a, lo) + 1) for a, b in merged(ivs))


win = tsv(W + "/windows.tsv")
wid2 = {w["wid"]: w for w in win}
qlen = {w["wid"]: int(w["length"]) for w in win}
raw = OUT + "/plsdb_raw.tsv"
if not os.path.exists(raw) or os.path.getsize(raw) == 0:
    cmd = [BLASTN, "-task", "megablast", "-query", W + "/ids.fna", "-db", DB, "-evalue", "1e-20", "-max_target_seqs", "20000", "-num_threads", str(THREADS),
           "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen", "-out", raw + ".tmp"]
    subprocess.run(cmd, check=True)
    os.replace(raw + ".tmp", raw)
meta = {}
with open(META, encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        meta[r["accession"]] = (r["genus"] or "unclassified", r["species"] or "", int(r["length"] or 0), r["description"])
hsp = collections.defaultdict(list)
for line in open(raw):
    q, s, pid, aln, qs, qe, ss, se, ev, bs, sl = line.rstrip("\n").split("\t")
    if float(pid) < MINID:
        continue
    a, b = sorted((int(qs), int(qe)))
    hsp[(q, s)].append((a, b, float(pid), int(aln)))
base = lambda a: a[3:] if a.startswith("NZ_") else a
rows = collections.defaultdict(list)
for (q, s), hs in hsp.items():
    ivs = [(a, b) for a, b, _, _ in hs]
    cov = cover_of(ivs, 1, qlen[q])
    w = wid2[q]
    gl, gh = int(w["gene_lo"]), int(w["gene_hi"])
    gcov = cover_of(ivs, gl, gh) / float(gh - gl + 1)
    wp = sum(p * l for _, _, p, l in hs) / float(sum(l for _, _, _, l in hs))
    rows[q].append(dict(s=s, cov=cov, covf=cov / float(qlen[q]), gcov=gcov, pid=wp))
summ, genus_rows, best_set = [], [], {}
for w in win:
    q = w["wid"]
    allr = [r for r in rows.get(q, []) if r["covf"] >= COV_MIN and r["gcov"] >= GENE_COV]
    self_acc = w["accession"]
    ext = [r for r in allr if meta.get(r["s"], ("unclassified",))[0] != "Shewanella" and base(r["s"]) != base(self_acc)]
    n_shew = len([r for r in allr if meta.get(r["s"], ("unclassified",))[0] == "Shewanella"])
    ext.sort(key=lambda r: (-r["covf"], -r["pid"], r["s"]))
    best = ext[0] if ext else None
    n_tie = sum(1 for r in ext if best and abs(r["covf"] - best["covf"]) < 1e-9 and abs(r["pid"] - best["pid"]) < 1e-9)
    tied = [r for r in ext if best and abs(r["covf"] - best["covf"]) < 1e-9 and abs(r["pid"] - best["pid"]) < 1e-9]
    assert len(tied) == n_tie
    hi = [r for r in ext if r["covf"] >= 0.9 and r["pid"] >= 99.0]
    gen_hi = collections.Counter(meta[r["s"]][0] for r in hi)
    summ.append(dict(wid=q, accession=w["accession"], species=w["species"], project=w["project"], level=w["level"], length=qlen[q], left_trunc=w["left_trunc"], right_trunc=w["right_trunc"],
                     n_ext=len(ext), n_shewanella_plasmids=n_shew, n_hi_plasmids=len({r["s"] for r in hi}), n_hi_genera=len(gen_hi), hi_genera=";".join("%s:%d" % kv for kv in gen_hi.most_common(6)),
                     best_acc=best["s"] if best else "", best_genus=meta[best["s"]][0] if best else "", best_species=meta[best["s"]][1] if best else "", best_len=meta[best["s"]][2] if best else 0,
                     best_cov=best["covf"] if best else 0.0, best_gene_cov=best["gcov"] if best else 0.0, best_pid=best["pid"] if best else 0.0, n_best_tied=n_tie,
                     tied_acc=";".join(sorted(r["s"] for r in tied)), tied_genera=";".join(sorted({meta[r["s"]][0] for r in tied})), n_tied_genera=len({meta[r["s"]][0] for r in tied})))
    if best:
        best_set[best["s"]] = meta[best["s"]]
    gb = {}
    for r in ext:
        g = meta[r["s"]][0]
        if g not in gb or (r["covf"], r["pid"]) > (gb[g]["covf"], gb[g]["pid"]):
            gb[g] = r
    gc = collections.Counter(meta[r["s"]][0] for r in ext)
    for g, c in gc.items():
        genus_rows.append((q, g, len({r["s"] for r in ext if meta[r["s"]][0] == g}), gb[g]["covf"], gb[g]["pid"]))
cols = ["wid", "accession", "species", "project", "level", "length", "left_trunc", "right_trunc", "n_ext", "n_shewanella_plasmids", "n_hi_plasmids", "n_hi_genera", "hi_genera",
        "best_acc", "best_genus", "best_species", "best_len", "best_cov", "best_gene_cov", "best_pid", "n_best_tied", "tied_acc", "tied_genera", "n_tied_genera"]
with open(OUT + "/win_plsdb.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in summ:
        fh.write("\t".join(("%.4f" % r[c]) if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
with open(OUT + "/win_genus.tsv", "w") as fh:
    fh.write("wid\tgenus\tn_plasmids\tbest_cov\tbest_pid\n")
    for r in genus_rows:
        fh.write("%s\t%s\t%d\t%.4f\t%.3f\n" % r)
# 最佳质粒的序列(给 MOB-typer 分型): 用 .fai 索引取出
acc_list = sorted(best_set)
with open(OUT + "/best_plasmids.tsv", "w") as fh:
    fh.write("accession\tgenus\tspecies\tlength\tdescription\n")
    for a in acc_list:
        g, sp, ln, ds = best_set[a]
        fh.write("%s\t%s\t%s\t%d\t%s\n" % (a, g, sp, ln, ds.replace("\t", " ")[:120]))
fai = {}
for line in open(FAI + ".fai"):                                          # .fai: 名 · 长度 · 偏移 · 每行碱基数 · 每行字节数 —— 不依赖 samtools, 按偏移直接读
    f = line.split("\t")
    fai[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))
with open(FAI, "rb") as fin, open(OUT + "/best_plasmids.fna", "w") as fo:
    for a in acc_list:
        ln, off, lb, lw = fai[a]
        nbytes = ln + (ln // lb) * (lw - lb) + (lw - lb)
        fin.seek(off)
        seq = fin.read(nbytes).decode().replace("\n", "").replace("\r", "")[:ln]
        assert len(seq) == ln, (a, len(seq), ln)
        fo.write(">%s\n" % a)
        for i in range(0, ln, 100):
            fo.write(seq[i:i + 100] + "\n")
stats = dict(minid=MINID, cov_min=COV_MIN, gene_cov_min=GENE_COV, n_windows=len(win), n_with_ext_hit=sum(1 for r in summ if r["n_ext"] > 0),
             n_best_cov90=sum(1 for r in summ if r["best_cov"] >= 0.9), n_best_cov50=sum(1 for r in summ if r["best_cov"] >= 0.5), n_best_pid99=sum(1 for r in summ if r["best_pid"] >= 99.0),
             n_best_pid995=sum(1 for r in summ if r["best_pid"] >= 99.5), n_distinct_best_plasmids=len(acc_list),
             best_genera=dict(collections.Counter(r["best_genus"] for r in summ if r["best_acc"]).most_common(12)),
             n_windows_other_shewanella_plasmid=sum(1 for r in summ if r["n_shewanella_plasmids"] > 0),
             n_tied_windows=sum(1 for r in summ if r["n_best_tied"] > 1), n_tied_multi_genus=sum(1 for r in summ if r["n_tied_genera"] > 1),
             tied_genera_min_max=[min(r["n_tied_genera"] for r in summ if r["n_tied_genera"] > 1), max(r["n_tied_genera"] for r in summ)])
json.dump(stats, open(OUT + "/plsdb_stats.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(stats, ensure_ascii=False))
for r in summ[:14]:
    print(r["wid"], r["level"][:8], r["length"], "n_ext=%d" % r["n_ext"], r["best_genus"], "cov=%.2f pid=%.2f" % (r["best_cov"], r["best_pid"]), "hi:%d plasmids/%d genera" % (r["n_hi_plasmids"], r["n_hi_genera"]))
