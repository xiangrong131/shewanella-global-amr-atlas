#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v20 · 骨架屏蔽对照: 72 个耐药岛「在别的属质粒里有一样的」是不是只因为 IS / 整合子 / 3'-CS 这类到处都有的骨架?
INPUT : 03_results/f4net/{islands.fna, isl_nodes.tsv} · 03_results/f4ctx/islands/islands.tsv · 03_results/f4net/isl_plsdb_summary.tsv(未屏蔽版,对照)
        gi/isescan/<acc>/fna/<acc>.fna.tsv · 03_results/f4ctx/integron/<acc>/…/<acc>.integrons · annot/<acc>/<acc>.gff3(Bakta)+ ice/replicon/<acc>.tsv · amr/amrfinder_all.tsv(STRESS qacE* 与 sul1)
        03_results/plsdb_blast/plsdb2025.* · PLSDB metadata
OUTPUT: 03_results/f4net/masked/{masked_islands.fna, frag_map.tsv, plsdb_raw.tsv, isl_masked.tsv, isl_masked_genus.tsv, masked_stats.json, mask_audit.tsv}

生物学问题: 「岛的序列家族跨属复发」的证据 —— 未屏蔽版 58/72 个岛在 PLSDB 里有 >= 50% 覆盖的非 Shewanella 质粒匹配 —— 会不会只是 class 1 整合子骨架 / IS / 转座子造的?
  屏蔽: ISEScan 的 IS · IntegronFinder 的 intI(complete / In0)· Bakta 产物名关键词判成 MGE 的 CDS(去 XerC/D)· AMRFinder 的 qacE* 与 sul1(class 1 的 3'-CS)—— 每段两侧各延 PAD bp;
  留下 >= MINFRAG bp 的片段去 blastn PLSDB(同未屏蔽版: megablast, E<=1e-20, >=95% 一致), 覆盖份额 = 被某条非 Shewanella 质粒的 HSP 覆盖的**未屏蔽碱基** / 未屏蔽碱基总数。
  未屏蔽碱基 < MINEVAL 的岛「不可评估」(只剩骨架), 单列个数, 不并入分子或分母。
反过来的话: 屏蔽后命中数塌到近 0 —— 「岛家族跨属复发」就只是骨架的复发, F5 c 与标题里的「recur across genera」要改写成「共享的是骨架」。
"""
import collections, csv, json, os, re, subprocess, sys
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
N = V + "/03_results/f4net"
OUT = N + "/masked"
os.makedirs(OUT, exist_ok=True)
DB = V + "/03_results/plsdb_blast/plsdb2025"
META = "${HOME}/database/plasmid_db/01_plsdb/metadata.tsv"
BLASTN = "${CONDA_PREFIX:-/opt/conda}/bin/blastn"
FLANK, PAD, MINFRAG, MINEVAL, MINID, COV_MIN, THREADS = 1000, 100, 300, 1000, 95.0, 0.5, 8
MGE = re.compile(r"transposase|integrase|recombinase|resolvase|\bIS\d+\b|insertion sequence|\bISS\w+|\bTn\d+|invertase", re.I)
XER = re.compile(r"\bXer[CD]\b|tyrosine recombinase Xer", re.I)


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def merged(ivs):
    out = []
    for a, b in sorted(ivs):
        if out and a <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


isl = tsv(V + "/03_results/f4ctx/islands/islands.tsv")
assert len(isl) == 72
seqs, cur = {}, None
for line in open(N + "/islands.fna"):
    if line.startswith(">"):
        cur = line[1:].strip()
        seqs[cur] = []
    else:
        seqs[cur].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
accs = sorted({r["accession"] for r in isl})
stress, sul1 = collections.defaultdict(list), collections.defaultdict(list)
for r in tsv(G + "/amr/amrfinder_all.tsv"):
    if r["Name"] in set(accs):
        a, b = sorted((int(r["Start"]), int(r["Stop"])))
        if r["Type"] == "STRESS" and r["Element symbol"].startswith("qacE"):
            stress[(r["Name"], r["Contig id"])].append((a, b, r["Element symbol"]))
        if r["Type"] == "AMR" and r["Element symbol"] == "sul1":
            sul1[(r["Name"], r["Contig id"])].append((a, b, "sul1"))
RL = {}
for acc in accs:
    for line in open("%s/ice/replicon/%s.tsv" % (G, acc)):
        f_ = line.rstrip("\n").split("\t")
        RL[(acc, f_[0])] = int(f_[1])
ise, inn, mge = collections.defaultdict(list), collections.defaultdict(list), collections.defaultdict(list)
mge_names = collections.Counter()
no_isescan = []
for acc in accs:
    reps = [l.rstrip("\n").split("\t") for l in open("%s/ice/replicon/%s.tsv" % (G, acc))]
    bm = {"contig_%d" % (i + 1): r[0] for i, r in enumerate(reps)}
    p = "%s/gi/isescan/%s/fna/%s.fna.tsv" % (G, acc, acc)
    if os.path.exists(p):
        for r in tsv(p):
            a, b = sorted((int(r["isBegin"]), int(r["isEnd"])))
            ise[(acc, r["seqID"])].append((a, b, "IS:" + r["family"]))
    else:
        no_isescan.append(acc)                                        # 个别基因组没有 ISEScan 结果: 这些岛只靠 Bakta 的转座酶 CDS 屏蔽 IS, 个数写进 stats
    p = "%s/03_results/f4ctx/integron/%s/Results_Integron_Finder_%s/%s.integrons" % (V, acc, acc, acc)
    if os.path.exists(p):
        for line in open(p):
            f = line.rstrip("\n").split("\t")
            if len(f) > 10 and f[7] == "protein" and f[8] == "intI" and f[10] in ("complete", "In0"):
                inn[(acc, f[1])].append((int(f[3]), int(f[4]), "intI"))
    for line in open("%s/annot/%s/%s.gff3" % (G, acc, acc)):
        if line.startswith("#") or line.startswith(">"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS" or f[0] not in bm:
            continue
        at = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        prod = at.get("product", "")
        if MGE.search(prod) and not XER.search(prod):
            mge[(acc, bm[f[0]])].append((int(f[3]), int(f[4]), "MGE"))
            mge_names[prod] += 1
# ── 逐岛屏蔽 ──
frag_rows, fa, per_island = [], open(OUT + "/masked_islands.fna", "w"), []
audit = collections.Counter()
for r in isl:
    k = "isl%d" % int(r["island"])
    acc, ctg = r["accession"], r["replicon"]
    s_, e_ = int(r["start"]), int(r["end"])
    sq = seqs[k]
    a0 = max(1, s_ - FLANK)                                          # islands.fna 的第 1 个碱基 = 复制子坐标 a0 (prep_island_net.py: a = max(1, s − FLANK))
    b0 = a0 + len(sq) - 1
    assert len(sq) == min(RL[(acc, ctg)], e_ + FLANK) - a0 + 1, (k, len(sq), a0, e_)           # 岛序列坐标与复制子坐标的换算在每个岛上都核对
    ivs = []
    for tab in (ise, inn, mge, stress, sul1):
        for a, b, kind in tab.get((acc, ctg), []):
            if b >= a0 and a <= b0:
                ivs.append((max(a - PAD, a0), min(b + PAD, b0)))
                audit[kind.split(":")[0]] += 1
    mk = merged(ivs)
    # 未屏蔽片段(island 序列坐标 1-based)
    keep, pos = [], 1
    for a, b in mk:
        a_, b_ = a - a0 + 1, b - a0 + 1
        if a_ > pos:
            keep.append((pos, a_ - 1))
        pos = max(pos, b_ + 1)
    if pos <= len(sq):
        keep.append((pos, len(sq)))
    frags = [(a, b) for a, b in keep if b - a + 1 >= MINFRAG]
    unmasked = sum(b - a + 1 for a, b in frags)
    for j, (a, b) in enumerate(frags):
        fid = "%s_f%d" % (k, j)
        fa.write(">%s\n%s\n" % (fid, sq[a - 1:b]))
        frag_rows.append((fid, k, a, b))
    per_island.append(dict(node=k, accession=acc, length=len(sq), masked_bp=len(sq) - sum(b - a + 1 for a, b in keep), unmasked_bp=unmasked, n_frag=len(frags), evaluable=int(unmasked >= MINEVAL)))
fa.close()
with open(OUT + "/frag_map.tsv", "w") as fh:
    fh.write("frag\tisland\tstart\tend\n")
    for x in frag_rows:
        fh.write("%s\t%s\t%d\t%d\n" % x)
raw = OUT + "/plsdb_raw.tsv"
if not os.path.exists(raw) or os.path.getsize(raw) == 0:
    cmd = [BLASTN, "-task", "megablast", "-query", OUT + "/masked_islands.fna", "-db", DB, "-evalue", "1e-20", "-max_target_seqs", "20000", "-num_threads", str(THREADS),
           "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen", "-out", raw + ".tmp"]
    subprocess.run(cmd, check=True)
    os.replace(raw + ".tmp", raw)
meta = {}
with open(META, encoding="utf-8") as fh:
    for rr in csv.DictReader(fh, delimiter="\t"):
        meta[rr["accession"]] = (rr["genus"] or "unclassified", rr["species"] or "")
fmap = {fid: (k, a) for fid, k, a, b in frag_rows}
hsp = collections.defaultdict(list)                                   # (island, subject) -> [(a,b)] in island coordinates
for line in open(raw):
    q, s, pid, aln, qs, qe, ss, se, ev, bs, sl = line.rstrip("\n").split("\t")
    if float(pid) < MINID:
        continue
    k, off = fmap[q]
    a, b = sorted((int(qs), int(qe)))
    hsp[(k, s)].append((a + off - 1, b + off - 1))
unm = {x["node"]: x["unmasked_bp"] for x in per_island}
iacc = {x["node"]: x["accession"] for x in per_island}
irep = {"isl%d" % int(r["island"]): r["replicon"] for r in isl}
base = lambda a: a[3:] if a.startswith("NZ_") else a
res = {x["node"]: dict(x, best_cov=0.0, best_acc="", best_genus="", n_genera50=0, n_plasmids50=0, genera50="") for x in per_island}
byk = collections.defaultdict(list)
for (k, s), ivs in hsp.items():
    byk[k].append((s, merged(ivs)))
genus_rows = []
for k, lst in byk.items():
    if not res[k]["evaluable"]:
        continue
    keep_ivs = [(fa_, fb_) for (_, kk, fa_, fb_) in frag_rows if kk == k]
    cands = []
    for s, ivs in lst:
        g = meta.get(s, ("unclassified", ""))[0]
        if g == "Shewanella" or base(s) == base(irep[k]):
            continue
        cov = sum(max(0, min(b, fb_) - max(a, fa_) + 1) for a, b in ivs for fa_, fb_ in keep_ivs)
        cands.append((cov / float(unm[k]), s, g))
    cands.sort(key=lambda x: (-x[0], x[1]))
    hit = [c for c in cands if c[0] >= COV_MIN]
    if cands:
        res[k]["best_cov"], res[k]["best_acc"], res[k]["best_genus"] = cands[0][0], cands[0][1], cands[0][2]
    gc = collections.Counter(c[2] for c in hit)
    res[k]["n_genera50"], res[k]["n_plasmids50"] = len(gc), len({c[1] for c in hit})
    res[k]["genera50"] = ";".join("%s:%d" % kv for kv in gc.most_common(6))
    for g, c in gc.items():
        genus_rows.append((k, g, c, max(x[0] for x in hit if x[2] == g)))
# 与未屏蔽版并排
unmasked_tab = {r["node"]: r for r in tsv(N + "/isl_plsdb_summary.tsv")}
fam = {}
for r in tsv(N + "/isl_nodes.tsv"):
    fam[r["node"]] = r["community"]
cols = ["node", "accession", "length", "masked_bp", "unmasked_bp", "n_frag", "evaluable", "best_cov", "best_acc", "best_genus", "n_plasmids50", "n_genera50", "genera50"]
with open(OUT + "/isl_masked.tsv", "w") as fh:
    fh.write("\t".join(cols + ["family", "unmasked_best_cov"]) + "\n")
    for k in sorted(res, key=lambda x: int(x[3:])):
        x = res[k]
        fh.write("\t".join(("%.4f" % x[c]) if isinstance(x[c], float) else str(x[c]) for c in cols) + "\t%s\t%s\n" % (fam.get(k, ""), unmasked_tab[k]["best_cov"]))
with open(OUT + "/isl_masked_genus.tsv", "w") as fh:
    fh.write("node\tgenus\tn_plasmids\tbest_cov\n")
    for x in genus_rows:
        fh.write("%s\t%s\t%d\t%.4f\n" % x)
with open(OUT + "/mask_audit.tsv", "w") as fh:
    fh.write("kind\tn_intervals\n")
    for kd, n in sorted(audit.items()):
        fh.write("%s\t%d\n" % (kd, n))
    for p_, n_ in sorted(mge_names.items(), key=lambda kv: (-kv[1], kv[0]))[:60]:
        fh.write("MGE product: %s\t%d\n" % (p_, n_))
ev = [x for x in res.values() if x["evaluable"]]
big12 = [k for k in res if fam.get(k) in ("1", "2")]
stats = dict(pad=PAD, minfrag=MINFRAG, mineval=MINEVAL, minid=MINID, cov_min=COV_MIN, n_islands=len(res), n_evaluable=len(ev), n_not_evaluable=len(res) - len(ev),
             n_cov50_masked=sum(1 for x in ev if x["best_cov"] >= 0.5), n_cov80_masked=sum(1 for x in ev if x["best_cov"] >= 0.8), n_cov90_masked=sum(1 for x in ev if x["best_cov"] >= 0.9),
             n_cov50_unmasked_same_set=sum(1 for x in ev if float(unmasked_tab[x["node"]]["best_cov"]) >= 0.5),
             n_cov50_unmasked_all=sum(1 for r in unmasked_tab.values() if float(r["best_cov"]) >= 0.5),
             fam12=dict(n=len(big12), evaluable=sum(1 for k in big12 if res[k]["evaluable"]), cov50_masked=sum(1 for k in big12 if res[k]["evaluable"] and res[k]["best_cov"] >= 0.5),
                        cov80_masked=sum(1 for k in big12 if res[k]["evaluable"] and res[k]["best_cov"] >= 0.8)),
             accessions_without_isescan=no_isescan, n_islands_without_isescan=sum(1 for r in isl if r["accession"] in no_isescan),
             median_genera50=float(np.median([x["n_genera50"] for x in ev])) if ev else 0.0, mask_intervals=dict(audit),
             median_masked_fraction=float(np.median([x["masked_bp"] / float(x["length"]) for x in res.values()])))
json.dump(stats, open(OUT + "/masked_stats.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(stats, ensure_ascii=False))
