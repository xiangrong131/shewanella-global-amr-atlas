#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
临床 blaOXA-48 质粒普查: 同一套 ISEScan, 逐个看 blaOXA-48 两侧的 IS(J7 的统计版; 图 3 a 里的 3 条质粒只是其中按大小挑的三档代表)。
INPUT : 03_results/f3ctx/ref_tn1999/amr.tsv(PLSDB 2025 自带的 AMRFinderPlus 命中) · PLSDB sequences.fasta + .fai
        census/isescan/windows.fna.tsv(ISEScan 输出, 由 run_isescan_census.sh 产生, 长任务产物视为输入; 缺则只写窗口并提示)
OUTPUT: 03_results/f3ctx/ref_tn1999/census/{windows.fna, windows_meta.tsv} · {census_hits.tsv, census_summary.json}(有 ISEScan 输出时)

窗口 = blaOXA-48 基因两侧各 LEN bp(环形质粒绕回; 质粒短于窗口时取整条质粒绕基因居中), 朝向统一成基因在 '+' 链, 基因占窗口的 [LEN+1, LEN+基因长]。
入选 = amr.tsv 里 gene_symbol == blaOXA-48 且 identity >= 99.5%、coverage >= 99% 的每个命中(同一质粒有多个拷贝就多个窗口)。
每个窗口量: 基因左/右两侧最近 IS 的间距(bp)与家族; 「复合转座子样」= 两侧 1.5 kb 内都有同家族 IS。
"""
import collections, csv, json, os, sys

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
R = V + "/03_results/f3ctx/ref_tn1999"
OUT = R + "/census"
PL = "${HOME}/database/plasmid_db/01_plsdb/sequences.fasta"
LEN = 5000
COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")
os.makedirs(OUT, exist_ok=True)


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


fai = {}
for line in open(PL + ".fai"):
    f = line.rstrip("\n").split("\t")
    fai[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))


def get(acc):
    n, off, lbases, lwidth = fai[acc]
    with open(PL, "rb") as fh:
        fh.seek(off)
        raw = fh.read(n + (n // lbases) * (lwidth - lbases) + 2).decode().replace("\n", "")
    assert len(raw) >= n
    return raw[:n]


hits = [r for r in tsv(R + "/amr.tsv") if r["gene_symbol"] == "blaOXA-48" and float(r["sequence_identity"] or 0) >= 99.5 and float(r["coverage_percentage"] or 0) >= 99]
hits.sort(key=lambda r: (r["NUCCORE_ACC"], int(r["input_gene_start"])))
print("blaOXA-48 命中 %d 个 / %d 条质粒" % (len(hits), len({r["NUCCORE_ACC"] for r in hits})))
meta, nshort, missing = [], 0, []
with open(OUT + "/windows.fna", "w") as fo:
    for r in hits:
        acc = r["NUCCORE_ACC"]
        if acc not in fai or int(r["input_gene_start"]) >= int(r["input_gene_stop"]):
            missing.append(acc)                    # 序列库里没有这条(PLSDB 版本差)或基因坐标跨原点: 不入窗口, 计数写进汇总
            continue
        s = get(acc)
        n = len(s)
        a, b = int(r["input_gene_start"]), int(r["input_gene_stop"])
        glen = b - a + 1
        minus = r["strand_orientation"] == "-"
        ext = s + s + s
        if n >= glen + 2 * LEN:
            w = ext[n + a - 1 - LEN:n + b + LEN]
            gs = LEN + 1
        else:                                      # 质粒比窗口还短: 整条质粒绕基因居中
            nshort += 1
            k = (a - 1 - (n - glen) // 2) % n
            w = (s[k:] + s[:k])
            gs = (n - glen) // 2 + 1
        if minus:
            w = w[::-1].translate(COMP)
            gs = len(w) - (gs + glen - 1) + 1
        ge = gs + glen - 1
        wid = "%s|%d-%d|%s" % (acc, a, b, "-" if minus else "+")
        fo.write(">%s\n%s\n" % (wid, w))
        meta.append(dict(window=wid, accession=acc, plasmid_bp=n, gene_start=a, gene_stop=b, strand="-" if minus else "+", window_bp=len(w), gene_lo=gs, gene_hi=ge))
with open(OUT + "/windows_meta.tsv", "w") as fh:
    cols = list(meta[0].keys())
    fh.write("\t".join(cols) + "\n")
    for m in meta:
        fh.write("\t".join(str(m[c]) for c in cols) + "\n")
print("窗口 %d 个(其中 %d 条质粒短于窗口, 取整条); 因序列库无此条/坐标跨原点而未入窗口 %d 个" % (len(meta), nshort, len(missing)))

isf = OUT + "/isescan/windows.fna.tsv"
if not os.path.exists(isf):
    sys.exit("缺 ISEScan 输出(%s): 先跑 run_isescan_census.sh(长任务, 产物视为输入)" % isf)
isr = collections.defaultdict(list)
for r in tsv(isf):
    a, b = sorted((int(r["isBegin"]), int(r["isEnd"])))
    isr[r["seqID"]].append((a, b, r["family"]))
rows = []
for m in meta:
    gs, ge = m["gene_lo"], m["gene_hi"]
    left = [(gs - b - 1, fam) for a, b, fam in isr.get(m["window"], []) if b < gs]
    right = [(a - ge - 1, fam) for a, b, fam in isr.get(m["window"], []) if a > ge]
    over = [fam for a, b, fam in isr.get(m["window"], []) if not (b < gs or a > ge)]
    L = min(left) if left else (None, "")
    Rr = min(right) if right else (None, "")
    rows.append(dict(window=m["window"], accession=m["accession"], window_bp=m["window_bp"], n_is=len(isr.get(m["window"], [])), overlap_is=";".join(over),
                     left_gap="" if L[0] is None else L[0], left_family=L[1], right_gap="" if Rr[0] is None else Rr[0], right_family=Rr[1]))
cols = list(rows[0].keys())
with open(OUT + "/census_hits.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")


def within(r, side, d):
    g = r[side + "_gap"]
    return g != "" and int(g) <= d


n = len(rows)
sm = dict(n_hits_selected=len(hits), n_hits_not_windowed=len(missing), n_windows=n, n_plasmids=len({r["accession"] for r in rows}), n_short_plasmid_windows=nshort, window_flank_bp=LEN,
          any_is_5kb=sum(1 for r in rows if within(r, "left", 5000) or within(r, "right", 5000)),
          any_is_1500=sum(1 for r in rows if within(r, "left", 1500) or within(r, "right", 1500)),
          both_sides_1500=sum(1 for r in rows if within(r, "left", 1500) and within(r, "right", 1500)),
          both_sides_1500_same_family=sum(1 for r in rows if within(r, "left", 1500) and within(r, "right", 1500) and r["left_family"] == r["right_family"]),
          both_sides_1500_IS4=sum(1 for r in rows if within(r, "left", 1500) and within(r, "right", 1500) and r["left_family"] == "IS4" == r["right_family"]),
          overlap_is=sum(1 for r in rows if r["overlap_is"]),
          nearest_family_within_1500=dict(collections.Counter(min(((int(r[s + "_gap"]), r[s + "_family"]) for s in ("left", "right") if within(r, s, 1500)))[1] for r in rows if within(r, "left", 1500) or within(r, "right", 1500))),
          nearest_gap_median=sorted(min(int(r[s + "_gap"]) for s in ("left", "right") if r[s + "_gap"] != "") for r in rows if r["left_gap"] != "" or r["right_gap"] != "")[sum(1 for r in rows if r["left_gap"] != "" or r["right_gap"] != "") // 2])
json.dump(sm, open(OUT + "/census_summary.json", "w"), indent=1, ensure_ascii=False)
print(json.dumps(sm, ensure_ascii=False))
