#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT : 03_results/f3locus/blast/<acc>.tsv (prep_locus_scan.py) · backbone/cohort_qc.tsv · v10 source_data/F2_unique_membership.tsv · v12 03_results/f3/tips.tsv
OUTPUT: 03_results/f3locus/{states.tsv, states_summary.json, concordance.tsv}

D 类酶座位占据 · 第 2 步 = 判每个基因组在该座位上的状态。
座位 = 肽酶 C15(pcp) 与下游调控因子(reg)两个锚(同链、相邻); 两锚之间若有 D 类酶 = 在位; 无 D 类酶且间隙短 = 空位点; 间隙长而无 D 类酶 = 其他插入。
  锚的阈值: pcp 氨基酸一致度 >= 50% 且覆盖 >= 70%; reg >= 60% 且 >= 70%(旁系同源 LysR 型调控因子只有 ~30-34%, 阈值避开它们);
  D 类酶: 一致度 >= 40% 且覆盖 >= 60%(三个本属谱系互相 ~55%; OXA-1/-10 等获得性类 < 40%, 不在此座位查找之列)。
  判型(间隙 = pcp 与 reg 内侧端点之间的碱基数): D 类酶在两锚之间且间隙 <= 2,500 bp → 在位; > 2,500 bp → 在位但座位内另有内容;
  无 D 类酶且间隙 <= 700 bp → 空位点; 700-8,000 bp → 其他插入; 找到一个锚而另一个锚在该方向 8 kb 内没出现:
  若 contig 在那个方向上不足 8 kb → 断在 contig 上(无法判); 否则 → 锚被移位(重排)。两个锚都没找到 → 座位缺失。
自检(已知答案): v10 membership 里 876 个 D 类酶命中, 其中本属三谱系 + OXA-900-like 的命中应判『在位』; 报召回与失败原因。
"""
import collections, csv, json, os
G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
V10 = G + "/GigaScience_revision_v10_20260930"
OUT = V + "/03_results/f3locus"
BL = OUT + "/blast"
LEN_BP = {}


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


T = {"pcp": (50.0, 0.70), "reg": (60.0, 0.70), "oxa": (40.0, 0.60)}
GAP_FULL, GAP_EMPTY, GAP_MAX, FLANK_NEED = 2500, 700, 8000, 8000
LIN = {"OXA55": "OXA-55-like", "OXA48": "OXA-48-like", "OXA548": "OXA-548-like", "OXA900": "OXA-900-like"}


def parse(acc):
    hs = collections.defaultdict(list)
    for line in open("%s/%s.tsv" % (BL, acc)):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        q, ctg = f[0], f[1]
        pid, ql, qs, qe, ss, se = float(f[2]), int(f[4]), int(f[5]), int(f[6]), int(f[7]), int(f[8])
        bits = float(f[10])
        role, var = q.split("_")
        strand = "+" if ss < se else "-"
        hs[(role, var, ctg, strand)].append((min(ss, se), max(ss, se), pid, ql, qs, qe, bits))
    return hs


def regions(hs, role):
    """同一查询、同一 contig 与链上相邻(<=2 kb)的 HSP 合并成一个区域; 覆盖 = 查询坐标并集 / 查询长度; 一致度 = 长度加权。"""
    out = []
    thr_pid, thr_cov = T[role]
    for (r, var, ctg, strand), lst in hs.items():
        if r != role:
            continue
        lst = sorted(lst)
        cur = None
        grp = []
        for h in lst:
            if cur is not None and h[0] - cur[1] <= 2000:
                grp[-1].append(h)
                cur = (cur[0], max(cur[1], h[1]))
            else:
                grp.append([h])
                cur = (h[0], h[1])
        for g in grp:
            lo, hi = min(x[0] for x in g), max(x[1] for x in g)
            ql = g[0][3]
            cov_set = set()
            for x in g:
                cov_set.update(range(x[4], x[5] + 1))
            cov = len(cov_set) / ql
            w = sum((x[5] - x[4] + 1) for x in g)
            pid = sum(x[2] * (x[5] - x[4] + 1) for x in g) / w
            bits = sum(x[6] for x in g)
            if pid >= thr_pid and cov >= thr_cov:
                out.append(dict(role=role, var=var, ctg=ctg, strand=strand, lo=lo, hi=hi, pid=pid, cov=cov, bits=bits))
    # 同一位置多个变体查询只留得分最高者
    out.sort(key=lambda x: -x["bits"])
    keep = []
    for x in out:
        if not any(k["ctg"] == x["ctg"] and k["strand"] == x["strand"] and min(k["hi"], x["hi"]) - max(k["lo"], x["lo"]) > 0.5 * (x["hi"] - x["lo"]) for k in keep):
            keep.append(x)
    return keep


qc = tsv(G + "/backbone/cohort_qc.tsv")
# contig 长度(读 fasta 头里不方便, 用 genomes 的 fai 式扫描太慢: 直接从 blast 之外的 faidx 缓存读)
LENF = OUT + "/contig_lengths.tsv"
if not os.path.exists(LENF):
    import gzip
    with open(LENF, "w") as fo:
        for r in qc:
            acc = r["accession"]
            name, n = None, 0
            with gzip.open("%s/genomes/%s.fna.gz" % (G, acc), "rt") as fh:
                for line in fh:
                    if line.startswith(">"):
                        if name:
                            fo.write("%s\t%s\t%d\n" % (acc, name, n))
                        name, n = line[1:].split()[0], 0
                    else:
                        n += len(line.strip())
            if name:
                fo.write("%s\t%s\t%d\n" % (acc, name, n))
CL = {}
for line in open(LENF):
    a, c, n = line.rstrip("\n").split("\t")
    CL[(a, c)] = int(n)

rows = []
for r in qc:
    acc = r["accession"]
    hs = parse(acc)
    P, R, O = regions(hs, "pcp"), regions(hs, "reg"), regions(hs, "oxa")
    best = None
    # 以 pcp 为起点找 reg
    for p in P:
        d = 1 if p["strand"] == "-" else -1
        for q in R:
            if q["ctg"] != p["ctg"] or q["strand"] != p["strand"]:
                continue
            gap = (q["lo"] - p["hi"] - 1) if d == 1 else (p["lo"] - q["hi"] - 1)
            if -60 <= gap <= GAP_MAX:
                if best is None or abs(gap) < abs(best[2]):
                    best = (p, q, gap, d)
    st = dict(accession=acc, species=r["ani_species"], project=r["bioproject"], level=r["assembly_level"], qc=r["qc_status"], niche=r["niche"])
    # 全基因组 D 类酶命中(座位内外)
    st["n_oxa_regions"] = len(O)
    if best is not None:
        p, q, gap, d = best
        lo_, hi_ = (p["hi"], q["lo"]) if d == 1 else (q["hi"], p["lo"])
        inside = [o for o in O if o["ctg"] == p["ctg"] and min(o["hi"], hi_) - max(o["lo"], lo_) >= 0.7 * (o["hi"] - o["lo"] + 1)]
        outside = [o for o in O if o not in inside]
        ox = max(inside, key=lambda o: o["bits"]) if inside else None
        if ox is not None:
            state = "oxa_at_locus" if gap <= GAP_FULL else "oxa_at_locus_extra"
        else:
            state = "empty_site" if gap <= GAP_EMPTY else "other_insertion"
        st.update(state=state, contig=p["ctg"], strand=p["strand"], gap_bp=gap, pcp_lo=p["lo"], pcp_hi=p["hi"], pcp_pid="%.1f" % p["pid"], reg_lo=q["lo"], reg_hi=q["hi"], reg_pid="%.1f" % q["pid"],
                  interval_lo=lo_, interval_hi=hi_, oxa_lineage=LIN[ox["var"]] if ox else "", oxa_pid="%.1f" % ox["pid"] if ox else "", n_oxa_at_locus=len(inside), n_oxa_elsewhere=len(outside),
                  oxa_lo=ox["lo"] if ox else "", oxa_hi=ox["hi"] if ox else "")
    else:
        # 找到一个锚、另一个锚缺 → 看 contig 是否在该方向断了
        state = "locus_absent"
        info = dict(contig="", strand="", gap_bp="", pcp_lo="", pcp_hi="", pcp_pid="", reg_lo="", reg_hi="", reg_pid="", interval_lo="", interval_hi="", oxa_lineage="", oxa_pid="", n_oxa_at_locus=0,
                    n_oxa_elsewhere=len(O), oxa_lo="", oxa_hi="")
        cand = []
        for p in P:
            d = 1 if p["strand"] == "-" else -1
            room = (CL[(acc, p["ctg"])] - p["hi"]) if d == 1 else (p["lo"] - 1)
            cand.append(("pcp", p, room))
        for q in R:
            d = -1 if q["strand"] == "-" else 1          # reg 与 pcp 同链: reg 在 pcp 的同一方向上; 向 pcp 一侧是 -d
            room = (q["lo"] - 1) if q["strand"] == "-" else (CL[(acc, q["ctg"])] - q["hi"])
            cand.append(("reg", q, room))
        if cand:
            role, x, room = max(cand, key=lambda c: c[2])
            state = "contig_ends" if room < FLANK_NEED else "anchor_displaced"
            info.update(contig=x["ctg"], strand=x["strand"], pcp_pid="%.1f" % x["pid"] if role == "pcp" else "", reg_pid="%.1f" % x["pid"] if role == "reg" else "")
        st.update(state=state, **info)
    rows.append(st)

cols = ["accession", "species", "project", "level", "qc", "niche", "state", "contig", "strand", "gap_bp", "pcp_lo", "pcp_hi", "pcp_pid", "reg_lo", "reg_hi", "reg_pid", "interval_lo", "interval_hi",
        "oxa_lineage", "oxa_pid", "oxa_lo", "oxa_hi", "n_oxa_at_locus", "n_oxa_elsewhere", "n_oxa_regions"]
with open(OUT + "/states.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for s in rows:
        fh.write("\t".join(str(s.get(c, "")) for c in cols) + "\n")

# ───────── 自检: 已知的 876 个命中 ─────────
mem = tsv(V10 + "/source_data/F2_unique_membership.tsv")
tips = tsv(V + "/03_results/f3/tips.tsv")
lin_rep = {t["id"]: t["lineage"] for t in tips if t["kind"] == "S"}
by_acc = {s["accession"]: s for s in rows}
conc = collections.Counter()
conc_rows = []
for m in mem:
    lin = lin_rep[m["representative"]]
    s = by_acc[m["accession"]]
    a, b = int(m["start"]), int(m["stop"])
    at_locus = False
    if s["state"] in ("oxa_at_locus", "oxa_at_locus_extra") and s["contig"] == m["contig"]:
        at_locus = (min(b, int(s["interval_hi"])) - max(a, int(s["interval_lo"])) + 1) >= 0.7 * (b - a + 1)
    key = (lin, "at_locus" if at_locus else "state:" + s["state"])
    conc[key] += 1
    conc_rows.append(dict(seq_id=m["seq_id"], accession=m["accession"], lineage=lin, state=s["state"], at_locus=int(at_locus)))
with open(OUT + "/concordance.tsv", "w") as fh:
    fh.write("seq_id\taccession\tlineage\tgenome_state\tat_locus\n")
    for r in conc_rows:
        fh.write("%s\t%s\t%s\t%s\t%d\n" % (r["seq_id"], r["accession"], r["lineage"], r["state"], r["at_locus"]))

cnt = collections.Counter(s["state"] for s in rows)
summ = dict(n_genomes=len(rows), states=dict(cnt), concordance={"%s|%s" % k: v for k, v in sorted(conc.items())},
            thresholds=dict(T=T, gap_full=GAP_FULL, gap_empty=GAP_EMPTY, gap_max=GAP_MAX, flank_need=FLANK_NEED))
json.dump(summ, open(OUT + "/states_summary.json", "w"), ensure_ascii=False, indent=1)
print("== 基因组状态 ==")
for k, v in cnt.most_common():
    print("  %-20s %d" % (k, v))
print("== 已知命中 vs 座位判定(行=谱系) ==")
lins = sorted({k[0] for k in conc})
for l in lins:
    tot = sum(v for (a, b), v in conc.items() if a == l)
    print("  %-14s n=%3d  %s" % (l, tot, {b: v for (a, b), v in sorted(conc.items()) if a == l}))
