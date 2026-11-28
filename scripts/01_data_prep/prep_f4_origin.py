#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v26 · F4 c 的数据: 携带 blaNDM-1 的 16 条序列(10 个完整基因组的复制子 + 6 条 >= 100 kb 的草图 contig)逐 500 bp 的格子里『这一段与谁一致』—— 与别的属的质粒(PLSDB 2025, >= 98% 一致、HSP >= 1 kb)· 只与别的 Shewanella 质粒 · PLSDB 里没有。
INPUT : 03_results/f_ndm1/origin_blast/{queries.tsv, STAMP.json, <acc>.tsv}(run_f4_origin_blast.py, 长任务; 本脚本核对 STAMP 与当前的 windows.tsv 一致)· 03_results/f_ndm1/windows/windows.tsv ·
        PLSDB metadata.tsv(subject 的属 / 目)· amr/amrfinder_all.tsv(Type == AMR; 与 f4ctx/arg_context.tsv 在 10 个完整基因组上逐行核对)· 03_results/f_ndm1/panels/{tree_tips, replicon_rows}.tsv
OUTPUT: 03_results/f_ndm1/panels/{origin_rows.tsv, origin_segments.tsv, origin_features.tsv, origin_stats.json}

定义(本脚本只用这一处, 图 / 图注 / 台账都读它写的表):
  序列 = blaNDM-1 携带者(windows.tsv 的 symbol == blaNDM-1)里: 完整基因组的 blaNDM-1 复制子(不论大小)· 草图 contig 取长度 >= 100 kb 的; 染色体只取 blaNDM-1 两侧各 130 kb。
  格子 = 500 bp。某类 subject 的 HSP(一致度 >= 98%, 比对长度 >= 1,000 bp)的并集覆盖该格 >= 一半, 这一格就『被该类共享』。subject = PLSDB 里除序列自己(登记号)以外的质粒。
  类别(互斥, 按优先级): G = 被非 Shewanella 属的质粒共享 · S = 只被别的 Shewanella 质粒共享 · N = 都没有。G 里再记录是否被肠杆菌目的质粒共享(E)。
  岛 = 以 blaNDM-1 所在的格子为中心, 向两侧扩展到最远的 G 格, 允许 <= 2 个连续的非 G 格(1 kb)的间断。被别的属的质粒共享的格子占画出范围 >= 80% 的序列记为整条(whole), 不再谈『岛』。
坐标: x(kb) = 离 blaNDM-1 中点的距离。环状复制子(NCBI 记录 circular, replicon_topology.tsv)以 blaNDM-1 为 0 展开, 范围 (-L/2, L/2]; 草图 contig 是线性的, 取 [-p, L-p] 与 ±130 kb 的交;
      染色体窗口 ±130 kb。画出的范围 = 这几个范围; 比例统计都按画出的范围算(整条序列的比例另列 frac_other_all)。
"""
import collections, csv, hashlib, json, math, os, sys
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
R = V + "/03_results"
P = R + "/f_ndm1/panels"
BL = R + "/f_ndm1/origin_blast"
META = "${HOME}/database/plasmid_db/01_plsdb/metadata.tsv"
BIN, MIN_ID, MIN_LEN, COVER, GAP_BINS, WHOLE = 500, 98.0, 1000, 0.5, 2, 0.8
HALF = 130000


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ───── 输入核对: 长任务的产物对应当前的 windows.tsv ─────
stamp = json.load(open(BL + "/STAMP.json"))
q = tsv(BL + "/queries.tsv")
win = {r["accession"]: r for r in tsv(R + "/f_ndm1/windows/windows.tsv") if r["symbol"] == "blaNDM-1" and (r["level"] == "Complete Genome" or int(r["contig_len"]) >= stamp["min_contig_bp"])}
assert len(q) == 16 == len(win) == stamp["n_queries"] and {r["accession"] for r in q} == set(win), "长任务的序列集与当前 windows.tsv 不一致"
assert stamp["view_half_bp"] == HALF and stamp["min_hsp_len"] <= MIN_LEN and stamp["perc_identity"] <= MIN_ID
for r in q:
    w = win[r["accession"]]
    assert r["contig"] == w["contig"] and int(r["contig_len"]) == int(w["contig_len"]) and abs(float(r["ndm_mid"]) - (int(w["gene_start"]) + int(w["gene_stop"])) / 2.0) < 1e-9, r["accession"]
    body = open("%s/queries/%s.fna" % (BL, r["accession"]), "rb").read()
    assert hashlib.md5(body).hexdigest() == r["md5"] == stamp["queries"][r["accession"]], ("查询序列的 md5 与 STAMP 不一致", r["accession"])
meta = {m["accession"]: m for m in tsv(META)}
tips = {r["accession"]: r for r in tsv(P + "/tree_tips.tsv")}
repm = {r["accession"]: r for r in tsv(P + "/replicon_rows.tsv")}
topo = {r["accession"]: r for r in tsv(P + "/replicon_topology.tsv")}
assert set(r["accession"] for r in q) <= set(tips), "16 条序列的基因组必须都在 b 的 84 个携带者里"
assert set(repm) <= set(r["accession"] for r in q) and len(repm) == 10, "v25 的 10 个完整基因组复制子必须都在这 16 条里"

# ───── 耐药基因: amrfinder_all(Type == AMR)在这 16 条序列上; 与 arg_context 在 10 个完整基因组上逐行核对 ─────
amr = collections.defaultdict(list)
for r in tsv(G + "/amr/amrfinder_all.tsv"):
    if r["Type"] == "AMR":
        amr[(r["Name"], r["Contig id"])].append(r)
argc = collections.defaultdict(set)
for r in tsv(R + "/f4ctx/arg_context.tsv"):
    argc[(r["accession"], r["contig"])].add((int(r["start"]), int(r["stop"]), r["symbol"], r["drug_class"]))
for a, rm in repm.items():
    got = {(int(x["Start"]), int(x["Stop"]), x["Element symbol"], x["Class"]) for x in amr[(a, rm["contig"])]}
    assert got == argc[(a, rm["contig"])], ("amrfinder_all 与 arg_context 在完整基因组复制子上不一致", a)


def is_self(sid, contig):
    return sid in (contig, contig.replace("NZ_", ""), "NZ_" + contig)


def cover_frac(L, ivs):
    """ivs: [(a, b)](1 起, 闭区间)→ 每个 BIN 格被并集覆盖的比例(长度 L 的序列)。"""
    d = np.zeros(L + 2, dtype=np.int32)
    if ivs:
        a = np.array([x[0] for x in ivs])
        b = np.array([x[1] for x in ivs])
        np.add.at(d, a, 1)
        np.add.at(d, b + 1, -1)
    cov = (np.cumsum(d)[1:L + 1] > 0).astype(np.int64)
    cs = np.concatenate([[0], np.cumsum(cov)])
    nb = (L + BIN - 1) // BIN
    lo = np.arange(nb) * BIN
    hi = np.minimum(L, lo + BIN)
    return (cs[hi] - cs[lo]) / (hi - lo).astype(float)


rows, segs, feats = [], [], []
for qr in q:
    a, ctg = qr["accession"], qr["contig"]
    L, Lc = int(qr["query_len"]), int(qr["contig_len"])
    p_c = float(qr["ndm_mid"])                                              # contig 坐标里的 blaNDM-1 中点
    pq = float(qr["ndm_mid_in_query"])                                      # 查询序列坐标里的中点
    s0 = int(qr["window_start"])
    chrom = Lc > 1000000
    if chrom:
        mode = "window"
        assert Lc == int(topo[a]["slen"]) and topo[a]["topology"] == "circular"
    elif a in repm:
        mode = "circular"
        assert topo[a]["topology"] == "circular", ("复制子不是环状, 展开不成立", a)
    else:
        mode = "linear"
    # —— HSP → 各类 subject 的覆盖 ——
    ivs = {"G": [], "S": [], "E": []}
    n_self = 0
    for x in tsv(BL + "/%s.tsv" % a):
        sid, pid, alen = x["sseqid"], float(x["pident"]), int(x["length"])
        if pid < MIN_ID or alen < MIN_LEN:
            continue
        if is_self(sid, ctg):
            n_self += 1
            continue
        m = meta[sid]                                                       # PLSDB 的每个 subject 都必须在 metadata 里(不在 → KeyError, 不静默跳过)
        s_, e_ = sorted((int(x["qstart"]), int(x["qend"])))
        if m["genus"] == "Shewanella":
            ivs["S"].append((s_, e_))
        else:
            ivs["G"].append((s_, e_))
            if m["order"] == "Enterobacterales":
                ivs["E"].append((s_, e_))
    fG, fS, fE = cover_frac(L, ivs["G"]), cover_frac(L, ivs["S"]), cover_frac(L, ivs["E"])
    nb = len(fG)
    cls = np.where(fG >= COVER, "G", np.where(fS >= COVER, "S", "N"))
    entf = fE >= COVER
    # —— 格子 → x(bp), 画出的范围与端点 ——
    binlen = np.minimum(L, (np.arange(nb) + 1) * BIN) - np.arange(nb) * BIN
    parts = []                                                              # (x0, x1, 格号)
    if mode == "circular":
        for k in range(nb):
            u0 = k * BIN
            xa = ((u0 - p_c + L / 2.0) % L) - L / 2.0
            xb = xa + binlen[k]
            if xb > L / 2.0 + 1e-9:                                         # 跨切点: 拆成两段
                parts.append((xa, L / 2.0, k))
                parts.append((-L / 2.0, xb - L, k))
            else:
                parts.append((xa, xb, k))
        x_lo, x_hi, end_l, end_r = -L / 2.0, L / 2.0, "circle", "circle"
        xs = lambda u: ((u - p_c + L / 2.0) % L) - L / 2.0
    elif mode == "linear":
        lo_, hi_ = max(-p_c, -HALF), min(L - p_c, HALF)
        for k in range(nb):
            u0 = k * BIN
            xa, xb = u0 - p_c, u0 - p_c + binlen[k]
            xa, xb = max(xa, lo_), min(xb, hi_)
            if xb > xa:
                parts.append((xa, xb, k))
        x_lo, x_hi = lo_, hi_
        end_l = "cut" if -p_c < -HALF else "contig"
        end_r = "cut" if L - p_c > HALF else "contig"
        xs = lambda u: u - p_c
    else:                                                                   # 染色体窗口: 查询序列 = blaNDM-1 两侧各 HALF
        for k in range(nb):
            u0 = k * BIN
            parts.append((u0 - pq, u0 - pq + binlen[k], k))
        x_lo, x_hi, end_l, end_r = -pq, L - pq, "cut", "cut"
        xs = lambda u: u - pq
    parts.sort(key=lambda t: (t[0], t[1]))
    # —— 合并成连续的同类段(画出来的就是这张表) ——
    runs = []
    for x0, x1, k in parts:
        c = str(cls[k])
        if runs and runs[-1][2] == c and abs(runs[-1][1] - x0) < 1e-6:
            runs[-1][1] = x1
        else:
            runs.append([x0, x1, c])
    tot = sum(r[1] - r[0] for r in runs)
    assert abs(tot - (x_hi - x_lo)) < 1e-3 * 1000, (a, tot, x_hi - x_lo)
    frac = {c: sum(r[1] - r[0] for r in runs if r[2] == c) / tot for c in "GSN"}
    frac_ent = sum(x1 - x0 for x0, x1, k in parts if cls[k] == "G" and entf[k]) / max(1.0, sum(x1 - x0 for x0, x1, k in parts))
    # 整条序列(不只画出的范围)里被别的属共享的比例
    frac_all = float(np.sum(binlen[cls == "G"]) / np.sum(binlen))
    # —— 岛: 以 blaNDM-1 所在格子为中心的最远 G 格(允许 <= GAP_BINS 个非 G 格的间断) ——
    pnd = pq if mode == "window" else p_c
    k0 = min(nb - 1, int((pnd - 1) // BIN))
    assert cls[k0] == "G", ("blaNDM-1 所在的格子不是 G(模块本身应与别的属的质粒一致)", a, cls[k0])
    circ = mode == "circular"
    isG = cls == "G"
    at = (lambda j: bool(isG[j % nb])) if circ else (lambda j: bool(0 <= j < nb and isG[j]))
    lo = hi = k0
    while hi - lo + 1 < nb:
        moved = False
        for st in range(1, GAP_BINS + 2):
            if hi - lo + 1 < nb and at(lo - st):
                lo -= st
                moved = True
                break
        for st in range(1, GAP_BINS + 2):
            if hi - lo + 1 < nb and at(hi + st):
                hi += st
                moved = True
                break
        if not moved:
            break
    span = min(nb, hi - lo + 1)
    island_bp = float(sum(binlen[(lo + i) % nb] for i in range(span)))
    whole = int(frac["G"] >= WHOLE)
    if whole:
        i_lo = i_hi = float("nan")
    else:
        i_lo = xs(((lo % nb) if circ else lo) * BIN)
        i_hi = xs(min(L, (((hi % nb) if circ else hi) + 1) * BIN))
        assert i_hi > i_lo, ("岛的两端在展开后颠倒(岛跨过了环状切点)", a, i_lo, i_hi)
    # —— 耐药基因(x 坐标; 画出的范围内) ——
    def to_u(c):                                                            # contig 坐标(1 起)→ 查询序列坐标
        return ((c - 1 - s0) % Lc) + 1 if chrom else c
    n_arg = n_in = n_isl_arg = n_isl_arg_sh = 0
    for x in amr[(a, ctg)]:
        s_, e_ = sorted((int(x["Start"]), int(x["Stop"])))
        us, ue = to_u(s_), to_u(e_)
        if chrom and not (1 <= us <= L and 1 <= ue <= L and ue >= us):
            continue                                                        # 窗口外(含跨窗口边界)的不画
        mid = (us + ue) / 2.0
        if mode == "circular":
            def w_(c):
                return ((c - p_c + L / 2.0) % L) - L / 2.0
            xa_, xb_ = w_(us), w_(ue)
            segsx = [(xa_, xb_)] if (xb_ >= xa_ - 1e-9 and (ue - us) < L / 2.0) else [(xa_, L / 2.0), (-L / 2.0, xb_)]
        else:
            off = pq if mode == "window" else p_c
            segsx = [(us - off, ue - off)]
        kk = min(nb - 1, int((mid - 1) // BIN))
        for part_i, (x0, x1) in enumerate(segsx):
            if x1 < x_lo or x0 > x_hi:
                continue
            feats.append(dict(accession=a, kind="arg", name=x["Element symbol"], cls=x["Class"], x0=max(x0, x_lo) / 1000.0, x1=min(x1, x_hi) / 1000.0, part=part_i, shared=int(cls[kk] == "G")))
        if not (xs(mid) < x_lo or xs(mid) > x_hi):
            n_arg += 1
            n_in += int(cls[kk] == "G")
            if not whole and i_lo <= xs(mid) <= i_hi:                                         # 岛内的耐药基因(中点在岛的两端之间)
                n_isl_arg += 1
                n_isl_arg_sh += int(cls[kk] == "G")
    assert sum(1 for f in feats if f["accession"] == a and f["name"] == "blaNDM-1" and f["part"] == 0) == 1, ("blaNDM-1 必须恰好画出一个", a)
    t = tips[a]
    rm = repm.get(a)
    rows.append(dict(accession=a, group=t["group"], species=win[a]["species"], level=win[a]["level"], contig=ctg, topology=mode, seq_bp=Lc, view_bp=int(round(x_hi - x_lo)), x_lo_kb=x_lo / 1000.0, x_hi_kb=x_hi / 1000.0,
                     end_left=end_l, end_right=end_r, mob_rep=("IncC" if rm and "IncC" in rm["rep_types"] else "-"), frac_other=frac["G"], frac_shew=frac["S"], frac_none=frac["N"], frac_other_ent=frac_ent,
                     frac_other_all=frac_all, island_lo_kb=i_lo / 1000.0, island_hi_kb=i_hi / 1000.0, island_kb=(float("nan") if whole else island_bp / 1000.0), whole=whole, n_arg=n_arg, n_arg_other=n_in,
                     n_arg_island=(-1 if whole else n_isl_arg), n_arg_island_shared=(-1 if whole else n_isl_arg_sh), view_shared_kb=frac["G"] * (x_hi - x_lo) / 1000.0,
                     n_self_hsp=n_self, country=win[a]["country"], year=win[a]["year"], lineage=t["lineage"], type=t["type"], source=t["source"], is_chromosome=int(chrom)))
    for x0, x1, c in runs:
        segs.append(dict(accession=a, x0=x0 / 1000.0, x1=x1 / 1000.0, cls=c))
rows.sort(key=lambda r: (r["is_chromosome"], -r["frac_other"], -r["seq_bp"], r["accession"]))
for i, r in enumerate(rows):
    r["pos"] = i
rcols = ["pos", "accession", "group", "species", "level", "contig", "topology", "seq_bp", "view_bp", "x_lo_kb", "x_hi_kb", "end_left", "end_right", "mob_rep", "frac_other", "frac_shew", "frac_none", "frac_other_ent",
         "frac_other_all", "island_lo_kb", "island_hi_kb", "island_kb", "whole", "n_arg", "n_arg_other", "n_arg_island", "n_arg_island_shared", "view_shared_kb", "n_self_hsp", "country", "year", "lineage", "type", "source", "is_chromosome"]
fm = lambda v: ("%.4f" % v) if isinstance(v, float) else str(v)
with open(P + "/origin_rows.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\t".join(rcols) + "\n")
    for r in rows:
        fh.write("\t".join(fm(r[c]) for c in rcols) + "\n")
order = {r["accession"]: r["pos"] for r in rows}
with open(P + "/origin_segments.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("pos\taccession\tx0_kb\tx1_kb\tcls\n")
    for s in sorted(segs, key=lambda s: (order[s["accession"]], s["x0"], s["x1"])):
        fh.write("%d\t%s\t%.4f\t%.4f\t%s\n" % (order[s["accession"]], s["accession"], s["x0"], s["x1"], s["cls"]))
with open(P + "/origin_features.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("pos\taccession\tkind\tname\tcls\tx0_kb\tx1_kb\tpart\tshared\n")
    for f in sorted(feats, key=lambda f: (order[f["accession"]], f["x0"], f["x1"], f["name"], f["part"])):
        fh.write("%d\t%s\t%s\t%s\t%s\t%.4f\t%.4f\t%d\t%d\n" % (order[f["accession"]], f["accession"], f["kind"], f["name"], f["cls"], f["x0"], f["x1"], f["part"], f["shared"]))
nonwhole = [r for r in rows if not r["whole"]]
isl = sorted(r["island_kb"] for r in nonwhole)
stats = dict(n=len(rows), n_complete=sum(1 for r in rows if r["level"] == "Complete Genome"), n_draft=sum(1 for r in rows if r["level"] != "Complete Genome"), n_circular=sum(1 for r in rows if r["topology"] == "circular"),
             n_linear=sum(1 for r in rows if r["topology"] == "linear"), n_window=sum(1 for r in rows if r["topology"] == "window"), n_whole=sum(r["whole"] for r in rows), n_incc=sum(1 for r in rows if r["mob_rep"] == "IncC"),
             n_species=len({r["species"] for r in rows}), countries=sorted({r["country"].split(":")[0].strip() for r in rows if r["country"]}), years=sorted({r["year"] for r in rows}),
             island_kb_min_median_max=[isl[0], float(np.median(isl)), isl[-1]], n_island=len(isl),
             frac_other_whole=[min(r["frac_other"] for r in rows if r["whole"]), max(r["frac_other"] for r in rows if r["whole"])],
             frac_other_island_rows=[min(r["frac_other"] for r in nonwhole), max(r["frac_other"] for r in nonwhole)],
             n_arg=sum(r["n_arg"] for r in rows), n_arg_other=sum(r["n_arg_other"] for r in rows), n_arg_in_island=sum(r["n_arg_island"] for r in nonwhole), n_arg_in_island_shared=sum(r["n_arg_island_shared"] for r in nonwhole),
             island_bp_over_shared_bp=sum(r["island_kb"] for r in nonwhole) / sum(r["view_shared_kb"] for r in nonwhole), n_arg_island_rows=sum(r["n_arg"] for r in nonwhole), n_arg_other_island_rows=sum(r["n_arg_other"] for r in nonwhole),
             params=dict(bin_bp=BIN, min_identity=MIN_ID, min_hsp_bp=MIN_LEN, bin_cover=COVER, island_gap_bins=GAP_BINS, whole_fraction=WHOLE, view_half_bp=HALF, min_contig_bp=stamp["min_contig_bp"]),
             blast=dict(stamp=stamp["blastn"], db=stamp["db_info"]))
json.dump(stats, open(P + "/origin_stats.json", "w"), ensure_ascii=False, indent=1, sort_keys=True)
print(json.dumps(stats, ensure_ascii=False))
for r in rows:
    print("%2d %-16s %-24s %-9s %-8s %7d bp  G %5.1f%% (E %5.1f%%) S %5.1f%% N %5.1f%% | 岛 %s kb | ARG %d/%d | %s %s" % (
        r["pos"], r["accession"], r["species"], r["level"][:8], r["topology"], r["seq_bp"], 100 * r["frac_other"], 100 * r["frac_other_ent"], 100 * r["frac_shew"], 100 * r["frac_none"],
        ("整条" if r["whole"] else "%.1f [%.1f, %.1f]" % (r["island_kb"], r["island_lo_kb"], r["island_hi_kb"])), r["n_arg_other"], r["n_arg"], r["mob_rep"], r["country"][:16]))
