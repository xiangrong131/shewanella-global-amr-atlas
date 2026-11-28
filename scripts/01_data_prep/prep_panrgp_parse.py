#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
panRGP(物种级泛基因组 + 可塑性区域 RGP + 插入热点 spot)结果的解析: 把「基因岛 / 核心基因」预测当作独立于我们自己的耐药岛调用法的第二个预测器。
INPUT : 03_results/panrgp_sp/<sp>/{genomes.tsv, out/{regions_of_genomic_plasticity, spots, summarize_spots, gene_families}.tsv, out/partitions/{persistent,shell,cloud}.txt}
        (run_panrgp_species.sh: S. algae 48 · S. baltica 17 · S. putrefaciens 11 · S. xiamenensis 11 个完整/染色体级基因组, 各自独立建泛基因组)
        annot/<acc>/<acc>.gff3 · ice/replicon/<acc>.tsv(contig_N ↔ 原 replicon 名) · 03_results/f4ctx/arg_context.tsv(515 个 ARG CDS) · 03_results/f4net/isl_nodes.tsv(72 个 ARG 岛)
OUTPUT: 03_results/f3pan/{pan_summary.json, arg_pan.tsv, arg_pan_null.tsv, locus_nbr.tsv, locus_pan.tsv, freq_curve.tsv, freq_ticks.tsv, island_pan.tsv}

为什么是种内: 属级泛基因组(191 个基因组, 40 多个种)里 persistent 只剩 912 个家族, RGP 吞掉 87.7% 的 CDS(第一次尝试, 已弃用, 见 REVIEW_NOTES); 种内泛基因组 persistent 约 3,400–3,800 个家族, 才是 panRGP 设计的使用场景。
方法(口径写死, 不事后调):
  · 分区: PPanGGOLiN 的 persistent / shell / cloud(分区相对该种的泛基因组); 家族频率 = 含该家族的基因组数 / 该种基因组数。
  · 基因 → RGP: CDS 中点落在同 contig 的 RGP 坐标区间内即「在 RGP 里」。
  · ARG → CDS: AMRFinder 命中区间与同 contig 上重叠最大的 Bakta CDS 配对, 重叠 ≥ 50% 命中长度才算配上; 配不上的单列(断言 ≤ 2%)。
  · 零模型(与替代假设同口径): 每个 ARG 换成「同一基因组、同一类 replicon(染色体/质粒)上随机一个 CDS」, 抽 9,999 次, 取 RGP 内数目与分区构成的 95% 区间; 随机 CDS 本身含 RGP/accessory 基因, 所以这是基因组自带的基线。
  · OXA 邻域: 以 OXA CDS 为 0, 按 OXA 的链向翻转, 取 ±10 个 CDS(基因数, 不是 bp), 记录每个 CDS 的分区 / 家族频率 / 是否在 RGP。
  · 家族频率曲线: 每个种, 对所有 CDS(按其家族频率)画经验分布; OXA 家族与各 ARG 家族的频率作刻度。
"""
import collections, csv, json, os, re
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
P = V + "/03_results/panrgp_sp"
OUT = V + "/03_results/f3pan"
SPECIES = [("algae", "Shewanella algae"), ("baltica", "Shewanella baltica"), ("putrefaciens", "Shewanella putrefaciens"), ("xiamenensis", "Shewanella xiamenensis")]
NSIM, SEED, NB, NBC = 9999, 20261001, 10, 8
ctrl_all, ctrl_rows, oxa_fr = [], [], []
os.makedirs(OUT, exist_ok=True)


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


args_all = tsv(V + "/03_results/f4ctx/arg_context.tsv")
isl = tsv(V + "/03_results/f4net/isl_nodes.tsv")
rng = np.random.default_rng(SEED)
PT = {"persistent": 0, "shell": 1, "cloud": 2}
summ, arg_rows, null_in, locus_rows, nbr_rows, curve_rows, tick_rows, isl_rows = {}, [], collections.defaultdict(list), [], [], [], [], []
unmatched_all, n_args_seen = [], 0
pools_all = {}
atlas_ref, atlas_win, atlas_rgp, atlas_arg = [], [], [], []
for key, spname in SPECIES:
    T = "%s/%s/out" % (P, key)
    genomes = [l.split("\t")[0] for l in open("%s/%s/genomes.tsv" % (P, key)) if l.strip()]
    gset = set(genomes)
    part_of = {}
    for nm in PT:
        for l in open("%s/partitions/%s.txt" % (T, nm)):
            l = l.strip()
            if l:
                assert l not in part_of
                part_of[l] = nm
    fam_of, fam_genomes = {}, collections.defaultdict(set)
    with open(T + "/gene_families.tsv") as fh:
        for l in fh:
            f = l.rstrip("\n").split("\t")
            fam_of[f[1]] = f[0]
    assert all(f in part_of for f in set(fam_of.values())), "有基因家族不在三个分区里"
    cds, rep_type, rep_len, cmap = {}, {}, {}, {}
    for acc in genomes:
        reps = [l.rstrip("\n").split("\t") for l in open("%s/ice/replicon/%s.tsv" % (G, acc))]
        cmap[acc] = {"contig_%d" % (i + 1): r[0] for i, r in enumerate(reps)}
        for r in reps:
            rep_type[(acc, r[0])] = r[2]
            rep_len[(acc, r[0])] = int(r[1])
        d = collections.defaultdict(list)
        seen_sr = 0
        for line in open("%s/annot/%s/%s.gff3" % (G, acc, acc)):
            if line.startswith("##sequence-region"):
                _, nm_, a_, b_ = line.split()[:4]
                assert rep_len[(acc, cmap[acc][nm_])] == int(b_), "contig_N ↔ replicon 映射与序列长度不符: %s %s" % (acc, nm_)
                seen_sr += 1
            if line.startswith("#") or line.startswith(">"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            m = re.search(r"(?:^|;)ID=([^;]*)", f[8])
            pr = re.search(r"(?:^|;)product=([^;]*)", f[8])
            d[cmap[acc][f[0]]].append((int(f[3]), int(f[4]), f[6], m.group(1), pr.group(1) if pr else ""))
            if m.group(1) in fam_of:
                fam_genomes[fam_of[m.group(1)]].add(acc)
        assert seen_sr == len(cmap[acc]), (acc, seen_sr, len(cmap[acc]))
        for c in d:
            d[c].sort()
        cds[acc] = d
    n_g = len(genomes)
    freq = {f: len(s) / float(n_g) for f, s in fam_genomes.items()}
    # 邻域对照: 该种所有完整基因组染色体上每个 persistent CDS 的左右各 NBC 个邻居里 persistent 的比例(窗口须完整, 不绕回)
    ctrl_fr = []
    for acc in genomes:
        for ctg, lst_ in cds[acc].items():
            if rep_type[(acc, ctg)] != "chromosome":
                continue
            fl = np.array([1 if part_of.get(fam_of.get(x[3], ""), "none") == "persistent" else 0 for x in lst_])
            for i_ in range(NBC, len(fl) - NBC):
                if fl[i_]:
                    ctrl_fr.append((fl[i_ - NBC:i_ + NBC + 1].sum() - 1) / float(2 * NBC))
    ctrl_all.extend(ctrl_fr)
    ctrl_rows.append((spname, "persistent genes", len(ctrl_fr), "%.4f" % np.mean(ctrl_fr), "%.4f" % np.percentile(ctrl_fr, 5), "%.4f" % np.percentile(ctrl_fr, 50), "%.4f" % np.percentile(ctrl_fr, 95)))
    rgps = {}
    for r in tsv(T + "/regions_of_genomic_plasticity.tsv"):
        acc, ctg = r["genome"], cmap[r["genome"]][r["contig"]]
        rgps[r["region"]] = dict(rgp=r["region"], acc=acc, contig=ctg, start=int(r["start"]), stop=int(r["stop"]), length=int(r["length"]), n_genes=int(r["genes"]), whole=r["wholeContig"] == "True", spot="")
    for r in tsv(T + "/spots.tsv"):
        rgps[r["rgp_id"]]["spot"] = r["spot_id"]
    by_contig = collections.defaultdict(list)
    for r in rgps.values():
        by_contig[(r["acc"], r["contig"])].append(r)

    def rgp_at(acc, ctg, pos):
        for r in by_contig.get((acc, ctg), ()):
            if r["start"] <= pos <= r["stop"]:
                return r
        return None

    def rgp_overlap(acc, ctg, a, b):
        out = [(min(b, r["stop"]) - max(a, r["start"]) + 1, r) for r in by_contig.get((acc, ctg), ())]
        out = [x for x in out if x[0] > 0]
        return max(out, key=lambda x: x[0])[1] if out else None

    # 每个基因组 × replicon 类型的 CDS 池; 家族频率曲线用的全部 CDS 频率
    pool, cds_freq = collections.defaultdict(list), []
    tot_cds = rgp_cds = 0
    for acc in genomes:
        for ctg, lst in cds[acc].items():
            ty = rep_type[(acc, ctg)]
            for s, e, st, gid, pr in lst:
                r = rgp_at(acc, ctg, (s + e) // 2)
                fam = fam_of.get(gid, "")
                pool[(acc, ty)].append((1 if r else 0, PT[part_of[fam]] if fam else 3))
                tot_cds += 1
                rgp_cds += 1 if r else 0
                if fam:
                    cds_freq.append(freq[fam])
    pools_all.update(pool)
    cds_freq = np.sort(np.array(cds_freq))
    bp_rgp, bp_all = sum(r["length"] for r in rgps.values()), sum(rep_len[(a, c)] for a in genomes for c in cds[a])
    # 频率曲线: 0..1 网格上的 CDS 累积占比
    grid = np.linspace(0.0, 1.0, 101)
    for g_ in grid:
        curve_rows.append((key, "%.2f" % g_, "%.5f" % (np.searchsorted(cds_freq, g_ + 1e-9, side="right") / float(len(cds_freq)))))
    # ARG
    n_unm = 0
    sp_args = [a for a in args_all if a["accession"] in gset]
    n_args_seen += len(sp_args)
    for a in sp_args:
        acc, ctg = a["accession"], a["contig"]
        s, e = int(a["start"]), int(a["stop"])
        best, bov = None, 0
        for cs, ce, st, gid, pr in cds[acc].get(ctg, ()):
            ov = min(e, ce) - max(s, cs) + 1
            if ov > bov:
                best, bov = (cs, ce, st, gid, pr), ov
        if best is None or bov < 0.5 * (e - s + 1):
            unmatched_all.append((acc, a["symbol"], ctg, s, e))
            n_unm += 1
            continue
        fam = fam_of.get(best[3], "")
        r = rgp_at(acc, ctg, (best[0] + best[1]) // 2)
        row = dict(species=spname, accession=acc, contig=ctg, location=a["location"], start=s, stop=e, symbol=a["symbol"], drug_class=a["drug_class"], group=a["group"], cds_id=best[3], product=best[4],
                   family=fam, partition=part_of.get(fam, "none"), fam_freq=round(freq.get(fam, 0.0), 4), in_rgp=1 if r else 0, rgp=r["rgp"] if r else "", spot=r["spot"] if r else "",
                   rgp_whole=int(r["whole"]) if r else 0, rgp_len=r["length"] if r else 0, rgp_genes=r["n_genes"] if r else 0)
        arg_rows.append(row)
        null_in[(a["group"], a["location"])].append((acc, row))
        # OXA 邻域: 以该 CDS 为 0, 按其链向翻转
        if a["group"].startswith("class D"):
            lst = cds[acc][ctg]
            i0 = [k for k, x in enumerate(lst) if x[3] == best[3]][0]
            flip = best[2] == "-"
            for off in range(-NB, NB + 1):
                k = i0 + (-off if flip else off)
                if 0 <= k < len(lst):
                    cs, ce, st, gid, pr = lst[k]
                    fam2 = fam_of.get(gid, "")
                    rr = rgp_at(acc, ctg, (cs + ce) // 2)
                    nbr_rows.append((spname, acc, a["symbol"], a["group"], best[3], off, gid, pr.replace("\t", " "), fam2, part_of.get(fam2, "none"), "%.4f" % freq.get(fam2, 0.0), 1 if rr else 0, rr["spot"] if rr else ""))
            near_rgp = None
            lst_idx_rgp = [k for k, x in enumerate(lst) if rgp_at(acc, ctg, (x[0] + x[1]) // 2)]
            if lst_idx_rgp:
                near_rgp = min(abs(k - i0) for k in lst_idx_rgp)
            if a["group"].startswith("class D (intrinsic") and i0 >= NBC and i0 < len(lst) - NBC:
                pf = [1 if part_of.get(fam_of.get(x[3], ""), "none") == "persistent" else 0 for x in lst[i0 - NBC:i0 + NBC + 1]]
                oxa_fr.append((spname, (sum(pf) - pf[NBC]) / float(2 * NBC)))
            locus_rows.append((spname, acc, a["symbol"], a["group"], a["location"], best[3], fam, part_of.get(fam, "none"), "%.4f" % freq.get(fam, 0.0), 1 if r else 0,
                               "" if near_rgp is None else near_rgp, r["spot"] if r else ""))
        if fam:
            tick_rows.append((key, a["group"], a["symbol"], a["drug_class"], fam, "%.4f" % freq[fam], part_of[fam]))
    # 我们的耐药岛 → RGP / spot(本种基因组内的岛)
    for n in isl:
        if n["accession"] in gset:
            r = rgp_overlap(n["accession"], n["replicon"], int(n["start"]), int(n["end"]))
            isl_rows.append((spname, n["node"], n["accession"], n["community"], 1 if r else 0, r["spot"] if r else "", int(r["whole"]) if r else 0, n["location"]))
    # 基因组图谱(F3 d): 参考基因组 = 该种里染色体上 ARG(AMRFinder)最多的基因组(并列取登录号最小); 50 kb 窗口里 persistent CDS 占比; RGP 区间; ARG 位置
    chrom_arg = collections.Counter(r["accession"] for r in arg_rows if r["species"] == spname and r["location"] == "chromosome")
    ref = sorted(genomes, key=lambda a: (-chrom_arg.get(a, 0), a))[0]
    cname = [c for c in cds[ref] if rep_type[(ref, c)] == "chromosome"]
    assert len(cname) == 1, (ref, cname)
    ctg_ref, Lc = cname[0], rep_len[(ref, cname[0])]
    atlas_ref.append((spname, ref, ctg_ref, Lc))
    for w0 in range(0, Lc, 50000):
        w1 = min(w0 + 50000, Lc)
        mids = [(x[0] + x[1]) // 2 for x in cds[ref][ctg_ref] if w0 <= (x[0] + x[1]) // 2 < w1]
        pers = [1 for x in cds[ref][ctg_ref] if w0 <= (x[0] + x[1]) // 2 < w1 and part_of.get(fam_of.get(x[3], ""), "none") == "persistent"]
        atlas_win.append((spname, w0, w1, len(mids), "%.4f" % (len(pers) / float(len(mids)) if mids else 0.0)))
    for r in by_contig.get((ref, ctg_ref), ()):
        atlas_rgp.append((spname, r["start"], r["stop"], r["spot"]))
    for r in arg_rows:
        if r["species"] == spname and r["accession"] == ref and r["contig"] == ctg_ref:
            atlas_arg.append((spname, r["start"], r["stop"], r["symbol"], r["drug_class"], r["group"], r["partition"], r["in_rgp"]))
    summ[key] = dict(species=spname, n_genomes=n_g, n_cds=tot_cds, n_families=len(set(fam_of.values())),
                     persistent=sum(1 for f in set(fam_of.values()) if part_of[f] == "persistent"), shell=sum(1 for f in set(fam_of.values()) if part_of[f] == "shell"),
                     cloud=sum(1 for f in set(fam_of.values()) if part_of[f] == "cloud"), n_rgp=len(rgps), n_rgp_whole=sum(1 for r in rgps.values() if r["whole"]),
                     n_spots=len({r["spot"] for r in rgps.values() if r["spot"]}), frac_cds_in_rgp=rgp_cds / float(tot_cds), frac_bp_in_rgp=bp_rgp / float(bp_all), n_arg=len(sp_args), n_arg_unmatched=n_unm)
    print(key, json.dumps(summ[key], ensure_ascii=False))
assert len(unmatched_all) <= 0.02 * n_args_seen, unmatched_all[:5]

# ── 零模型: 同基因组同 replicon 类型的随机 CDS(抽样池 = 每个物种循环里建好的 pool) ──
null_rows = []
for (grp, loc), lst in sorted(null_in.items()):
    pools = [pools_all[(acc, loc)] for acc, _ in lst]
    arr_in = [np.array([x[0] for x in p]) for p in pools]
    arr_pt = [np.array([x[1] for x in p]) for p in pools]
    sim_in, sim_pt = np.zeros(NSIM), np.zeros((NSIM, 4))
    for i in range(len(lst)):
        k = rng.integers(0, len(arr_in[i]), NSIM)
        sim_in += arr_in[i][k]
        for q in range(4):
            sim_pt[:, q] += (arr_pt[i][k] == q)
    # 分区匹配的零模型: 每个基因换成同基因组、同类复制子、**同分区**的随机 CDS(RGP 本来就由非 persistent 基因连续段构成, 不匹配分区的零模型会把分区效应算成岛效应)
    sim_in_m, n_missing = np.zeros(NSIM), 0
    for i, (_, row_) in enumerate(lst):
        q = {"persistent": 0, "shell": 1, "cloud": 2}.get(row_["partition"], 3)
        idx = np.where(arr_pt[i] == q)[0]
        if len(idx) == 0:
            n_missing += 1
            idx = np.arange(len(arr_pt[i]))
        sim_in_m += arr_in[i][idx[rng.integers(0, len(idx), NSIM)]]
    rows_ = [r for _, r in lst]
    obs_in = sum(r["in_rgp"] for r in rows_)
    obs_pt = [sum(1 for r in rows_ if r["partition"] == nm) for nm in ("persistent", "shell", "cloud", "none")]
    null_rows.append(dict(group=grp, location=loc, n=len(rows_), n_genomes=len({r["accession"] for r in rows_}), obs_in_rgp=obs_in, exp_in_rgp=float(sim_in.mean()),
                          lo_in_rgp=float(np.percentile(sim_in, 2.5)), hi_in_rgp=float(np.percentile(sim_in, 97.5)),
                          p_ge=float((1 + np.sum(sim_in >= obs_in)) / (NSIM + 1)), p_le=float((1 + np.sum(sim_in <= obs_in)) / (NSIM + 1)),
                          exp_in_rgp_m=float(sim_in_m.mean()), lo_in_rgp_m=float(np.percentile(sim_in_m, 2.5)), hi_in_rgp_m=float(np.percentile(sim_in_m, 97.5)),
                          p_ge_m=float((1 + np.sum(sim_in_m >= obs_in)) / (NSIM + 1)), p_le_m=float((1 + np.sum(sim_in_m <= obs_in)) / (NSIM + 1)), n_missing_partition=n_missing,
                          obs_persistent=obs_pt[0], obs_shell=obs_pt[1], obs_cloud=obs_pt[2], obs_none=obs_pt[3],
                          exp_persistent=float(sim_pt[:, 0].mean()), exp_shell=float(sim_pt[:, 1].mean()), exp_cloud=float(sim_pt[:, 2].mean()),
                          lo_persistent=float(np.percentile(sim_pt[:, 0], 2.5)), hi_persistent=float(np.percentile(sim_pt[:, 0], 97.5)),
                          p_persistent_le=float((1 + np.sum(sim_pt[:, 0] <= obs_pt[0])) / (NSIM + 1)), p_persistent_ge=float((1 + np.sum(sim_pt[:, 0] >= obs_pt[0])) / (NSIM + 1))))


def write(path, header, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")


cols = list(arg_rows[0].keys())
write(OUT + "/arg_pan.tsv", cols, [[r[c] for c in cols] for r in arg_rows])
cols = list(null_rows[0].keys())
write(OUT + "/arg_pan_null.tsv", cols, [[("%.4g" % r[c]) if isinstance(r[c], float) else r[c] for c in cols] for r in null_rows])
write(OUT + "/locus_nbr.tsv", ["species", "accession", "symbol", "group", "focal", "offset", "cds_id", "product", "family", "partition", "fam_freq", "in_rgp", "spot"], nbr_rows)
write(OUT + "/locus_pan.tsv", ["species", "accession", "symbol", "group", "location", "cds_id", "family", "partition", "fam_freq", "in_rgp", "nearest_rgp_genes", "spot"], locus_rows)
write(OUT + "/freq_curve.tsv", ["species", "freq", "cum_cds"], curve_rows)
write(OUT + "/freq_ticks.tsv", ["species", "group", "symbol", "drug_class", "family", "fam_freq", "partition"], tick_rows)
write(OUT + "/atlas_ref.tsv", ["species", "accession", "contig", "length"], atlas_ref)
write(OUT + "/atlas_win.tsv", ["species", "start", "end", "n_cds", "frac_persistent"], atlas_win)
write(OUT + "/atlas_rgp.tsv", ["species", "start", "stop", "spot"], atlas_rgp)
write(OUT + "/atlas_arg.tsv", ["species", "start", "stop", "symbol", "drug_class", "group", "partition", "in_rgp"], atlas_arg)
write(OUT + "/island_pan.tsv", ["species", "node", "accession", "community", "in_rgp", "spot", "whole_contig", "location"], isl_rows)
# 邻域对照汇总: 其它 persistent 基因的 ±8 邻域里 persistent 的比例 vs 内源 OXA 的
ca = np.array(ctrl_all)
oa = np.array([x for _, x in oxa_fr])
ctrl_rows.append(("all four species", "persistent genes", len(ca), "%.4f" % ca.mean(), "%.4f" % np.percentile(ca, 5), "%.4f" % np.percentile(ca, 50), "%.4f" % np.percentile(ca, 95)))
ctrl_rows.append(("all four species", "intrinsic OXA", len(oa), "%.4f" % oa.mean(), "%.4f" % np.percentile(oa, 5), "%.4f" % np.percentile(oa, 50), "%.4f" % np.percentile(oa, 95)))
write(OUT + "/locus_ctrl.tsv", ["species", "focal", "n", "mean_frac_flank_persistent", "q05", "q50", "q95"], ctrl_rows)
ctrl_pct = float((ca <= oa.mean()).mean())
print("邻域对照: persistent 基因 ±%d 邻居里 persistent 比例均值 %.3f(n=%d); 内源 OXA %.3f(n=%d); OXA 均值在 persistent 基因分布里的百分位 %.1f" % (NBC, ca.mean(), len(ca), oa.mean(), len(oa), 100.0 * ctrl_pct))
summ["_all"] = dict(n_genomes=sum(summ[k]["n_genomes"] for k, _ in SPECIES), n_arg_seen=n_args_seen, n_arg_matched=len(arg_rows), n_arg_unmatched=len(unmatched_all), seed=SEED, nsim=NSIM, flank_genes=NB, ctrl_flank=NBC, oxa_flank_pctile=ctrl_pct)
json.dump(summ, open(OUT + "/pan_summary.json", "w"), ensure_ascii=False, indent=1)
for r in null_rows:
    print("%-30s %-10s n=%3d  RGP内 观察 %3d 期望 %6.1f [%4.0f, %4.0f]  persistent/shell/cloud 观察 %d/%d/%d 期望 %.1f/%.1f/%.1f" % (
        r["group"], r["location"], r["n"], r["obs_in_rgp"], r["exp_in_rgp"], r["lo_in_rgp"], r["hi_in_rgp"], r["obs_persistent"], r["obs_shell"], r["obs_cloud"], r["exp_persistent"], r["exp_shell"], r["exp_cloud"]))
c = collections.Counter((r[0], r[7], r[9]) for r in locus_rows)
print("OXA 位点: 物种 × 分区 × 在 RGP:", dict(c))
print("岛在种内基因组的有 %d 个; 与 RGP 重叠 %d; 进 spot %d" % (len(isl_rows), sum(r[4] for r in isl_rows), sum(1 for r in isl_rows if r[5])))
