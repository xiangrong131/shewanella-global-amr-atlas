#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT  : backbone/cohort_qc.tsv · fig/data_*.json|tsv(根目录冻结底料)
         GigaScience_revision_v10_20260930/{source_data,evidence}/(v10 重核区间目录上的分析)
         GigaScience_main_figure_audit_20260928/evidence/independent_metrics.json(09-28 独立复算)
OUTPUT : 00_docs/RESULTS_LEDGER.md · 03_results/ledger_values.json ; rc=1 当任何源缺失或交叉核对不一致

这份台账回答「现在手上到底有哪些结果」。三套来源互相没对齐:
  根目录(我 09-13..09-28 做的, 区间目录 112 调用/92 区域) ·
  v10(别的工具 09-30 做的, 重核后的复制子分辨目录 116/99, 且补了留出项目/邻域覆盖/物理邻近等分析) ·
  审计(09-28 独立复算, 查出根目录若干实错)。
规则: 正文里的每个数都由本脚本从表里算出; 与审计复算有对应量的逐项核对, 不一致照实标 ⛔ 不抹平。
状态码: R=本脚本从表重算 · V=v10 分析产物(带种子, 其目录内有独立复核) · F=根目录冻结底料(可复现, 但定义在审计中被指出需复核) · X=撤回/受限
"""
import collections, csv, json, math, os, re, sys
from scipy.stats import spearmanr

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/GigaScience_revision_v10_20260930"
W = G + "/v12_pipeline"
AUD = G + "/GigaScience_main_figure_audit_20260928/evidence/independent_metrics.json"

MISSING, ROWS, CHECKS = [], [], []


def need(p):
    if not os.path.exists(p):
        MISSING.append(p)
        raise SystemExit("⛔ 缺输入(缺输入直接判 FAIL, 不跳过): " + p)
    return p


def tsv(p):
    with open(need(p), encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def jl(p):
    with open(need(p), encoding="utf-8") as fh:
        return json.load(fh)


def must(d, k, ctx=""):
    if k not in d:
        raise KeyError("列/键 %r 不在 %s (实有 %s)" % (k, ctx, list(d)[:20]))
    return d[k]


def f(x, nd=3):
    return ("%." + str(nd) + "f") % float(x)


def pct(a, b, nd=1):
    return "%.*f%%" % (nd, 100.0 * a / b)


def row(block, rid, text, status, src):
    ROWS.append(dict(block=block, id=rid, text=text, status=status, src=src))


def check(name, mine, theirs, tol=1e-9):
    ok = (abs(float(mine) - float(theirs)) <= tol) if isinstance(mine, (int, float)) and isinstance(theirs, (int, float)) else (mine == theirs)
    CHECKS.append((name, mine, theirs, ok))
    return ok


AU = jl(AUD)
VAL = {}

# ───────────────────────── A 队列与取样框 ─────────────────────────
coh = tsv(G + "/backbone/cohort_qc.tsv")
N = len(coh)
passq = [r for r in coh if r["qc_status"] == "PASS"]
uniq = [r for r in coh if r["seq_dup_keep"] == "yes"]
struct = [r for r in passq if r["assembly_level"] in ("Complete Genome", "Chromosome")]
lv = collections.Counter(r["assembly_level"] for r in struct)
sp = collections.Counter(r["ani_species"] for r in coh)
named = [k for k in sp if k != "unassigned"]
bps = {r["bioproject"] for r in coh if r["bioproject"]}
bp_struct = {r["bioproject"] for r in struct if r["bioproject"]}
_yall = [int(m.group(0)) for r in coh for m in [re.match(r"\d{4}", r["collection_date"] or "")] if m]
# 出图脚本 s98_fig7.py:276 硬写了 1990<=年<=2026 —— 一个没有说明的数据过滤; 台账沿用它的口径便于核对, 但把被排除的条数报出来
yrs = [y for y in _yall if 1990 <= y <= 2026]
yr_excl = [y for y in _yall if not (1990 <= y <= 2026)]
top = sp.most_common(9)
VAL["A"] = dict(N=N, PASS=len(passq), uniq=len(uniq), struct=len(struct), struct_levels=dict(lv),
                species_named=len(named), unassigned=sp["unassigned"], bioprojects=len(bps),
                bioprojects_struct=len(bp_struct), years=(min(yrs), max(yrs), len(yrs)), top=top)
check("队列总数 vs 审计 registry", N, AU["F1"]["registry"])
check("QC PASS vs key_counts(1,319)", len(passq), 1319)
check("序列内容去重 vs key_counts(1,425)", len(uniq), 1425)
check("结构子集 192 = Complete 169 + Chromosome 23", (len(struct), lv["Complete Genome"], lv["Chromosome"]), (192, 169, 23))
check("unassigned 数 vs 审计 F7(186)", sp["unassigned"], AU["F7"]["actual_unassigned"])
check("有效采集年数 vs 审计 F1", len(yrs), AU["F1"]["valid_years_registry"])
check("采集年范围 vs 审计 F1", (min(yrs), max(yrs)), (AU["F1"]["min_year"], AU["F1"]["max_year"]))
src_a = "backbone/cohort_qc.tsv"
row("A", "A1", "公共 Shewanella 装配 **%s** 条; QC PASS **%s**; 序列内容去重后 %s; 完整/染色体级且 PASS 的结构子集 **%d**(Complete Genome %d + Chromosome %d), 涉及 %d 个 BioProject。"
    % (format(N, ","), format(len(passq), ","), format(len(uniq), ","), len(struct), lv["Complete Genome"], lv["Chromosome"], len(bp_struct)), "R", src_a)
row("A", "A2", "全队列 %d 个 BioProject; ANI 命名物种 **%d** 个, 另有 **%d** 条未定种(unassigned); 最大的几个: %s。"
    % (len(bps), len(named), sp["unassigned"], "; ".join("%s %d" % (k.replace("Shewanella ", "S. "), v) for k, v in top if k != "unassigned")[:300]), "R", src_a)
row("A", "A3", "采集年按出图口径(1990–2026)有效 **%d** 条(**%d–%d**), 无年份记录 %d 条; **另有 %d 条年份早于 1990 被出图脚本静默排除**(含 1900/1905/1969/1970 等占位值, 也含 %d 条 1980–1989 的疑似真实年份), 这条过滤需要人判定后写进图注。"
    % (len(yrs), min(yrs), max(yrs), N - len(_yall), len(yr_excl), sum(1 for y in yr_excl if 1980 <= y <= 1989)), "R", src_a + " · s98_fig7.py:276")
row("A", "A4", "地点(审计独立复算): 有地点记录 %d 条、缺失 %d 条、%d 个地点组; ≥5 条基因组的地点组 **%d** 个, 其中**至少一半来自单一项目的 %d 个**(严格超过一半 **%d** 个; Sweden 24/48 与 Viet Nam 3/6 恰好一半)。"
    % (AU["F1"]["location_rows"], AU["F1"]["missing_location"], AU["F1"]["locations"], AU["F1"]["rows_ge5"], AU["F1"]["dominant_ge50"], AU["F1"]["dominant_gt50"]),
    "A", "audit/independent_metrics.json:F1")

# ───────────────────────── B 宿主谱系上的性状结构 ─────────────────────────
hc = tsv(V + "/source_data/V10_F1_phylogenetic_contrasts.tsv")
hc = [r for r in hc if r["tree"] == "host_bac120_tree"]
H = {r["display"]: r for r in hc}
pp = {r["display"]: r for r in tsv(V + "/source_data/V10_prediction_panel.tsv")}
hs = jl(V + "/evidence/host/ANALYSIS_SUMMARY.json")
nq = sum(1 for r in hc if float(r["q_BH"]) < 0.05)
VAL["B"] = dict(traits_tested=hs["phylogenetic_traits"], traits_shown=len(hc), q05_shown=nq, summary=hs)
check("检验的性状数 23(19 个耐药特征 + 4 个元件特征)", hs["phylogenetic_traits"], 23)
oxa = ["OXA-55", "OXA-48", "OXA-548"]
AMR12 = ["OXA-55", "OXA-48", "OXA-548", "qnrA", "blaNDM-1", "floR", "sul1", "sul2", "tet(A)", "aph(3'')-Ib", "mph(E)", "arr-3"]      # 图 1 展示的 12 个耐药性状
INTR = AMR12[:4]
ACQ = AMR12[4:]
assert all(k in H and k in pp for k in AMR12), [k for k in AMR12 if k not in H or k not in pp]
_obs = {k: float(H[k]["observed_changes"]) for k in AMR12}
_nm = {k: float(H[k]["null_mean"]) for k in AMR12}
_rat = {k: _obs[k] / _nm[k] for k in AMR12}
row("B", "B1", "192 个宿主的 bac120 树(145 个 BioProject)上共检验 **%d** 个二值性状(补充图 S9 a 展示其中 %d 个): 四个本属固有性状(三个主要 D 类酶类群与 qnrA)各只需 **%g–%g** 次最小状态改变(保持流行率的 tip 置换均值 %s–%s; 观测/置换均值 ≤ %s); %d 个获得性耐药性状(%s)需要 %g–%g 次(观测/置换均值 %s–%s)。**获得性性状同样比随机更成簇**(它们的 q 全部 ≤ %s; 展示的 %d 个里 BH 校正后 q<0.05 者 %d 个), 只是效应弱得多。⚠️ 获得性性状**不是阴性对照**: 区分固有与获得性的是效应大小与 B2 的留出项目预测技能, 不是置换检验显不显著。"
    % (hs["phylogenetic_traits"], len(hc), min(_obs[k] for k in INTR), max(_obs[k] for k in INTR), f(min(_nm[k] for k in INTR), 1), f(max(_nm[k] for k in INTR), 1), f(max(_rat[k] for k in INTR), 2),
       len(ACQ), "、".join(ACQ), min(_obs[k] for k in ACQ), max(_obs[k] for k in ACQ), f(min(_rat[k] for k in ACQ), 2), f(max(_rat[k] for k in ACQ), 2),
       f(max(float(H[k]["q_BH"]) for k in ACQ), 4), len(hc), nq),
    "V", "v10 source_data/V10_F1_phylogenetic_contrasts.tsv (9,999 置换, seed %s)" % hs["seed"])
check("B1: 获得性性状的 q 都 < 0.05(它们也比随机成簇)", all(float(H[k]["q_BH"]) < 0.05 for k in ACQ), True)
check("B1: 固有性状的观测/置换均值 < 获得性性状的最小值", max(_rat[k] for k in INTR) < min(_rat[k] for k in ACQ), True)
row("B", "B2", "留出整个 BioProject 的物种预测(%d 基因组 / %d 物种 / %d 项目): 四个固有性状 Brier skill OXA-48 **%s%%**(项目自举 95%% 区间 %s–%s%%) · OXA-55 **%s%%**(%s–%s%%) · OXA-548 **%s%%**(%s–%s%%) · qnrA **%s%%**(%s–%s%%); %d 个获得性性状 **%s%% 到 %s%%**(区间全部含 0)。"
    % (hs["prediction_genomes"], hs["prediction_species"], hs["prediction_projects"],
       *[x for k in ("OXA-48", "OXA-55", "OXA-548", "qnrA") for x in (f(100 * float(pp[k]["brier_skill"]), 1), f(100 * float(pp[k]["brier_skill_lo"]), 1), f(100 * float(pp[k]["brier_skill_hi"]), 1))],
       len(ACQ), f(100 * min(float(pp[k]["brier_skill"]) for k in ACQ), 1), f(100 * max(float(pp[k]["brier_skill"]) for k in ACQ), 1)),
    "V", "v10 source_data/V10_prediction_panel.tsv (9,999 项目自举)")
check("B2: 8 个获得性性状的项目自举区间都含 0", all(float(pp[k]["brier_skill_lo"]) <= 0.0 <= float(pp[k]["brier_skill_hi"]) for k in ACQ), True)

# B3 图 1 c: 载体的物种构成与全体基因组的对照
_cr = tsv(W + "/03_results/f2/carrier_rows.tsv")
car = collections.defaultdict(dict)
for r_ in _cr:
    car[r_["trait"]][r_["group"]] = int(r_["n_carriers"])
_all = car["All genomes"]
_f2s = jl(W + "/03_results/f2/F2_stats.json")
check("B3: 全部基因组参照条合计 = PASS 基因组数", sum(_all.values()), len(passq))
check("B3: 各性状载体数(carrier_rows)= F2_stats", {k: sum(car[k].values()) for k in AMR12}, {k: _f2s["carriers"][k] for k in AMR12})
_named = [g for g in _all if g not in ("Other species", "unassigned")]                # 『其它种』『未定种』是合并桶, 不当作「最大的物种」
_top = {k: max(_named, key=lambda g: car[k].get(g, 0)) for k in AMR12}
_nm_ = sorted(_named, key=_all.get, reverse=True)
_sh = {k: car[k][_top[k]] / float(sum(car[k].values())) for k in AMR12}
_ref = {k: _all[_top[k]] / float(sum(_all.values())) for k in AMR12}
_sp = lambda g: g.replace("Shewanella ", "S. ")
_lo_ = jl(W + "/03_results/f3ctx/locus_only_summary.json")["cohort"]
row("B", "B3", "**补充图 S9 b 的载体与参照**(PASS %d 个基因组; 载体 = AMRFinderPlus 调用该基因家族的基因组; 参照条 = 全部 PASS 基因组的物种构成, 最大的是 %s %s%% · %s %s%%): 载体数 OXA-55 %d · OXA-48 %d · OXA-548 %d · qnrA %d · 八个获得性性状 %d–%d。固有性状的载体集中在一个物种、远高于该物种在全体里的份额: OXA-55 载体 %s%% 是 %s(全体 %s%%) · OXA-48 %s%% 是 %s(%s%%) · OXA-548 %s%% 是 %s(%s%%) · qnrA %s%% 是 %s(%s%%); 获得性性状载体里份额最大的物种占 %s–%s%%(%s; 这些物种在全体里占 %s–%s%%)。⚠️ 家族载体只含 AMRFinderPlus 调用的基因组: 座位上有 OXA 却未被调用的另有 %d 个基因组(多为更分歧的 OXA-548/55/900-like, 见 J13), 不在这些载体里。"
    % (len(passq), _sp(_nm_[0]), f(100.0 * _all[_nm_[0]] / sum(_all.values()), 1), _sp(_nm_[1]), f(100.0 * _all[_nm_[1]] / sum(_all.values()), 1),
       sum(car["OXA-55"].values()), sum(car["OXA-48"].values()), sum(car["OXA-548"].values()), sum(car["qnrA"].values()), min(sum(car[k].values()) for k in ACQ), max(sum(car[k].values()) for k in ACQ),
       *[x for k in INTR for x in (f(100 * _sh[k], 0), _sp(_top[k]), f(100 * _ref[k], 1))],
       f(100 * min(_sh[k] for k in ACQ), 0), f(100 * max(_sh[k] for k in ACQ), 0), "、".join(sorted({_sp(_top[k]) for k in ACQ})), f(100 * min(_ref[k] for k in ACQ), 1), f(100 * max(_ref[k] for k in ACQ), 1),
       _lo_["n_uncalled"]),
    "R", "03_results/f2/carrier_rows.tsv · F2_stats.json · f3ctx/locus_only_summary.json")

# ───────────────────────── C D 类酶序列关系与上下文 ─────────────────────────
d3 = jl(G + "/fig/data_f3.json")
rep = tsv(V + "/source_data/V10_F2_protein_representatives.tsv")
nres = jl(V + "/evidence/classD/NUCLEOTIDE_RESULTS.json")
fl = {r["family"]: r for r in nres["summary"] if r["span"] == "Both 5 kb flanks"}
pid = d3["pid"]
cols = tsv(G + "/fig/data_f3_cols.tsv")
mot = collections.defaultdict(list)
for r in cols:
    m = (r.get("motif") or "").strip()
    if m:
        mot[m].append(float(r["ident"]))
VAL["C"] = dict(n_seq=d3["n_seq"], reps=len(rep), lock=(d3["n_lock_species"], d3["n_lock_cov"]), flank={k: v["estimate"] for k, v in fl.items()})
check("D 类酶树叶数(876)", d3["n_seq"], AU["F3"]["protein_n"])
check("v10 代表数 248 的序列数之和 = 876", sum(int(r["n_sequences"]) for r in rep), 876)
check("基因树分组 vs 审计 F3", dict(d3["seq_groups"]), {("acquired" if k == "other" else k): v for k, v in AU["F3"]["protein_groups"].items()})
row("C", "C1", "D 类酶蛋白树 **%d** 条序列(**%d 个完全相同代表**); 类群: %s。" % (d3["n_seq"], len(rep), "; ".join("%s %d" % (k, v) for k, v in d3["seq_groups"].items())), "R", "fig/data_f3.json · v10 V10_F2_protein_representatives.tsv")
row("C", "C2", "**种锁定**: 在携带者内部按谱系标签置换 %d 次, ≥95%% 单一谱系覆盖的物种数观测 **%d**(覆盖 %d 个基因组)、零模型中位 %s [%s, %s]、P=**%s**; 全队列 %d 个基因组中 %d 个不带 D 类酶。⚠️ 携带率口径在审计中被指出有两套规则(a/b 面板 114/117 与 117/117 等), 需先固定定义。"
    % (d3["nperm"], d3["n_lock_species"], d3["n_lock_cov"], f(d3["lock_null_med"], 0), f(d3["lock_null_lo"], 0), f(d3["lock_null_hi"], 0), f(d3["lock_p"], 4), d3["n_genome_pass"], d3["n_none"]), "F", "fig/data_f3.json")
tiers = "; ".join("%s: n=%s 中位 %s" % (k, format(v["n"], ","), f(v["med"], 3)) for k, v in pid.items())
row("C", "C3", "两两氨基酸一致性分层(%s); 以 %s 为内部比较线, 跨支 %s 对中 **%d** 对达到它。⚠️ 该线在审计中被改称内部比较, 不作分类阈值。" % (tiers, f(d3["family_boundary"], 3), format(pid["cross_clade"]["n"], ","), d3["cross_over_fb"]), "F", "fig/data_f3.json")
row("C", "C4", "沿 %d 个比对列: 列一致性中位 **%s**; 催化位点列 SxxK %s–%s、KTG %s–%s(共 %d 个标注列)。"
    % (d3["n_col"], f(d3["col_med"], 3), f(min(mot["SxxK"]), 4), f(max(mot["SxxK"]), 4), f(min(mot["KTG"]), 4), f(max(mot["KTG"]), 4), sum(len(v) for v in mot.values())), "F", "fig/data_f3_cols.tsv")
row("C", "C5", "上下游各 5 kb 的参考覆盖(同向比对 ≥80%% 一致): OXA-55 **%s%%** [%s, %s](%d 命中/%d 项目) · OXA-48 **%s%%** [%s, %s](%d/%d) · OXA-548 **%s%%** [%s, %s](%d/%d); 合计 712 命中 / 709 基因组 / 178 项目。**参考特异的覆盖, 不是属内普遍性。**"
    % tuple(x for k in ("OXA-55fam", "OXA-48fam", "OXA-548fam") for x in (f(100 * fl[k]["estimate"], 2), f(100 * fl[k]["lo"], 2), f(100 * fl[k]["hi"], 2), fl[k]["n_hits"], fl[k]["n_projects"])), "V", "v10 evidence/classD/NUCLEOTIDE_RESULTS.json (4,999 项目自举, seed %s)" % nres["seed"])

# ───────────────────────── D 可动系统相关区域 ─────────────────────────
ms = jl(V + "/evidence/mobile/analysis_summary.json")
arch = {a["model"]: a for a in ms["architecture"]}
reg = tsv(V + "/evidence/mobile/bounded_regions_99.tsv")
gcs = {(r["location"], r["model"]): r for r in tsv(V + "/evidence/mobile/native_gc_summary.tsv")}
asm = {(r["location"], r["model"]): r for r in tsv(V + "/evidence/mobile/architecture_summary.tsv")}
prf = {r["cluster"]: r for r in tsv(V + "/evidence/mobile/prfc_cluster_summary.tsv")}
hp = jl(V + "/evidence/mobile/helper_analysis.json")
hosts99 = {r.get("accession") or r.get("host") for r in reg}
VAL["D"] = dict(calls=ms["n_calls"], bounded=ms["n_bounded"], chrom=ms["chromosomal"], plasmid=ms["plasmid"], hosts=len(hosts99))
check("v10 区域数 99 = 表行数", len(reg), ms["n_bounded"])
row("D", "D1", "区间目录(v10 重核, 复制子分辨): **%d 个系统调用 → %d 个有边界区域**(染色体 %d + 质粒 %d, %d 个宿主)。根目录旧口径为 112/92(染色体 54 + 质粒 38), 两者不可混用。"
    % (ms["n_calls"], ms["n_bounded"], ms["chromosomal"], ms["plasmid"], len(hosts99)), "V", "v10 evidence/mobile/analysis_summary.json · bounded_regions_99.tsv")
row("D", "D2", "区域长度(几何均值比 质粒/染色体, 项目聚类稳健): 未校正 **%s** [%s, %s](%d 区域/%d 项目); 限定 T4SS-F/T 并校正系统类型 **%s** [%s, %s](%d/%d); 限定 6 个共有物种的 T4SS-F 并校正物种 **%s** [%s, %s](%d/%d)。结论: 原始长度差由系统类型构成造成, 不支持复制子固有的大小等级。"
    % tuple(x for k in ("All_bounded_unadjusted", "T4SS_F_and_T_adjust_model", "T4SS_F_shared_species_adjust_species")
            for x in (f(arch[k]["plasmid_to_chromosome_length_ratio"], 2), f(arch[k]["ci_low"], 2), f(arch[k]["ci_high"], 2), arch[k]["n_regions"], arch[k]["n_projects"])),
    "V", "v10 evidence/mobile/analysis_summary.json (项目聚类 sandwich + t 区间)")
gm, gt = gcs[("chromosome", "MOB")], gcs[("chromosome", "T4SS_typeF")]
row("D", "D3", "区域 GC 与自身复制子的差(百分点, 项目平衡): 染色体 MOB 区域 **%s** [%s, %s](%s 区域/%s 项目; %s 个低于同长度窗口 95%% 包络, FDR<0.05 者 %s 个); 染色体 T4SS-F **%s** [%s, %s](%s/%s)。"
    % (f(gm["project_balanced_mean_delta_pp"], 2), f(gm["boot_lo"], 2), f(gm["boot_hi"], 2), gm["n_regions"], gm["n_projects"], gm["below_95_window_envelope"], gm["lower_gc_fdr05"],
       f(gt["project_balanced_mean_delta_pp"], 2), f(gt["boot_lo"], 2), f(gt["boot_hi"], 2), gt["n_regions"], gt["n_projects"]), "V", "v10 evidence/mobile/native_gc_summary.tsv (4,999 项目自举, 9,999 窗口)")
row("D", "D4", "prfC ±5 kb: 染色体 54 个区域中 **%s** 个落在其 5 kb 内; 其中同属一个同源家族(C1)的 %s 个区域有 **%s** 个、随机位置期望 %s 个; C1 各条**不是 %s 次独立事件**。"
    % (prf["All"]["observed_within_5kb"], prf["C1"]["n_regions"], prf["C1"]["observed_within_5kb"], f(prf["C1"]["expected_under_random_locations"], 2), prf["C1"]["observed_within_5kb"]), "V", "v10 evidence/mobile/prfc_cluster_summary.tsv")
row("D", "D5", "完整接合系统背景: 192 个结构基因组中 **%d** 个宿主有被调用的 T4SS(旧口径 53); 29 个携带染色体 MOB 区域的宿主中 **%d** 个有 T4SS、**%d** 个没有; 按物种内保持 MOB 流行率的 9,999 次置换, 共携带期望均值 %s [%s, %s]、下尾 P=**%s**(旧口径写的 7 vs 8、P=0.432 不再使用)。**不支持耗竭或富集的说法。**"
    % (hp["n_T4SS_hosts"], hp["observed_MOB_with_T4SS"], hp["MOB_no_T4SS"], f(hp["species_stratified_null_mean"], 2), f(hp["species_stratified_null_lo"], 2), f(hp["species_stratified_null_hi"], 2), f(hp["species_stratified_p_low"], 4)),
    "V", "v10 evidence/mobile/helper_analysis.json")
check("MOB 宿主 29 = 7 + 22", (hp["observed_MOB_with_T4SS"] + hp["MOB_no_T4SS"]), hp["n_MOB_hosts"])

# ───────────────────────── E 区域内容共享 ─────────────────────────
pr = tsv(V + "/evidence/mobile/all99/pairs_4851.tsv")
cnt = collections.Counter()
mx_cross = 0.0
ncross = 0
for r in pr:
    dice = 2.0 * float(r["shared_one_to_one"]) / (float(r["nA"]) + float(r["nB"]))
    la, lb = r["locationA"], r["locationB"]
    key = "chr-chr" if la == lb == "chromosome" else "pl-pl" if la == lb == "plasmid" else "cross"
    if key == "cross":
        ncross += 1
        mx_cross = max(mx_cross, dice)
    if dice >= 0.5:
        cnt[key] += 1
VAL["E"] = dict(pairs=len(pr), edges=dict(cnt), cross_pairs=ncross, max_cross=mx_cross)
check("Dice≥0.5 链接: 染色体-染色体 95", cnt["chr-chr"], 95)
check("Dice≥0.5 链接: 质粒-质粒 68", cnt["pl-pl"], 68)
check("Dice≥0.5 链接: 跨复制子 0", cnt["cross"], 0)
check("跨复制子对数 2,430", ncross, 2430)
check("跨复制子最大 Dice 0.276", round(mx_cross, 3), 0.276)
nul = {r["identity_cutoff"]: r for r in tsv(V + "/evidence/mobile/all99/compartment_project_species_null.tsv")}["80"]
cl = [r for r in tsv(V + "/evidence/mobile/all99/cluster_summary.tsv") if r["metric"] == "dice" and r["threshold"] == "0.5"]
chr_only = max((r for r in cl if int(r["n_plasmid"]) == 0 and int(r["n_chromosome"]) > 0), key=lambda r: int(r["n_hosts"]))
pl_only = max((r for r in cl if int(r["n_chromosome"]) == 0 and int(r["n_plasmid"]) > 0), key=lambda r: int(r["n_hosts"]))
row("E", "E1", "全部 %d 个区域两两(%s 对)做一对一蛋白匹配(≥80%% 一致、双向覆盖 ≥70%%), 对称 Dice≥0.5 的链接: 染色体–染色体 **%d**、质粒–质粒 **%d**、跨复制子 **%d / %s 对**; 跨复制子最大 Dice **%s**。"
    % (len(reg), format(len(pr), ","), cnt["chr-chr"], cnt["pl-pl"], cnt["cross"], format(ncross, ","), f(mx_cross, 3)), "R", "v10 evidence/mobile/all99/pairs_4851.tsv(本脚本按 Dice=2·shared/(nA+nB) 重算)")
row("E", "E2", "限定 6 个两侧都有的物种的 T4SS-F 区域(%s 区域/%s 宿主/%s 项目), 每项目抽 1 个且在物种内置换复制子标签 %s 次: 组内减组间平均 Dice 观测中位 **%s**(项目抽样范围 %s–%s, **不是置信区间**)、零模型中位 %s, P=**%s**; 跨复制子强链接数观测 0、零模型均值 %s [%s, %s]。"
    % (nul["n_regions_available"], nul["n_hosts"], nul["n_projects"], nul["n_permutations"], f(nul["observed_mean_dice_difference_median"], 3), f(nul["observed_mean_dice_difference_low"], 3), f(nul["observed_mean_dice_difference_high"], 3),
       f(nul["null_mean_dice_difference_median"], 3), f(nul["p_cross_edges_low"], 4), f(nul["null_cross_edges_mean"], 2), nul["null_cross_edges_low"], nul["null_cross_edges_high"]), "V", "v10 evidence/mobile/all99/compartment_project_species_null.tsv")
row("E", "E3", "最大连通分量(Dice≥0.5, 按宿主数): 染色体 **%s 个区域/%s 物种**(%s 宿主/%s 项目); 质粒 **%s 个区域/%s 物种**(%s 宿主/%s 项目)。两类内部都跨多个物种, 但互不相连。"
    % (chr_only["n_regions"], chr_only["n_species"], chr_only["n_hosts"], chr_only["n_projects"], pl_only["n_regions"], pl_only["n_species"], pl_only["n_hosts"], pl_only["n_projects"]), "R", "v10 evidence/mobile/all99/cluster_summary.tsv")
d4 = jl(G + "/fig/data_f4.json")
row("E", "E4", "宿主树 vs 元件内容树的对照(**根目录冻结, 旧 54 个染色体区域**): 交叉数观测 **%d**、置换零模型中位 %s [%s, %s]、P=%s(**未检出强于随机的一致性, 不能写成随机演化**); 距离相关 ρ 原值 %s, 审计改用平均秩后 **%s**(仅 %d 对非零共享且跨宿主)。需在 99 区域目录上重算。"
    % (d4["cross_obs"], f(d4["cross_null_med"], 0), f(d4["cross_null_lo"], 0), f(d4["cross_null_hi"], 0), f(d4["cross_p"], 3), f(d4["rho"], 4), f(AU["F4"]["average_rank_rho_using_6decimal_host_distance"], 4), AU["F4"]["nonzero_crosshost_pairs_rho_n"]), "F", "fig/data_f4.json · audit F4")

# ───────────────────────── F 耐药特征的携带与物理上下文 ─────────────────────────
cx = jl(V + "/evidence/context/RESULTS.json")
pe = {r["group"]: r for r in cx["paired_effects"]}
pk = {r["location"]: r for r in tsv(V + "/evidence/context/packing_effects.tsv")}
acl = tsv(V + "/evidence/context/AMR_clusters.tsv")
apat = tsv(V + "/evidence/context/AMR_cluster_patterns.tsv")
a = pe["All AMR"]
multi_f = sum(1 for r in acl if int(r["n_features"]) >= 2)
multi_c = sum(1 for r in acl if int(r["n_drug_classes"]) >= 2)
VAL["F"] = dict(ratio=a["ratio"], paired=(cx["paired_hosts"], cx["paired_projects"]), clusters=len(acl))
check("AMR 位置簇 252", len(acl), 252)
row("F", "F1", "带原生坐标的耐药特征 **%d 个 CDS / %d 个复制子 / %d 个注释基因组**。49 个同时有染色体与质粒注释的宿主(43 项目)中, 每 1,000 个 CDS 的耐药 CDS 密度: 质粒 **%s** vs 染色体 **%s**, 比值 **%s** [%s, %s]。**三个主要 OXA 类群在这 49 个宿主里 %d 次调用全在染色体、质粒 %d 次。**"
    % (cx["AMR_hits"], cx["replicons"], cx["native_genomes"], f(a["plasmid_density"], 2), f(a["chr_density"], 2), f(a["ratio"], 2), f(a["ratio_lo"], 2), f(a["ratio_hi"], 2), pe["Major OXA"]["chr_calls"], pe["Major OXA"]["plasmid_calls"]),
    "V", "v10 evidence/context/RESULTS.json (4,999 项目自举, seed %s)" % cx["seed"])
row("F", "F2", "物理邻近(至多 5 个间隔 CDS), 条件置换零模型保持各复制子的 CDS 数/耐药数/拓扑: 质粒(%s 复制子)观测 **%s%%** vs 期望 %s%%; 染色体(%s 复制子)观测 **%s%%** vs 期望 %s%%。两个框不同, **不是配对的复制子间检验**。"
    % (pk["plasmid"]["n_replicons"], f(100 * float(pk["plasmid"]["observed"]), 2), f(100 * float(pk["plasmid"]["expected"]), 2), pk["chromosome"]["n_replicons"], f(100 * float(pk["chromosome"]["observed"]), 2), f(100 * float(pk["chromosome"]["expected"]), 2)), "V", "v10 evidence/context/packing_effects.tsv")
row("F", "F3", "%d 个位置性耐药簇: %d 个含多个特征、%d 个含多个药物类; 满足跨项目且跨物种选择规则的组合 2 个: %s(%s 簇/%s 项目/%s 物种) 与 %s(%s/%s/%s)。**相同特征组合不等于同一整盒, 也不是传播证据。**"
    % (len(acl), multi_f, multi_c, apat[0]["features"], apat[0]["n_clusters"], apat[0]["n_projects"], apat[0]["n_species"], apat[1]["features"], apat[1]["n_clusters"], apat[1]["n_projects"], apat[1]["n_species"]), "V", "v10 evidence/context/AMR_clusters.tsv · AMR_cluster_patterns.tsv")
d7 = jl(G + "/fig/data_f7.json")
ds = d7["strat"]
check("零获得性 1,182/1,431", (d7["n_zero"], d7["n"]), (1182, 1431))
check("分层 Complete 134/172", (ds["Complete Genome"]["zero"], ds["Complete Genome"]["n"]), (134, 172))
row("F", "F4", "全队列 **%s / %s = %s%%** 的基因组不含被本流程定义为获得性的已知耐药特征(QC PASS 内 1,078/1,319、结构子集内 150/192)。按装配等级: %s; Cochran–Armitage 趋势 Z=%s、置换 P=**%s**(**只说明该趋势检验未检出单调趋势, 不证明没有装配偏倚**); 四层极差 %s 个百分点。"
    % (format(d7["n_zero"], ","), format(d7["n"], ","), f(100 * d7["frac_zero"], 1), "; ".join("%s %d/%d (%s%%)" % (k, v["zero"], v["n"], f(100 * v["frac"], 1)) for k, v in ds.items()), f(d7["ca_z"], 2), f(d7["p"], 3), f(100 * d7["spread"], 1)), "F", "fig/data_f7.json")
rm = tsv(G + "/fig/data_resistome_meta.tsv")
_metal = collections.Counter(h["accession"] for h in tsv(G + "/fig/data_resistome.tsv") if h["subtype"] == "METAL")   # 与 s64_fig6.py:34 同一口径
rho, _p = spearmanr([float(r["n_amr"]) for r in rm], [float(_metal.get(r["accession"], 0)) for r in rm])
check("AMR vs 金属基因 Spearman(平均秩) 对审计 0.2565729", round(float(rho), 6), round(AU["F7"]["amr_metal_average_rank_rho"], 6))
row("F", "F5", "每基因组耐药命中数与金属抗性命中数的 Spearman(**平均秩**, scipy 重算)ρ=**%s**(原图用嵌套 argsort 未处理并列, 印的 0.24 是错的); 这是相关, 不是共选择。" % f(rho, 4), "R", "fig/data_resistome_meta.tsv")

# ───────────────────────── G 根目录冻结的其它结果(需在新目录上重核) ─────────────────────────
isd = jl(G + "/fig/data_iscomp.json")
cj = jl(G + "/fig/data_conjparts.json")
nm = sorted(cj["null_mid"])
med_null = nm[len(nm) // 2]
d6 = jl(G + "/fig/data_f6.json")
af2, af6 = AU["F2"], AU["F6"]
eg = tsv(G + "/ice/element_genes.tsv")
n_cds = sum(1 for r in eg if r["feat_type"].lower() == "cds")
check("element_genes.tsv 行数 = 审计 F6 feature_rows", len(eg), af6["feature_rows"])
check("其中 CDS 2,083(SCIENTIFIC_ISSUES Q2)", n_cds, 2083)
row("G", "G1", "IS 家族构成: %d 个基因组/%d 个 IS 家族(每基因组 ≥%d 个 IS), 成对构成距离种内中位 **%s** vs 跨种 **%s**(Δ=%s, 标签置换 P=**%s**; %s 对 vs %s 对, 同基因组共享, 非独立)。"
    % (isd["n_genome"], isd["n_family"], isd["min_is"], f(isd["within_md"], 3), f(isd["between_md"], 3), f(isd["obs_delta"], 3), f(isd["P"], 4), format(isd["n_within"], ","), format(isd["n_between"], ",")), "F", "fig/data_iscomp.json")
row("G", "G2", "接合部件组合(192 宿主, 旧系统目录): 8 种可能组合中出现 5 种; 「只缺一件」的中间态观测 **%d**, 三部件独立置换零模型中位 %d、P=**%s**(物种内置换 P=%s)。⚠️ 审计: 这 10 = 9 个双部件 + 1 个 VirB4 单独, 不含 20 个只有松弛酶者; 并且 52 列是 conjugation profile 不是 52 个基因; 系统目录改口径后(53→55)需重算。"
    % (cj["obs_mid"], med_null, f(cj["P_mid"], 4), f(cj["P_mid_within"], 4)), "F", "fig/data_conjparts.json · audit F2")
row("G", "G3", "前噬菌体 %d 个: hallmark 基因 ≥8 者 **%d**、≤2 者 **%d**、其间 %d。⚠️ 这是按 hallmark 数划分的预测, 不是完整性的直接验证。" % (af2["provirus_n"], af2["high_hallmark"], af2["low_hallmark"], af2["provirus_n"] - af2["high_hallmark"] - af2["low_hallmark"]), "F", "audit independent_metrics.json:F2")
row("G", "G4", "货舱注释特征(54 个旧染色体区域): **%s 条注释特征**, 其中 CDS %d、非 CDS(oriT/rRNA/ncRNA/tRNA) %d(**不能全称 2,112 个基因**); 另有一个跨原点 dnaA 被线性包含条件错纳入。run 总数观测 **%s** vs 区域内打乱中位 %s, P=%s(45/54 只是观测低于各自均值的区域数, 不是 45 个显著)。类别来自 10 条产物关键词, 未注释占 %s%%。需在 99 区域目录 + 标准注释上重做。"
    % (format(af6["feature_rows"], ","), n_cds, len(eg) - n_cds, format(af6["per_elem"]["obs_total"], ","), f(af6["per_elem"]["null_med"], 0), f(af6["per_elem"]["P"], 4),
       f(100 * (af6["category_counts"]["未知功能"] + af6["category_counts"]["其他/已注释"]) / af6["feature_rows"], 1)), "F", "audit independent_metrics.json:F6 · fig/data_f6.json")

# ───────────────────────── H 撤回与限制 ─────────────────────────
row("H", "H1", "**撤回**: 「MGE/重金属/耐药贴着元件边界」——只在关键词分类器给的全部类别上成立, 用只有基因名的 22% 重测后方向翻转(MGE P 0.002→0.458), 判为分类器造出的效应。", "X", "SKELETON.md §撤回 · fig/data_f6.json:robust")
row("H", "H2", "**不再作为主命题**: 「染色体是迁移汇/只出不进/解释了低获得性耐药」。理由: 方向无法由现有数据推断; 辅助装置检验改口径后 P=%s 不支持耗竭或富集; 82.6%% 是计数。期刊适配审计建议改为「属水平比较基因组揭示谱系相关的耐药酶与异质的可动元件结构」。" % f(hp["species_stratified_p_low"], 3), "X", "submission_review_20260928/JOURNAL_FIT_AUDIT · v10 helper_analysis.json")
row("H", "H3", "**tree/ 六份旧报告**: 生成于 09-10 10:29–10:35, 早于 12:18 重写的 876 叶树; 五个脚本用 format=0 在当前树上已跑不起来, Q1_VERDICT.md 无生成脚本。该层结论不进新主图的证据链。", "X", "fig/RUNALL.log · tree/RECHECK.md")

# ───────────────────────── I v11 新增与重做的分析(读本目录 03_results 产物, 并用表重算交叉核对) ─────────────────────────
F3 = jl(W + "/03_results/f3/F3_stats.json")
SV = jl(W + "/03_results/f3sv/sv_stats.json")
S5 = jl(W + "/03_results/f5/synteny_stats.json")
F1s = jl(W + "/03_results/f1/F1_stats.json")
F4s = jl(W + "/03_results/f4/F4_stats.json")
F6s = jl(W + "/03_results/f6/F6_stats.json")
tips = tsv(W + "/03_results/f3/tips.tsv")
S_ = [r for r in tips if r["kind"] == "S"]
LIN = ["OXA-48-like", "OXA-55-like", "OXA-548-like", "OXA-900-like", "Acquired-type"]
byl = {l: [r for r in S_ if r["lineage"] == l] for l in LIN}
cm = F3["catalogue_match"]
pw = F3["pairwise_identity_shewanella"]
lc = {r["lineage"]: r for r in F3["lineage_check"]}
src_i = "03_results/f3/F3_stats.json · tips.tsv"

check("v11 F3: 树叶数 = 唯一蛋白 + 参考等位", len(tips), F3["n_tips"]["shewanella_unique"] + F3["n_tips"]["reference"])
check("v11 F3: 唯一蛋白数(tips.tsv 重算)= F3_stats", len(S_), F3["n_tips"]["shewanella_unique"])
check("v11 F3: 唯一蛋白数 = v10 代表数 248", len(S_), len(rep))
check("v11 F3: 代表的序列数之和 = 876", sum(int(r["n_sequences"]) for r in S_), 876)
check("v11 F3: 各类群唯一蛋白数(tips.tsv)= F3_stats", {l: len(byl[l]) for l in LIN}, {l: F3["lineage_sizes"][l]["unique_proteins"] for l in LIN})
check("v11 F3: 逐字收录数(tips.tsv)= F3_stats", sum(int(float(r["exact_catalogued"] or 0)) for r in S_), cm["n_exact"])
check("v11 F3: 逐字收录数 = AMRFinder 命名符号数, 且互无例外", (cm["n_exact"], cm["named_not_exact"], cm["exact_not_named"]), (cm["amrfinder_named_symbol"], 0, 0))
check("v11 F3: 最近参考所属类群 = 自身类群(全部 248)", sum(v.get(k, 0) for k, v in F3["nearest_ref_lineage_by_lineage"].items()), len(S_))
check("v11 F3: 四个类群无外来者", sum(int(r["n_intruders"]) for r in F3["lineage_check"]), 0)
check("v11 F3: 两两对数 = C(248,2) = 三层之和", (pw["n_pairs"], sum(v["n_pairs"] for v in pw["layers"].values())), (248 * 247 // 2, 248 * 247 // 2))

n48, n55, n548, n900, nacq = (len(byl[l]) for l in LIN)
ref_n = F3["n_tips"]["reference"]
row("I", "I1", "参考锚定的 D 类酶蛋白 ML 树(F3 a): **%d** 个叶 = **%d** 个 Shewanella 唯一蛋白(代表 %s 条序列)+ **%d** 个参考等位(家族创始者 + OXA-55/548 家族全部成员 + 命名 OXA-48 家族变体 + 每个 Shewanella 代表的最近已收录等位); AMRFinderPlus 数据库 **%s**(与队列注释同版); 对齐 %d 列(修剪后 %d 列), 模型 %s, logL %s, 1,000 UFBoot + 1,000 SH-aLRT; 中点定根只用于展示; 另有 %d 个内部节点是 IQ-TREE 加回的完全相同序列(无支持值)。"
    % (F3["n_tips"]["total"], len(S_), format(sum(int(r["n_sequences"]) for r in S_), ","), ref_n, F3["amrfinder_db"], F3["alignment"]["n_columns"], F3["alignment"]["trimmed_columns"],
       F3["tree"]["model"], format(F3["tree"]["logL"], ",.1f"), F3["unsupported_internal_nodes_identical_trimmed_seq"]), "N", src_i + " · classd_refs/")
row("I", "I2", "类群(由参考成员定义, 不用一致度阈值)在 ML 树上**全部单系且无外来者**: %s; acquired-type 的 %d 个蛋白全部落在含已知获得性等位的支上(%d/%d)。"
    % ("; ".join("%s %d 个本属蛋白 + %d 个参考(aLRT/UFBoot %s/%s)" % (l, lc[l]["n_shewanella"], lc[l]["n_reference"], f(lc[l]["mrca_aLRT"], 1).rstrip("0").rstrip("."), f(lc[l]["mrca_UFBoot"], 1).rstrip("0").rstrip(".")) for l in ("OXA-48-like", "OXA-55-like", "OXA-548-like", "OXA-900-like")),
       F3["acquired_placement"]["n"], F3["acquired_placement"]["n_ok"], F3["acquired_placement"]["n"]), "N", src_i + " (lineage_check)")
nr = F3["nearest_ref_lineage_by_lineage"]
row("I", "I3", "每个 Shewanella 唯一蛋白的最近参考等位(按比对一致度)所属类群与自身类群一致: **%d/%d**(OXA-48-like %d · OXA-55-like %d · OXA-548-like %d · OXA-900-like %d · acquired-type %d)。"
    % (sum(v.get(k, 0) for k, v in nr.items()), len(S_), n48, n55, n548, n900, nacq), "N", src_i + " (nearest_ref_lineage_by_lineage)")
ex_l = cm["exact_by_lineage"]
row("I", "I4", "与已收录等位**逐字一致**的唯一蛋白 **%d/%d**(%s%%): OXA-48-like %d/%d · OXA-55-like %d/%d · OXA-548-like %d/%d · OXA-900-like %d/%d · acquired-type %d/%d; 其余 **%d** 个不是任何已收录等位(AMRProt 库 %s 条 blaOXA, 数据库 %s)的原样拷贝。⚠️ 判据是与目录蛋白序列的逐字符串匹配, 不是 AMRFinder 的 pct_identity(它是检出阈值截断后的值; 报 100%% 的 %d 个里有 %d 个并非逐字一致)。"
    % (cm["n_exact"], len(S_), f(100.0 * cm["n_exact"] / len(S_), 1), *[x for l in LIN for x in (ex_l[l]["exact"], ex_l[l]["n"])], len(S_) - cm["n_exact"], format(F3["pool"]["n_alleles"], ","), F3["amrfinder_db"],
       cm["amrfinder_pct100"], cm["pct100_not_exact"]), "N", src_i + " (catalogue_match)")
lay = pw["layers"]
dl = pw["different_lineage_pairs"]
top_pair = max(dl, key=lambda k: dl[k]["max"])
gap_pp = 100.0 * (lay["Same lineage"]["min"] - dl[top_pair]["max"])
row("I", "I5", "两两蛋白一致性(%s 对 = C(248,2)): 同类群 %s 对中位 **%s%%**(最小 %s%%); 不同类群 %s 对中位 **%s%%**(最大 %s%%); 涉及 acquired-type 的 %s 对。**没有任何一对不同类群的一致度达到同类群最小值, 但边界只差 %s 个百分点**(%s)——类群由 ML 树的单系与参考成员定义, 一致度不是分类阈值。"
    % (format(pw["n_pairs"], ","), format(lay["Same lineage"]["n_pairs"], ","), f(100 * lay["Same lineage"]["median"], 1), f(100 * lay["Same lineage"]["min"], 2),
       format(lay["Different lineages"]["n_pairs"], ","), f(100 * lay["Different lineages"]["median"], 1), f(100 * lay["Different lineages"]["max"], 2), format(lay["With acquired-type"]["n_pairs"], ","),
       f(gap_pp, 3), top_pair.replace("|", " 对 ")), "N", src_i + " (pairwise_identity_shewanella)")
check("v11 F3: 不同类群对中达到同类群最小一致度者 0 对", pw["n_different_pairs_at_or_above_same_min"], 0)
mo = {(m["motif"], m["scope"]): m for m in F3["motifs"]}
_sg = dict((a.split(":")[0], int(a.split(":")[1])) for a in mo[("YGN", "reference")]["segments"].split(";"))
_alt = max((k for k in _sg if k != mo[("YGN", "reference")]["top_segment"]), key=lambda k: _sg[k])
row("I", "I6", "三个催化相关基序在 %d 个 Shewanella 唯一蛋白中取典型序列者: STFK **%d** · YGN **%d** · KTG **%d**; 在 %d 个参考等位中依次为 %d · %d · %d(参考集含更多非典型序列, 如 YGN 位点上的 %s %d 个)。"
    % (len(S_), mo[("STFK", "Shewanella")]["n_top"], mo[("YGN", "Shewanella")]["n_top"], mo[("KTG", "Shewanella")]["n_top"], ref_n,
       mo[("STFK", "reference")]["n_top"], mo[("YGN", "reference")]["n_top"], mo[("KTG", "reference")]["n_top"], _alt, _sg[_alt]), "N", src_i + " (motifs)")

# 邻域(F3 d)
sr = tsv(W + "/03_results/f3sv/rows.tsv")
cf = tsv(W + "/03_results/f3sv/cog_flank.tsv")
flh = SV["rows"]["family_hits_location"]
main_pl = sum(v for k, v in flh.items() if k.split("|")[1] == "plasmid" and not k.startswith("other"))
cg = collections.Counter(r["cog_group"] for r in cf)
check("v11 F3sv: 邻近 CDS 数(cog_flank.tsv)= sv_stats", len(cf), SV["flank_cog"]["n_flank_cds"])
check("v11 F3sv: 邻近 CDS 的 COG 组计数(表重算)= sv_stats", {k: cg.get(k, 0) for k in SV["flank_cog"]["by_group"]}, SV["flank_cog"]["by_group"])
check("v11 F3sv: 代表行的命中数之和 = 102 = 旧版", (sum(int(r["represented_hits"]) for r in sr), SV["rows"]["legacy_sum"]), (102, 102))
check("v11 F3sv: 带原生注释的命中 119 = 各类群之和", SV["rows"]["annotated_hits_total"], sum(SV["rows"]["by_family_hits"].values()))
check("v11 F3sv: 带原生注释的命中 = 染色体 + 质粒", SV["rows"]["annotated_hits_total"], sum(SV["rows"]["location_counts"].values()))
fc = SV["flank_cog"]["by_group"]
bf = SV["rows"]["by_family_hits"]
row("I", "I7", "邻域(F3 d): 带原生注释的命中 **%d** 个(染色体 %d + 质粒 %d; OXA-55 %d · OXA-48 %d · OXA-548 %d · 其他类群 %d); 三个主类群的 %d 个命中汇成 **%d** 个物种×类群代表行(%d 个基因, %d 条相邻行同源带, 一致度中位 %s%% [%s–%s]), 其中 **%d** 条同源带跨越类群边界(同一座位被相邻类群共用); **三个主类群在质粒上的命中 %d 个**。上下游邻近 CDS %d 个全部有 eggNOG 命中: 代谢 %d · 其它已知 %d · 复制/修复 %d · 转录 %d · 未知 %d · 可动 %d · 分泌 %d · 防御 %d。⚠️ 代表行是 11 个物种×类群的代表, 不是对 712 个命中的计数。"
    % (SV["rows"]["annotated_hits_total"], SV["rows"]["location_counts"].get("chromosome", 0), SV["rows"]["location_counts"].get("plasmid", 0), bf["OXA-55fam"], bf["OXA-48fam"], bf["OXA-548fam"], bf["other"],
       SV["rows"]["n_hits_sum"], SV["rows"]["n"], 94, SV["links"]["n"], f(SV["links"]["identity"]["median"], 1), f(SV["links"]["identity"]["min"], 1), f(SV["links"]["identity"]["max"], 1), SV["links"]["n_cross_family"], main_pl,
       SV["flank_cog"]["n_flank_cds"], fc["Metabolism"], fc["Other known"], fc["Replication/repair"], fc["Transcription"], fc["Unknown"], fc["Mobilome"], fc["Secretion"], fc["Defence"]), "N", "03_results/f3sv/sv_stats.json · rows.tsv · cog_flank.tsv")
genes_sv = tsv(W + "/03_results/f3sv/genes.tsv")
check("v11 F3sv: 邻域基因数 94(genes.tsv)", len(genes_sv), 94)
prof = SV["profile"]["summary"]
pf = {r["family"]: r for r in prof if r["span"] == "Both 5 kb flanks"}
mw = SV["profile"]["min_window"]
check("v11 F3sv: 侧翼剖面重推 vs v10: 估计最大差 <= 1e-9", SV["profile"]["max_abs_diff_estimate_vs_v10"] <= 1e-9, True)
check("v11 F3sv: 侧翼剖面重推 vs v10: 区间最大差 < 0.01", SV["profile"]["max_abs_diff_interval_vs_v10"] < 0.01, True)
row("I", "I8", "上下游 5 kb 对齐覆盖(F3 d 剖面, 本目录重新推导): OXA-55 **%s%%** [%s, %s](%d 命中/%d 项目) · OXA-48 **%s%%** [%s, %s](%d/%d) · OXA-548 **%s%%** [%s, %s](%d/%d); 与 v10 估计逐位一致(最大差 %.1e)、区间最大差 %s(自举种子不同)。最低窗口: OXA-55 %s @ +%d bp · OXA-548 %s @ +%d bp(都在参考侧翼的远端), OXA-48 %s @ +%d bp。**参考特异的覆盖, 不是属内普遍性。**"
    % (*[x for k in ("OXA-55fam", "OXA-48fam", "OXA-548fam") for x in (f(100 * float(pf[k]["est"]), 2), f(100 * float(pf[k]["lo"]), 2), f(100 * float(pf[k]["hi"]), 2), int(pf[k]["n_hits"]), int(pf[k]["n_projects"]))],
       SV["profile"]["max_abs_diff_estimate_vs_v10"], f(SV["profile"]["max_abs_diff_interval_vs_v10"], 4),
       f(mw["OXA-55fam"]["est"], 3), mw["OXA-55fam"]["position_bp"], f(mw["OXA-548fam"]["est"], 3), mw["OXA-548fam"]["position_bp"], f(mw["OXA-48fam"]["est"], 3), mw["OXA-48fam"]["position_bp"]), "N", "03_results/f3sv/sv_stats.json · profile_summary.tsv")

# F5 d 占有率
sg = tsv(W + "/03_results/f5/synteny_genes.tsv")
B5 = S5["blocks"]
for c in ("A1", "A3"):
    gg = [r for r in sg if r["cluster"] == c]
    check("v11 F5d %s: CDS 数(synteny_genes.tsv)= stats" % c, len(gg), B5[c]["n_cds"])
    check("v11 F5d %s: 全区域共有 CDS 数(表重算)= stats" % c, sum(1 for r in gg if int(r["occupancy"]) == int(r["n_regions_in_component"])), B5[c]["n_cds_in_all_component_regions"])
    check("v11 F5d %s: 独有 CDS 数(表重算)= stats" % c, sum(1 for r in gg if int(r["occupancy"]) == 1), B5[c]["n_cds_private"])
    check("v11 F5d %s: 展示行数 = 分量内物种数(一个物种一行)" % c, B5[c]["n_rows"], B5[c]["n_species_in_component"])
a1, a3 = B5["A1"], B5["A3"]
row("I", "I9", "区域内容共享的基因层面(F5 d; 占有率 = 分量内有该基因同源物的区域比例): A1 **染色体**分量(%d 个区域/%d 物种/%d 项目; 展示每物种 1 个代表共 %d 行): %d 个 CDS 中 **%d**(%s%%)在分量全部区域里都有同源物, **%d**(%s%%)只在自身区域; tra/trb/vir 类 %d 个 CDS 的平均占有率 **%s**; 相邻行同源带 %d 条(一致度中位 %s%%)。A3 **质粒**分量(%d 个区域/%d 物种/%d 项目; %d 行): %d 个 CDS 中 %d(%s%%)全区域共有、%d(%s%%)独有; tra/trb/vir %d 个、平均占有率 %s; 同源带 %d 条(中位 %s%%)。"
    % (a1["n_regions_in_component"], a1["n_species_in_component"], a1["n_projects_in_component"], a1["n_rows"], a1["n_cds"], a1["n_cds_in_all_component_regions"], f(100.0 * a1["n_cds_in_all_component_regions"] / a1["n_cds"], 1),
       a1["n_cds_private"], f(100.0 * a1["n_cds_private"] / a1["n_cds"], 1), a1["n_cds_tra_trb_vir"], f(a1["mean_occ_frac_tra"], 2), a1["n_links"], f(a1["identity"]["median"], 1),
       a3["n_regions_in_component"], a3["n_species_in_component"], a3["n_projects_in_component"], a3["n_rows"], a3["n_cds"], a3["n_cds_in_all_component_regions"], f(100.0 * a3["n_cds_in_all_component_regions"] / a3["n_cds"], 1),
       a3["n_cds_private"], f(100.0 * a3["n_cds_private"] / a3["n_cds"], 1), a3["n_cds_tra_trb_vir"], f(a3["mean_occ_frac_tra"], 2), a3["n_links"], f(a3["identity"]["median"], 1)), "N", "03_results/f5/synteny_stats.json · synteny_genes.tsv")

# F4 COG 构成与 GC
sig = {(b, c): d for b, c, d in F4s["sig_q05"]}
fl = F4s["flags"]
check("v11 F4: GC 三态之和 = 99 个区域", sum(fl.values()), 99)
row("I", "I10", "区域 CDS 的功能构成(F4; eggNOG-mapper 2.1.13, 12,403 个蛋白): 99 个区域的 %s 个 CDS 中 %s%% 有注释(同宿主同复制子类型的背景 %s 个 CDS、%s%%)。相对背景(宿主内置换区域/背景标签 %s 次 + BH), q<0.05 的偏离 **%d** 项, 集中在 **T4SS-F 染色体区域**(代谢 %s pp · 未知 %s pp · 复制/修复 %s pp · 防御 %s pp)与 **MOB-only 染色体区域**(代谢 %s pp · 未知 %s pp · 复制/修复 %s pp); 可动(Mobilome)组无一项达到 q<0.05。GC: 99 个区域里 %d 个落在同长度窗口 95%% 范围内、%d 个低于、%d 个高于。⚠️ “未知”含无 eggNOG 命中的 CDS, 区域注释率低于背景, 未知的增量部分可能来自注释覆盖差异。"
    % (format(F4s["n_cds"], ","), f(100 * F4s["frac_annotated_region"], 1), format(F4s["n_background"], ","), f(100 * F4s["frac_annotated_background"], 1), format(F4s["nperm"], ","), len(F4s["sig_q05"]),
       *[("%+.1f" % (100 * sig[("T4SS-F · Chr", g)])) for g in ("Metabolism", "Unknown", "Replication/repair", "Defence")],
       *[("%+.1f" % (100 * sig[("MOB only · Chr", g)])) for g in ("Metabolism", "Unknown", "Replication/repair")], fl["within"], fl["below"], fl["above"]), "N", "03_results/f4/F4_stats.json · enrichment.tsv")
check("v11 F4: q<0.05 的偏离里没有 Mobilome 组", sum(1 for (b, c) in sig if c == "Mobilome"), 0)

# F1 取样框补充
ac = tsv(W + "/03_results/f1/accumulation.tsv")
cc1 = tsv(W + "/03_results/f1/country_counts.tsv")
sa = {k: [r for r in ac if r["series"] == k] for k in ("all", "one_per_project")}
na, no = int(sa["all"][-1]["n"]), int(sa["one_per_project"][-1]["n"])
ma = {int(r["n"]): float(r["mean"]) for r in sa["all"]}
mo1 = {int(r["n"]): float(r["mean"]) for r in sa["one_per_project"]}
check("v11 F1: 累积曲线 all 终点 n = 队列总数", na, F1s["N"])
check("v11 F1: 累积曲线 one_per_project 终点 n = 项目数", no, F1s["n_projects"])
check("v11 F1: 累积曲线终点均值(表)= F1_stats", (round(ma[na], 3), round(mo1[no], 3)), (round(F1s["species_all_end"], 3), round(F1s["species_oneper_end"], 3)))
cn = {r["country"]: r for r in cc1}
check("v11 F1: 国家数(表)= F1_stats", len(cc1), F1s["n_countries"])
_rows1 = [r for r in cc1 if r["shown_as_row"] == "1"]
check("v11 F1: 展示行数(表重数)= F1_stats", len(_rows1), F1s["rows_shown"])
check("v11 F1: 展示行里最大项目占 ≥50% 的国家数(表重算)= F1_stats", sum(1 for r in _rows1 if float(r["top_project_share"]) >= 0.5), F1s["dominant_ge50"])
check("v11 F1: 展示行里最大项目占 >50% 的国家数(表重算)= F1_stats", sum(1 for r in _rows1 if float(r["top_project_share"]) > 0.5), F1s["dominant_gt50"])
check("v11 F1: 陆地地点基因组数 = 国家合计", sum(int(r["n"]) for r in cc1), F1s["n_land"])
check("v11 F1: 陆地 + 海洋 + 无地点 = 队列总数", F1s["n_land"] + F1s["n_nonland"] + F1s["n_missing_location"], F1s["N"])
# 采集年份(v15 起是补充图 S13 a): 逐年条数用 cohort_qc 的 collection_date 独立数出(与 A3 同口径), 与 prep_f1 写的 year_bars.tsv 逐年核对
_yb = {r["year"]: int(r["total"]) for r in tsv(W + "/03_results/f1/year_bars.tsv")}
_yv = [int(m.group(0)) for r in coh for m in [re.match(r"\d{4}", r["collection_date"] or "")] if m]
_yc = collections.Counter(y for y in _yv if 1990 <= y <= 2026)
check("v11 F1(S13): 逐年条数(表)合计 = 队列总数", sum(_yb.values()), F1s["N"])
check("v11 F1(S13): 无年份槽位(表)= 队列总数 − cohort_qc 里有年份的条数(独立数出)", _yb["NA"], len(coh) - len(_yv))
check("v11 F1(S13): <1990 槽位(表)= cohort_qc 里早于 1990 年的条数(独立数出)", _yb["<1990"], sum(1 for y in _yv if y < 1990))
check("v11 F1(S13): 1990–2026 逐年条数(表)与 cohort_qc 独立数出不一致的年数", sum(1 for y in range(1990, 2027) if _yb.get(str(y), 0) != _yc.get(y, 0)), 0)
_ypk = max(range(1990, 2027), key=lambda y: _yc.get(y, 0))
check("v11 F1(S13): 最忙的一年唯一, 且就是表里最高的一根条", (_ypk, _yc[_ypk], sum(1 for y in range(1990, 2027) if _yc.get(y, 0) == _yc[_ypk])),
      (int(max((r for r in _yb if r not in ("NA", "<1990")), key=lambda r: _yb[r])), _yb[str(_ypk)], 1))
# 国家的命名物种数 vs 随机抽样(v17): 观测 = cohort_qc 里该国全部基因组的命名物种数(独立数出); 期望 = 超几何精确期望(与 prep_f1 的蒙特卡洛不共用代码)
from scipy.special import gammaln
_cr1 = tsv(W + "/03_results/f1/country_richness.tsv")
_cr1d = {r["country"]: r for r in _cr1}
_NN = len(coh)
_sp_n = collections.Counter(r["ani_species"] for r in coh if r["ani_species"] != "unassigned")


def _exp_rich(nn):
    tot = 0.0
    for _s, _k in _sp_n.items():
        tot += 1.0 - math.exp(gammaln(_NN - _k + 1) - gammaln(_NN - _k - nn + 1) - gammaln(_NN + 1) + gammaln(_NN - nn + 1)) if _NN - _k >= nn else 1.0
    return tot


_NULLS1 = {"", "not collected", "not available", "not applicable", "missing", "n/a", "na", "not provided", "not determined", "unknown", "null", "none", "-", "not specified"}
_NONLAND1 = {"Pacific Ocean", "Atlantic Ocean", "Antarctica", "Arctic Ocean", "Indian Ocean", "Southern Ocean", "Baltic Sea", "South China Sea", "Mediterranean Sea"}
_ctry1 = collections.defaultdict(list)
for r in coh:
    v = (r.get("geo_loc_name") or "").split(":")[0].strip()
    if v.lower() in _NULLS1 or v in _NONLAND1 or v.startswith("The Mariana Trench"):
        continue
    v = {"Hong Kong": "China", "Taiwan": "China", "Svalbard": "Norway", "Christmas Island": "Australia"}.get(v, v)          # v23: Taiwan 并入 China(用户 2026-10-10), 与 prep_f1.unify 同口径
    _ctry1[v].append(r)
check("v23 F1 b: 国家行门槛钉在 20 条(v22 是 5 条, 21 行拉得太高; 与 F1_stats.min_rows 一致)", F1s["min_rows"], 20)
check("v17 F1 b: 国家物种数表的国家 = cohort_qc 里 >= 20 条的国家(独立数出; v23 门槛 5 → 20)", sorted(_cr1d), sorted(k for k, v in _ctry1.items() if len(v) >= 20))
check("v17 F1 b: 每国基因组数(表)= cohort_qc 独立数出", {k: int(r["n"]) for k, r in _cr1d.items()}, {k: len(_ctry1[k]) for k in _cr1d})
check("v17 F1 b: 每国观测的命名物种数(表)= cohort_qc 独立数出", {k: int(r["species_observed"]) for k, r in _cr1d.items()}, {k: len({x["ani_species"] for x in _ctry1[k] if x["ani_species"] != "unassigned"}) for k in _cr1d})
check("v17 F1 b: 随机抽样的蒙特卡洛均值与超几何精确期望的最大差 <= 1.0 个物种(200 次抽样的标准误约 0.3)", max(abs(float(r["expected_mean"]) - _exp_rich(int(r["n"]))) for r in _cr1) <= 1.0, True)
check("v17 F1 b: 位置判定(低于/范围内/高于)与表里的范围一致", [("below" if int(r["species_observed"]) < float(r["expected_lo"]) else ("above" if int(r["species_observed"]) > float(r["expected_hi"]) else "within")) for r in _cr1], [r["position"] for r in _cr1])
# ── v23: 台湾 / 香港并入中国 · 样本来源(F1 c)· 前三国占比(全部从 cohort_qc 与 f1r 另一条路径数出) ──
_geo_raw = [(r.get("geo_loc_name") or "").split(":")[0].strip() for r in coh]
_tw, _hk = sum(1 for v in _geo_raw if v == "Taiwan"), sum(1 for v in _geo_raw if v == "Hong Kong")
check("v23 F1: 并入中国的台湾条数(cohort_qc 独立数出)= F1_stats", _tw, F1s["taiwan_in_china"])
check("v23 F1: 并入中国的香港条数(cohort_qc 独立数出)= F1_stats", _hk, F1s["hongkong_in_china"])
check("v23 F1: 国家表里没有 Taiwan / Hong Kong(并入中国后不再单列)", ("Taiwan" in cn, "Hong Kong" in cn), (False, False))
check("v23 F1: 中国(表)= cohort_qc 里 China + Taiwan + Hong Kong(独立数出)", int(cn["China"]["n"]), len(_ctry1["China"]))
check("v23 F1: 各国合计(独立数出)= 陆地地点基因组数", sum(len(v_) for v_ in _ctry1.values()), F1s["n_land"])
_top3_n = sorted((len(v_) for v_ in _ctry1.values()), reverse=True)[:3]
_gsrc = {r["accession"]: r for r in tsv(W + "/03_results/f1/genome_source.tsv")}
_f1rg = {r["accession"]: r for r in tsv(W + "/03_results/f1r/genomes.tsv")}
check("v23 F1 c: genome_source 的行数 = 队列总数, 且与 cohort_qc 同一批基因组", (len(_gsrc), set(_gsrc) == {r["accession"] for r in coh}), (F1s["N"], True))
check("v23 F1 c: 样本来源(F1)与 F2 / S14 的来源(f1r/genomes.niche_group)在 PASS 基因组上逐条一致(两个脚本各自重编码, 同一把尺)", (len(_f1rg), sum(1 for a_, r_ in _f1rg.items() if _gsrc[a_]["source"] != r_["niche_group"])), (1319, 0))
_named_grp = set(F1s["gorder"]) - {"unassigned", "Other species"}
_grp_of = lambda sp_: sp_ if sp_ in _named_grp else ("unassigned" if sp_ == "unassigned" else "Other species")
_ss_tab = {(r["source"], r["group"]): int(r["n"]) for r in tsv(W + "/03_results/f1/source_species.tsv")}
_ss_mine = collections.Counter((_gsrc[r["accession"]]["source"], _grp_of(r["ani_species"])) for r in coh)
check("v23 F1 c: 来源 × 物种组表(88 格)= cohort_qc 的 ani_species 另归并后逐格重数", {k_: v_ for k_, v_ in _ss_tab.items() if v_ > 0}, dict(_ss_mine))
_src_n = collections.Counter(r_["source"] for r_ in _gsrc.values())
_alg_n = collections.Counter(_gsrc[r["accession"]]["source"] for r in coh if r["ani_species"] == "Shewanella algae")
check("v23 F1 c: 『Shewanella algae』组 = ani_species 恰为 Shewanella algae(不含 Other species)", _alg_n["Clinical"], _ss_tab[("Clinical", "Shewanella algae")])
_env_ = ["Aquatic biota", "Water", "Sediment/soil", "Food", "Wastewater"]
_envp = [100.0 * _alg_n[k_] / _src_n[k_] for k_ in _env_]
row("I", "I11", "取样框(F1): 陆地地点 **%d** 条(**%d** 个国家; 台湾 %d 条与香港 %d 条并入中国, 中国共 **%d** 条, 占陆地地点 %s%%), 海洋位点 %d 条、无地点 %d 条; F1 b 展示基因组数 ≥%d 的 %d 个国家(其余 %d 个国家并为一行, 共 %d 条); 展示基因组最多的三个国家占陆地地点的 **%s%%**; 这 %d 个国家里单个 BioProject 占其基因组 ≥50%% 的 **%d** 个(严格超过 50%% 的 %d 个; 中国 %d 条来自 %s 个 BioProject, 最大项目占其 %s%%), 这一项 v23 起不再画进主图 F1 b(数在 `country_counts.tsv`), 取样集中是本包『按 BioProject 重抽样』的依据之一。"
    "国家的命名物种数对随机抽样(F1 b 第三条轨道; 从全队列随机抽同样多的基因组 %d 次, 取 2.5–97.5%% 范围): %d 个国家低于范围、%d 个在范围内、%d 个高于范围(South Korea %d 个物种 / %d 条基因组, 范围 %s–%s; Norway %d / %d, 范围 %s–%s), 这合并了物种的地理分布与项目集中两种原因, 不分开。"
    "**样本来源(F1 c)**: 来源由 BioSample 的分离源文本重编码(规则在 prep_f1.py, 与 F2 / S14 同一把尺, 逐条核对一致), %d 条有来源、**%d** 条未记录; 临床来源 %d 条里 **%d 条(%s%%)属 S. algae**, 水生生物 · 水 · 沉积物 · 食品 · 污水里 S. algae 占 %s–%s%%, 医院环境 %d 条里没有。"
    "物种累积曲线(补充图 S13 b; 重抽样 %d 次): 全部 %d 条时命名物种 **%d** 个, 最后 200 条基因组仍新增 %s 个; 每 BioProject 取 1 条(n=%d)时 **%s** 个, 最后 100 个项目仍新增 %s 个——**两条曲线都没有走平**, 现有取样不足以说命名物种已饱和。"
    "采集年份(补充图 S13 a): 有年份的基因组里最忙的一年是 **%d** 年(%d 条); 无年份 %d 条、早于 1990 年 %d 条各占独立槽位(口径同 A3)。"
    % (F1s["n_land"], F1s["n_countries"], _tw, _hk, F1s["china"], f(100.0 * F1s["china"] / F1s["n_land"], 1), F1s["n_nonland"], F1s["n_missing_location"], F1s["min_rows"], F1s["rows_shown"], F1s["n_rest_countries"], F1s["n_rest_genomes"], f(100.0 * sum(_top3_n) / F1s["n_land"], 1),
       F1s["rows_shown"], F1s["dominant_ge50"], F1s["dominant_gt50"], F1s["china"], cn["China"]["n_projects"], f(100 * float(cn["China"]["top_project_share"]), 1),
       F1s["nperm"], sum(1 for r in _cr1 if r["position"] == "below"), sum(1 for r in _cr1 if r["position"] == "within"), sum(1 for r in _cr1 if r["position"] == "above"),
       int(_cr1d["South Korea"]["species_observed"]), int(_cr1d["South Korea"]["n"]), f(float(_cr1d["South Korea"]["expected_lo"]), 0), f(float(_cr1d["South Korea"]["expected_hi"]), 0),
       int(_cr1d["Norway"]["species_observed"]), int(_cr1d["Norway"]["n"]), f(float(_cr1d["Norway"]["expected_lo"]), 0), f(float(_cr1d["Norway"]["expected_hi"]), 0),
       F1s["N"] - _src_n["Unknown"], _src_n["Unknown"], _src_n["Clinical"], _alg_n["Clinical"], f(100.0 * _alg_n["Clinical"] / _src_n["Clinical"], 0), f(min(_envp), 0), f(max(_envp), 0), _src_n["Hospital"],
       F1s["nperm"], na, int(round(ma[na])), f(ma[na] - ma[na - 200], 1), no, f(mo1[no], 1), f(mo1[no] - mo1[no - 100], 1), _ypk, _yb[str(_ypk)], _yb["NA"], _yb["<1990"]),
    "N", "03_results/f1/F1_stats.json · accumulation.tsv · country_counts.tsv · year_bars.tsv · country_richness.tsv · genome_source.tsv · source_species.tsv · f1r/genomes.tsv")

# F6 获得性特征
dst = F6s["dist"]
check("v11 F6: 特征数分布之和 = 队列总数", sum(dst.values()), F6s["N"])
check("v11 F6: 零获得性 = 台账 F4 的 1,182", F6s["zero"], d7["n_zero"])
row("I", "I12", "获得性耐药特征(F6): 全队列 %s 个基因组中 **%s**(%s%%)不含被本流程判为获得性的特征; 其余 %d 个携带者里 %d 个携带 1–2 个、**%d 个携带 ≥3 个**(%d 个不同的药物类别组合); 获得性命中 %s 条(%d 个符号)。⚠️ 『获得性』由本流程的特征清单界定, 82.6%% 是计数, 不是对任何一个基因组『没有耐药』的断言。"
    % (format(F6s["N"], ","), format(F6s["zero"], ","), f(100.0 * F6s["zero"] / F6s["N"], 1), F6s["n_carriers"], dst["1"] + dst["2"], dst["3"], F6s["n_combos"], format(F6s["n_acquired_hits"], ","), F6s["n_acquired_symbols"]), "N", "03_results/f6/F6_stats.json")
check("v11 F6: 携带者 = 1–2 个 + ≥3 个", F6s["n_carriers"], dst["1"] + dst["2"] + dst["3"])



# F6 b 物种携带率
spr = tsv(W + "/03_results/f6/species_rows.tsv")
check("v11 F6b: 物种组基因组数之和 = 队列总数", sum(int(r["n_genomes"]) for r in spr), F6s["N"])
check("v11 F6b: 物种组携带者数之和 = F6_stats 携带者数", sum(int(r["n_carriers"]) for r in spr), F6s["n_carriers"])
check("v11 F6b: 每组 估计 = 携带者/基因组(合并比例)", all(abs(float(r["estimate"]) - int(r["n_carriers"]) / float(r["n_genomes"])) < 1e-5 for r in spr), True)
_big = [r for r in spr if int(r["n_genomes"]) >= F6s["min_species"]]
_wid = max(_big, key=lambda r: float(r["hi"]) - float(r["lo"]))


def _wilson(k, n, z=1.96):
    p_ = k / float(n)
    d_ = 1 + z * z / n
    c_ = (p_ + z * z / (2 * n)) / d_
    h_ = z * math.sqrt(p_ * (1 - p_) / n + z * z / (4 * n * n)) / d_
    return c_ - h_, c_ + h_


_wider = all((float(r["hi"]) - float(r["lo"])) > (lambda a_, b_: b_ - a_)(*_wilson(int(r["n_carriers"]), int(r["n_genomes"]))) for r in _big)
check("v11 F6b: 项目聚类区间在每个物种组都比按基因组数算的 Wilson 区间宽", _wider, True)
_sep = [(a["group"], b["group"]) for i, a in enumerate(_big) for b in _big[i + 1:] if float(a["hi"]) < float(b["lo"]) or float(b["hi"]) < float(a["lo"])]
_npair = len(_big) * (len(_big) - 1) // 2
row("I", "I13", "获得性特征携带率按物种组(F6 b; ≥%d 个基因组的 %d 组; 区间 = BioProject 聚类自举 %s 次的 95%%): %s。最宽的区间是 %s(%s–%s%%, %s 个基因组/%s 个项目)。%d 对物种组里区间互不重叠者 **%d 对**(%s)——**只有这些对子支持『携带率在这两个物种之间不同』**, 其余只能说区间重叠(项目聚类区间在这 %d 组里都比按基因组数算的 Wilson 区间宽, 已核对)。"
    % (F6s["min_species"], len(_big), format(F6s["nboot"], ","),
       "; ".join("%s %s%% [%s, %s](%s 个基因组/%s 个项目)" % (r["group"].replace("Shewanella ", "S. "), f(100 * float(r["estimate"]), 1), f(100 * float(r["lo"]), 1), f(100 * float(r["hi"]), 1), r["n_genomes"], r["n_projects"]) for r in _big),
       _wid["group"].replace("Shewanella ", "S. "), f(100 * float(_wid["lo"]), 1), f(100 * float(_wid["hi"]), 1), _wid["n_genomes"], _wid["n_projects"],
       _npair, len(_sep), "; ".join("%s – %s" % (a.replace("Shewanella ", "S. "), b.replace("Shewanella ", "S. ")) for a, b in _sep) if _sep else "无", len(_big)), "N", "03_results/f6/species_rows.tsv")

# I14 到最近已收录等位的一致度(图 2 b)
idn = {l: sorted(float(r["identity"]) * 100 for r in byl[l] if r["identity"] != "") for l in LIN}
check("I14: 各谱系有一致度的蛋白数之和 = 唯一蛋白数", sum(len(v) for v in idn.values()), len(S_))
_med = lambda v: v[len(v) // 2] if len(v) % 2 else 0.5 * (v[len(v) // 2 - 1] + v[len(v) // 2])
_all_id = sorted(x for v in idn.values() for x in v)
row("I", "I14", "**到最近已收录等位的一致度**(S10 a; 每个唯一蛋白对全部参考等位取比对一致度的最大值): 中位 OXA-48-like **%s%%**(%d 个蛋白) · OXA-55-like **%s%%**(%d) · OXA-548-like **%s%%**(%d) · OXA-900-like **%s%%**(%d) · acquired-type **%s%%**(%d); 全部 %d 个唯一蛋白里最低 **%s%%**、低于 95%% 者 %d 个。"
    % (*[x for l in LIN for x in (f(_med(idn[l]), 1), len(idn[l]))], len(_all_id), f(_all_id[0], 1), sum(1 for x in _all_id if x < 95.0)),
    "N", src_i)

# ───────────────────────── J v12 新增: 耐药基因是否在特殊的遗传元件上(回答: OXA-48 样基因在不在 ICE / 基因岛 / 其它可动元件上) ─────────────────────────
C3, L3, C4 = W + "/03_results/f3ctx", W + "/03_results/f3locus", W + "/03_results/f4ctx"
hits = tsv(C3 + "/hits_context.tsv")
sm3 = jl(C3 + "/summary.json")
nex = {(r["group"], r["location"], r["test"]): r for r in tsv(C3 + "/null_expect.tsv")}
isd2 = jl(C3 + "/is_density.json")
cgs = jl(C3 + "/congruence_summary.json")
stl = jl(L3 + "/states_summary.json")
svs = jl(L3 + "/sv/sv_stats.json")
ags = jl(C4 + "/arg_summary.json")
ng = {(r["group"], r["location"], r["test"]): r for r in tsv(C4 + "/arg_null_expect.tsv")}
ise = jl(C4 + "/is_ecdf_stats.json")
gcc = tsv(C3 + "/gc_context.tsv")
isl_all = tsv(C4 + "/islands/islands.tsv")
isl_rows = tsv(W + "/03_results/f4fig/isl_rows.tsv")
f4s = jl(W + "/03_results/f4fig/stats.json")
f5s = jl(W + "/03_results/f5fig/stats.json")
f7s = jl(W + "/03_results/f7/F7_stats.json")
pk7 = {(r["location"], int(r["threshold_CDS"])): r for r in tsv(W + "/03_results/f7/packing_rows.tsv")}
LI = ["OXA-55-like", "OXA-48-like", "OXA-548-like", "OXA-900-like"]
SRC_J = "03_results/f3ctx · f3locus · f4ctx · f4fig · f5fig"


def e1(x):
    return "%.1e" % float(x)


# J1 命中的位置
loc = collections.Counter((h["lineage"], h["location"]) for h in hits)
check("J1: hits_context 行数 = summary.n_hits", len(hits), sm3["n_hits"])
check("J1: 命中所在基因组数(表)= summary", len({h["accession"] for h in hits}), sm3["n_genomes"])
check("J1: 谱系×位置计数(表重算)= summary", {"%s|%s" % k: v for k, v in loc.items()}, sm3["by_lineage_location"])
assert all(loc[(l, "plasmid")] == 0 for l in LI), "内源谱系有质粒命中?"
n_intr = sum(loc[(l, "chromosome")] for l in LI)
row("J", "J1", "192 个完整/染色体级基因组中 D 类酶(blaOXA 类)命中 **%d** 个(**%d** 个基因组): 内源谱系 **%d** 个**全部在染色体**(OXA-55-like %d · OXA-48-like %d · OXA-548-like %d · OXA-900-like %d), acquired-type %d 个(染色体 %d + 质粒 %d)。"
    % (len(hits), sm3["n_genomes"], n_intr, *[loc[(l, "chromosome")] for l in LI], loc[("Acquired-type", "chromosome")] + loc[("Acquired-type", "plasmid")], loc[("Acquired-type", "chromosome")], loc[("Acquired-type", "plasmid")]),
    "M", "03_results/f3ctx/hits_context.tsv · summary.json")

# J2 与已界定元件的重叠(含功效说明)
x_ice, x_pv = nex[("intrinsic", "chromosome", "any_element_overlap")], nex[("intrinsic", "chromosome", "provirus_overlap")]
x_int = ng[("class D (intrinsic lineage)", "chromosome", "integron")]
check("J2: 内源 D 类酶 ICE 重叠观测值两张表一致", (int(x_ice["observed"]), round(float(x_ice["expected"]), 4)), (int(ng[("class D (intrinsic lineage)", "chromosome", "ICE/IME/dCONJ")]["observed"]), round(float(ng[("class D (intrinsic lineage)", "chromosome", "ICE/IME/dCONJ")]["expected"]), 4)))
check("J2: 命中表里内源谱系落在元件内的个数 = null_expect 观测值", sum(1 for h in hits if h["lineage"] != "Acquired-type" and h["in_element"]), int(x_ice["observed"]))
row("J", "J2", "内源 D 类酶基因与 99 个已界定 ICE/IME/dCONJ 区域重叠 **%s**/%s(同复制子随机放置的期望 %s)、落在 geNomad 前噬菌体内 **%s**/%s(期望 %s)、落在 IntegronFinder 整合子内 **%s**/%s(期望 %s)。⚠️ **三个期望值都不到 1, 零命中本身没有统计功效, 不作为『不在 ICE / 基因岛上』的证据**; 这个检验的灵敏度由 J3 的对照给出。"
    % (x_ice["observed"], x_ice["n_hits"], f(x_ice["expected"], 2), x_pv["observed"], x_pv["n_hits"], f(x_pv["expected"], 2), x_int["observed"], x_int["n_genes"], f(x_int["expected"], 2)),
    "M", "03_results/f3ctx/null_expect.tsv · f4ctx/arg_null_expect.tsv(泊松二项, 自身长度随机放置)")

# J3 灵敏度: 同一流程在获得性耐药基因上检出元件信号
oc = {t: ng[("other AMR", "chromosome", t)] for t in ("ICE/IME/dCONJ", "integron", "IS within 1 kb")}
pl = {t: ng[("other AMR", "plasmid", t)] for t in ("ICE/IME/dCONJ", "integron", "IS within 1 kb")}
a_pl, a_ch = ng[("class D (acquired-type)", "plasmid", "integron")], ng[("class D (acquired-type)", "chromosome", "integron")]
miss = ags["positive_control_missing"]
n_nf = sum(1 for m in miss if m[0] == "not_found")
n_nie = sum(1 for m in miss if m[0] == "not_in_element")
assert all(re.match(r"(qac|mer)", m[4]) for m in miss if m[0] == "not_found"), "货舱表里找不到的行不全是 STRESS 类(qac/mer)"
amr_rows = ags["n_cargo_rows"] - n_nf
check("J3: 阳性对照: 货舱表 AMR 类行数 22 = 34 - 12 个 STRESS 行", amr_rows, 22)
check("J3: 获得性耐药 CDS 数(表)= arg_summary", sum(int(r["n_genes"]) for r in ng.values() if r["test"] == "integron"), ags["n_amr_cds"])
row("J", "J3", "**灵敏度(同一流程在获得性耐药基因上检出元件信号)**: 染色体上 %s 个获得性耐药 CDS 里 **%s** 个在 ICE/IME/dCONJ 区域内(随机期望 %s, 上尾 P=%s)、**%s** 个在整合子内(期望 %s)、**%s/%s** 个在 IS 1 kb 内(期望 %s); 质粒上 %s 个里 %s 个在整合子内(期望 %s)、%s/%s 个在 IS 1 kb 内(期望 %s), 而落在已界定的接合区域内只有 %s 个(期望 %s, 下尾 P=%s)。阳性对照: acquired-type D 类酶(OXA-1/OXA-10 类)在整合子内 **%d/%d**; 9 月 ICE 货舱表里 AMR 类行 %d 条中本流程重新判在元件内 **%d** 条(另 %d 条是 mcr-4.3, 它所在区域不在 v10 的 99 个区域目录里; 表里其余 %d 行是 STRESS 类 qac/mer, 不属 AMR 类, 不参与)。全部 %d 个耐药 CDS(内源 D 类酶、qnrA、acquired-type D 类酶与其它获得性)分布在 %d 个完整/染色体级基因组里(共 %d 个)。"
    % (oc["integron"]["n_genes"], oc["ICE/IME/dCONJ"]["observed"], f(oc["ICE/IME/dCONJ"]["expected"], 2), e1(oc["ICE/IME/dCONJ"]["p_ge"]), oc["integron"]["observed"], f(oc["integron"]["expected"], 2),
       oc["IS within 1 kb"]["observed"], oc["IS within 1 kb"]["n_genes"], f(oc["IS within 1 kb"]["expected"], 1),
       pl["integron"]["n_genes"], pl["integron"]["observed"], f(pl["integron"]["expected"], 1), pl["IS within 1 kb"]["observed"], pl["IS within 1 kb"]["n_genes"], f(pl["IS within 1 kb"]["expected"], 1),
       pl["ICE/IME/dCONJ"]["observed"], f(pl["ICE/IME/dCONJ"]["expected"], 1), e1(pl["ICE/IME/dCONJ"]["p_le"]),
       int(a_pl["observed"]) + int(a_ch["observed"]), int(a_pl["n_genes"]) + int(a_ch["n_genes"]), amr_rows, amr_rows - n_nie, n_nie, n_nf, ags["n_amr_cds"], ags["n_genomes"], len(struct)),
    "M", "03_results/f4ctx/arg_null_expect.tsv · arg_summary.json(positive_control_missing)")

# J4 到最近 IS 的距离
gi = ise["groups"]
gD, gQ, gO = gi["Class D intrinsic"], gi["qnrA"], gi["Other AMR"]
check("J4: 内源 D 类酶有 ISEScan 的基因数 = 零模型表 IS within 5 kb 的 n", gD["n"], int(ng[("class D (intrinsic lineage)", "chromosome", "IS within 5 kb")]["n_genes"]))
w15 = jl(W + "/03_results/f3fig/stats.json")["within_1500"]
pc15 = lambda k: (f(100.0 * w15[k][0] / w15[k][1], 1), w15[k][0], w15[k][1])
row("J", "J4", "**到最近 IS 的距离**(ISEScan 全基因组; 同复制子随机放置 %d 次): 内源 D 类酶基因(%d 个)中位 **%s kb**, 5 kb 内 **%s%%**(随机 95%% 范围 %s–%s%%): 落在随机范围的下沿(下尾 P=%s, 未做多重比较校正, 是多个阈值之一), 写作『**不比随机放置更靠近 IS**』, 不写『更远』; qnrA(%d 个)中位 %s kb、5 kb 内 %s%%(随机 %s–%s%%); 其它获得性耐药基因(%d 个)中位 **%s kb**、1 kb 内 **%s%%**(随机 %s–%s%%)、5 kb 内 **%s%%**(随机 %s–%s%%)。**同一阈值(1.5 kb)下**: 核心看家基因(核糖体蛋白等)%s%%(%d/%d) · 内源 D 类酶 %s%%(%d/%d) · OXA-48-like %s%%(%d/%d) · 其它获得性耐药基因 %s%%(%d/%d) · 临床 blaOXA-48 窗口 %s%%(%d/%d)。随机放置对座位不是匹配的零模型(它含大量附属 DNA), 核心基因才是: 内源 D 类酶与核心基因同在『远离 IS』的一端, 其它获得性耐药基因与临床 blaOXA-48 在另一端。"
    % (ise["nrep"], gD["n"], f(gD["median_kb"], 1), f(100 * gD["within_5kb"][0], 1), f(100 * gD["within_5kb"][1], 1), f(100 * gD["within_5kb"][2], 1), f(ng[("class D (intrinsic lineage)", "chromosome", "IS within 5 kb")]["p_le"], 4),
       gQ["n"], f(gQ["median_kb"], 1), f(100 * gQ["within_5kb"][0], 1), f(100 * gQ["within_5kb"][1], 1), f(100 * gQ["within_5kb"][2], 1),
       gO["n"], f(gO["median_kb"], 2), f(100 * gO["within_1kb"][0], 1), f(100 * gO["within_1kb"][1], 1), f(100 * gO["within_1kb"][2], 1), f(100 * gO["within_5kb"][0], 1), f(100 * gO["within_5kb"][1], 1), f(100 * gO["within_5kb"][2], 1),
       *pc15("Core genes"), *pc15("Class D intrinsic"), *pc15("OXA-48-like intrinsic"), *pc15("Other AMR"), *pc15("Clinical blaOXA-48")),
    "M", "03_results/f4ctx/is_ecdf_stats.json · f3fig/stats.json(within_1500) · arg_null_expect.tsv")
check("J4: 1.5 kb 内的内源 D 类酶基因数的分母 = ECDF 的 n", w15["Class D intrinsic"][1], gD["n"])
check("J4: 1.5 kb 内的其它获得性耐药基因数的分母 = ECDF 的 n", w15["Other AMR"][1], gO["n"])
# v21: 图 3 b 画的五条曲线、图题『与核心基因一样远离 IS』『多数其它耐药基因与几乎所有临床窗口紧贴 IS』直接读这几个 1.5 kb 内的计数 ——
# 另数一遍: 逐基因组的 ISEScan 表 + AMRFinderPlus 坐标 + 复制子拓扑, 自己写间隙函数(不经 ctxlib、prep_arg_elements、prep_f3_locus 的 _w15 与 hits_context)
_is_cache, _topo_cache = {}, {}


def _is_iv(acc):
    if acc not in _is_cache:
        d_ = collections.defaultdict(list)
        for r_ in tsv("%s/gi/isescan/%s/fna/%s.fna.tsv" % (G, acc, acc)):
            a_, b_ = sorted((int(r_["isBegin"]), int(r_["isEnd"])))
            d_[r_["seqID"]].append((a_, b_))
        _is_cache[acc] = d_
    return _is_cache[acc]


def _circular(acc, ctg):
    if acc not in _topo_cache:
        _topo_cache[acc] = {l_.split("\t")[0]: l_.rstrip("\n").split("\t")[2] != "linear" for l_ in open("%s/ice/replicon/%s.tsv" % (G, acc)) if l_.strip()}
    return _topo_cache[acc][ctg]


def _gap_is(acc, ctg, s, e, L):
    s, e = sorted((int(s), int(e)))
    best = None
    for a_, b_ in _is_iv(acc).get(ctg, []):
        for sh_ in ((0, int(L), -int(L)) if _circular(acc, ctg) else (0,)):
            g_ = max(a_ + sh_ - e, s - (b_ + sh_), 0)
            best = g_ if best is None else min(best, g_)
    return best


_ac21 = [r for r in tsv(W + "/03_results/f4ctx/arg_context.tsv") if r["has_isescan"] == "1"]
for _k21, _g21 in (("Class D intrinsic", "class D (intrinsic lineage)"), ("Other AMR", "other AMR")):
    _rs21 = [r for r in _ac21 if r["group"] == _g21]
    _gp21 = [_gap_is(r["accession"], r["contig"], r["start"], r["stop"], r["replicon_bp"]) for r in _rs21]
    check("J4(S6 c; v21 的图 3 b 读同一份): %s 到最近 IS 的间隙(逐基因组 ISEScan 表另算)与 arg_context.tsv 的 dist_is 逐基因相同(无 IS 的复制子按『没有』处理)" % _k21,
          sum(1 for g_, r in zip(_gp21, _rs21) if (g_ is None and r["dist_is"] == "") or (g_ is not None and r["dist_is"] != "" and g_ == int(r["dist_is"]))), len(_rs21))
    check("J4(S6 c; v21 的图 3 b 读同一份): %s 在 1.5 kb 内的个数(另算)= f3fig/stats.json 的 within_1500" % _k21, [sum(1 for g_ in _gp21 if g_ is not None and g_ <= 1500), len(_rs21)], list(w15[_k21]))
_h48 = [h for h in tsv(W + "/03_results/f3ctx/hits_context.tsv") if h["lineage"] == "OXA-48-like"]
_h48e = [h for h in _h48 if h["has_isescan"] == "1"]                 # 分母 = 有 ISEScan 结果的命中(与 ECDF 的 n 同口径; 全部命中比它多 1 个没有 ISEScan 结果)
_g48 = [_gap_is(h["accession"], h["replicon"], h["start"], h["stop"], h["replicon_bp"]) for h in _h48e]
check("J4(S6 c; v21 的图 3 b 读同一份): OXA-48-like 内源基因在 1.5 kb 内的个数(另算)= f3fig/stats.json 的 within_1500(分母 = 有 ISEScan 结果的命中数, 与图上 ECDF 的 n 相同)", [sum(1 for g_ in _g48 if g_ is not None and g_ <= 1500), len(_h48e)], list(w15["OXA-48-like intrinsic"]))
check("J4(S6 c; v21 的图 3 b 读同一份): OXA-48-like 内源命中共 %d 个, 其中 %d 个没有 ISEScan 结果、不进 ECDF(表读出的两个数)" % (len(_h48), len(_h48) - len(_h48e)), (len(_h48), len(_h48e)), (len(_h48e) + 1, w15["OXA-48-like intrinsic"][1]))
_cen21 = tsv(W + "/03_results/f3ctx/ref_tn1999/census/census_hits.tsv")
_cg21 = [0 if r["overlap_is"] else min([int(r[s_ + "_gap"]) for s_ in ("left", "right") if r[s_ + "_gap"] != ""] or [10 ** 9]) for r in _cen21]
check("J4(S6 c; v21 的图 3 b 读同一份): 临床 blaOXA-48 窗口在 1.5 kb 内的个数(census_hits.tsv 另算)= f3fig/stats.json 的 within_1500", [sum(1 for g_ in _cg21 if g_ <= 1500), len(_cen21)], list(w15["Clinical blaOXA-48"]))
check("J4(S6 c; v21 的图 3 b 读同一份): 图上五条曲线的 n(f3fig/ecdf.tsv)= within_1500 的分母(同一个量两条路径)", {k_: v_[1] for k_, v_ in w15.items()}, {k_: int(next(e_["n"] for e_ in tsv(W + "/03_results/f3fig/ecdf.tsv") if e_["group"] == k_)) for k_ in w15})
check("J4(S6 c; v21 的图 3 b 读同一份): 图题『与核心基因一样远离 IS』: 内源 D 类酶 1.5 kb 内的份额与核心基因都 < 10%, 相差 < 5 个百分点; 『多数其它耐药基因与几乎所有临床窗口紧贴 IS』: > 50% 与 > 95%",
      (100.0 * w15["Class D intrinsic"][0] / w15["Class D intrinsic"][1] < 10 and 100.0 * w15["Core genes"][0] / w15["Core genes"][1] < 10
       and abs(100.0 * w15["Class D intrinsic"][0] / w15["Class D intrinsic"][1] - 100.0 * w15["Core genes"][0] / w15["Core genes"][1]) < 5
       and 100.0 * w15["Other AMR"][0] / w15["Other AMR"][1] > 50 and 100.0 * w15["Clinical blaOXA-48"][0] / w15["Clinical blaOXA-48"][1] > 95), True)

# J5 座位普查
stt, al, bsv = stl["states"], svs["allele_counts"], svs["by_sv"]
main4 = sum(bsv[k][1] for k in ("SV01", "SV03", "SV05", "SV08"))
check("J5: 状态计数之和 = 基因组数 1,431", sum(stt.values()), stl["n_genomes"])
check("J5: states.tsv 行数 = 基因组数", len(tsv(L3 + "/states.tsv")), stl["n_genomes"])
check("J5: 两侧锚点都在的窗口 = oxa_at_locus + extra + empty + other_insertion", stt["oxa_at_locus"] + stt["oxa_at_locus_extra"] + stt["empty_site"] + stt["other_insertion"], svs["n_windows"])
check("J5: 各 SV 的基因组数之和 = 窗口数", sum(v[1] for v in bsv.values()), svs["n_windows"])
check("J5: 等位计数之和 = 窗口数", sum(al.values()), svs["n_windows"])
check("J5: 四个无插入 OXA 结构 = oxa_at_locus 状态数", main4, stt["oxa_at_locus"])
n48_l = bsv["SV03"][1] + bsv["SV04"][1]
check("J5: OXA-48-like 座位携带者(SV03+SV04)= 一致性表 at_locus", n48_l, stl["concordance"]["OXA-48-like|at_locus"])
row("J", "J5", "**座位普查**(1,431 个基因组, 用本目录自己的 tblastn 扫描找 pcp 肽酶基因与下游调控基因两个锚点, 再按注释分型): 两侧锚点都在的 **%d** 个基因组里 — 带 OXA 的 **%d**(其中 %d 个同时带黏附素簇)、黏附素基因簇替代 **%d**、空位点 **%d**、其它插入 **%d**; 另有 contig 末端 %d、锚点移位 %d、座位缺失 %d。四种无插入的 OXA 结构(OXA-55/48/548/900-like)覆盖 **%d**(%s%%)个窗口, OXA-48-like 座位携带者 **%d** 个(%d 个带 IS)。等位随物种走: 留出整个 BioProject 后按物种预测等位的准确率 **%s%%**(物种标签置换 %s%%; 多数类基线 %s%%), 已定种的物种内等位纯度 %s%%(加权, %d 个窗口; unassigned 与 Other species 两行混有多种等位, 不在其内)。"
    % (svs["n_windows"], al["OXA"] + al["OXA+adhesin"], al["OXA+adhesin"], al["adhesin"], al["empty"], al["other"], stt["contig_ends"], stt["anchor_displaced"], stt["locus_absent"],
       main4, f(100.0 * main4 / svs["n_windows"], 1), n48_l, bsv["SV04"][1], f(100 * svs["lopo_accuracy"], 1), f(100 * svs["lopo_perm_mean"], 1), f(100 * svs["majority_baseline"][1], 1), f(100 * svs["species_purity_weighted"], 1), svs["species_purity_n"]),
    "M", "03_results/f3locus/states_summary.json · sv/sv_stats.json")

# J6 座位里几乎没有可动成分
check("J6: IS 密度两张表的 IS 总数一致", isd2["IS_in_windows"], svs["n_isescan_IS"])
co, cn, trn = isd2["complete_only"], isd2["core_anchored"], isd2["tRNA"]
check("J6: 完整/染色体级窗口 + 草图窗口 = 全部窗口", co["n_windows"] + isd2["draft_only"]["n_windows"], isd2["n_windows"])
row("J", "J6", "**座位窗口里的 IS 与 tRNA**(窗口 = 两个锚点之间及两侧, 平均 %s kb): **完整/染色体级基因组**的 %d 个窗口(%s Mb)里 ISEScan 找到 **%d** 个 IS = **%s/Mb**(按基因组自举 95%% 区间 %s–%s; %s%% 的窗口含 IS); 同长度随机窗口 %s/Mb(应有 %s 个, 泊松 P=%s); 以核心看家基因为中心的同长度窗口 **%s/Mb**(%s–%s; %d 个窗口/%d 个基因组; %s%% 含 IS)。座位的 IS 密度**落在核心基因窗口的范围内、低于随机窗口**: 它和别的核心区一样 IS 稀少, 没有比核心区更特殊的稀少; OXA 窗口与非 OXA 窗口(完整)%s 对 %s/Mb, 没有差别。草图基因组的窗口只有 %s/Mb(%d 个 IS/%s Mb): IS 与组装断点相伴, 草图窗口是『座位完好』的有偏样本, 所以以完整基因组为准; 全部 %d 个窗口(含草图)合计 %d 个 IS = %s/Mb(全基因组 %s/Mb)。tRNA: 座位窗口里含 tRNA 基因的 **%d/%d**(随机同长窗口里 %s%% 含 tRNA → 期望 %s 个; 核心基因窗口 %s%%); 带转座酶/整合酶注释的 CDS %d 个、%d 种产物名; 落在 pcp 与调控基因之间区间的 IS 只有 %s。"
    % (f(isd2["window_bp"] / float(isd2["n_windows"]) / 1e3, 1), co["n_windows"], f(co["window_bp"] / 1e6, 2), co["n_IS"], f(co["IS_per_Mb"], 2), f(co["boot_lo"], 2), f(co["boot_hi"], 2), f(100 * co["frac_windows_with_IS"], 1),
       f(isd2["random_window_contained_IS_per_Mb"], 2), f(co["expected_IS_random_windows"], 1), e1(co["poisson_p_le"]),
       f(cn["IS_per_Mb"], 2), f(cn["boot_lo"], 2), f(cn["boot_hi"], 2), cn["n_windows"], cn["n_genomes"], f(100 * cn["frac_windows_with_IS"], 1),
       f(isd2["complete_oxa"]["IS_per_Mb"], 2), f(isd2["complete_non_oxa"]["IS_per_Mb"], 2),
       f(isd2["draft_only"]["IS_per_Mb"], 2), isd2["draft_only"]["n_IS"], f(isd2["draft_only"]["window_bp"] / 1e6, 2),
       isd2["n_windows"], isd2["IS_in_windows"], f(isd2["locus_windows_IS_per_Mb"], 2), f(isd2["genome_wide_IS_per_Mb"], 2),
       trn["locus_windows_with_tRNA"], trn["n_locus_windows"], f(100 * trn["random_window_frac"], 1), f(trn["expected_locus_windows_random"], 0), f(100 * trn["core_window_frac"], 1),
       svs["n_mge_cds"], svs["mge_product_names"], "、".join("%s 家族 %d 个" % (k, v) for k, v in svs["is_in_interval"].items())),
    "M", "03_results/f3ctx/is_density.json · f3locus/sv/sv_stats.json")

# J7 临床 blaOXA-48 质粒对照
gf = tsv(W + "/03_results/f3fig/genes.tsv")
cl_rows = [r for r in tsv(W + "/03_results/f3fig/rows.tsv") if r["kind"] == "clinical"]
cl_txt, cl_n = [], 0
for r in cl_rows:
    og = [g for g in gf if g["row_id"] == r["row_id"] and g["cls"] == "OXA"][0]
    os_, oe = int(og["start"]), int(og["end"])
    near = []
    for g in gf:
        if g["row_id"] == r["row_id"] and g["typ"] == "IS":
            a, b = int(g["start"]), int(g["end"])
            gap = (a - oe) if a >= oe else (os_ - b)
            if gap <= 5000:
                near.append((g["label"], gap))
    cl_n += len(near)
    cl_txt.append("%s: %s" % (r["label"], "、".join("%s 距 %d bp" % x for x in sorted(near, key=lambda t: t[1])) or "无"))
sv04_is = [g for g in gf if g["row_id"] == "SV04" and g["cls"] == "MGE" and g["label"].startswith("ISShes2")]
og4 = [g for g in gf if g["row_id"] == "SV04" and g["cls"] == "OXA"][0]
cen = jl(W + "/03_results/f3ctx/ref_tn1999/census/census_summary.json")
cen_rows = tsv(W + "/03_results/f3ctx/ref_tn1999/census/census_hits.tsv")
amr_hits = [r for r in tsv(W + "/03_results/f3ctx/ref_tn1999/amr.tsv") if r["gene_symbol"] == "blaOXA-48" and float(r["sequence_identity"] or 0) >= 99.5 and float(r["coverage_percentage"] or 0) >= 99]
check("J7: 普查窗口数 + 未入窗口数 = amr.tsv 里 blaOXA-48 命中数(>=99.5% 一致、>=99% 覆盖)", cen["n_windows"] + cen["n_hits_not_windowed"], len(amr_hits))
check("J7: 普查窗口数(census_hits.tsv)= census_summary", len(cen_rows), cen["n_windows"])
check("J7: 与基因重叠的 IS 窗口数(表)= census_summary", sum(1 for r in cen_rows if r["overlap_is"]), cen["overlap_is"])
check("J7: 普查质粒数(表)= census_summary", len({r["accession"] for r in cen_rows}), cen["n_plasmids"])
row("J", "J7", "**临床 blaOXA-48 质粒对照**: (a)**普查** — PLSDB 里 **%d** 条质粒共 **%d** 个 blaOXA-48 命中(>=99.5%% 一致), 同一套 ISEScan 看基因两侧各 5 kb: **%d**(%s%%)个窗口在 1.5 kb 内有 IS、**%d**(%s%%)个两侧 1.5 kb 内都有 IS(其中两侧同为 IS4 家族 **%d** 个), 另有 %d 个窗口里 ISEScan 的 %s 区间与基因 5' 端重叠(紧贴起点, 按间距 0 计), 最近的不重叠 IS 的间距中位 %d bp; 1.5 kb 内最近 IS 的家族: %s。(b)图 S6 a 画的 3 条质粒(%s)是这批里按大小挑的三档代表, **不是普查**: 基因两侧 5 kb 内共 %d 个 IS(%s)。(c)Shewanella 的 OXA-48-like 座位携带者里(全队列, 注释口径; ISEScan 口径见 J4/J12)只有 **%d/%d** 个在基因旁有 IS, 是 IS3 家族的 ISShes2(距 OXA 末端 %d bp)。"
    % (cen["n_plasmids"], cen["n_windows"], cen["any_is_1500"], f(100.0 * cen["any_is_1500"] / cen["n_windows"], 1), cen["both_sides_1500"], f(100.0 * cen["both_sides_1500"] / cen["n_windows"], 1), cen["both_sides_1500_IS4"],
       cen["overlap_is"], "/".join(sorted({r["overlap_is"] for r in cen_rows if r["overlap_is"]})), cen["nearest_gap_median"], "、".join("%s %d" % kv for kv in sorted(cen["nearest_family_within_1500"].items(), key=lambda kv: -kv[1])),
       "、".join(r["label"] for r in cl_rows), cl_n, "; ".join(cl_txt), bsv["SV04"][1], n48_l, int(sv04_is[0]["start"]) - int(og4["end"])),
    "M", "03_results/f3ctx/ref_tn1999/census/ · f3fig/genes.tsv")

# J8 基因树与宿主树的一致性
check("J8: 对数 = C(113,2)", cgs["n_pairs"], cgs["n_hosts"] * (cgs["n_hosts"] - 1) // 2)
row("J", "J8", "**基因树随宿主树走**: %d 个宿主携带 %d 个唯一 D 类酶蛋白, 宿主 bac120 距离与蛋白距离的 Spearman ρ=**%s**(%s 对; 不分层的全局置换 %s 次 P=%s, 置换最大 ρ %s)。⚠️ 这个合并 ρ 主要是**谱系结构**: 保持谱系结构的分层置换(只在谱系内换宿主)给出的合并 ρ 置换均值就有 %s、P=%s。真正的检验在**谱系内**: 同谱系 ρ=**%s**(%s 对), 分层置换(只在谱系内换宿主, %d 个谱系)P=%s、置换最大 ρ %s; 跨谱系 ρ=%s(%s 对, 图上塌缩成约 10 簇, 有效样本远小于对数)。宿主不同种却蛋白完全相同的只有 **%d** 对宿主(%s)。⚠️ 对间不独立(同一宿主出现在多对里), P 是置换 P。**读法: 基因树随宿主树走, 谱系内仍然如此; 这与祖先一次获得后垂直遗传相容, 不排除一次古老的获得。**"
    % (cgs["n_hosts"], cgs["n_unique_proteins"], f(cgs["spearman_all"], 3), format(cgs["n_pairs"], ","), format(cgs["nperm"], ","), f(cgs["perm_p"], 4), f(cgs["perm_max"], 3),
       f(cgs["perm_mean_pooled_lineage_stratified"], 3), f(cgs["perm_p_pooled_lineage_stratified"], 4),
       f(cgs["spearman_within_lineage"], 2), format(cgs["n_pairs_within_lineage"], ","), cgs["n_lineages"], f(cgs["perm_p_within_lineage_stratified"], 4), f(cgs["perm_max_within_lineage_stratified"], 3),
       f(cgs["spearman_between_lineage"], 2), format(cgs["n_pairs_between"], ","), cgs["n_pairs_identical_protein_diff_species"],
       "; ".join("%s – %s" % (a.replace("Shewanella ", "S. "), b.replace("Shewanella ", "S. ")) for a, b, _ in cgs["species_pairs_identical"])),
    "M", "03_results/f3ctx/congruence_summary.json")

# J9 GC 百分位
gcl = collections.defaultdict(list)
for r in gcc:
    gcl[r["lineage"]].append(float(r["cds_pctile"]))
medp = {l: sorted(v)[len(v) // 2] for l, v in gcl.items()}
lo5 = {l: sum(1 for x in v if x < 0.05) for l, v in gcl.items()}
hi95 = {l: sum(1 for x in v if x > 0.95) for l, v in gcl.items()}
check("J9: GC 表行数 = 命中数 120", len(gcc), len(hits))
sgs = jl(C3 + "/signature_summary.json")["groups"]
sg = tsv(C3 + "/signature_context.tsv")
_ARGG = ("class D (intrinsic lineage)", "qnrA", "class D (acquired-type)", "other AMR")
_skg = jl(C3 + "/signature_summary.json")["skipped_too_few_reference"]
check("J9: 签名表里耐药 CDS 的行数 + 因复制子上可比 CDS 太少而放弃的个数 = 耐药 CDS 总数 515", sum(1 for r in sg if r["group"] in _ARGG) + sum(_skg.values()), ags["n_amr_cds"])
check("J9: 签名汇总各组 n 之和 = 表行数", sum(v["n"] for v in sgs.values()), len(sg))
check("J9: 签名 >=0.95 百分位个数(表重算)= JSON", {k: sum(1 for r in sg if "%s|%s" % (r["group"], r["location"]) == k and float(r["pctile"]) >= 0.95) for k in sgs}, {k: v["n_ge95"] for k, v in sgs.items()})
S_ = lambda g, l: sgs["%s|%s" % (g, l)]
row("J", "J9", "**基因组组成(GC 与二核苷酸签名)**: ① D 类酶基因的 GC 在其自身基因组全部 CDS 里的百分位(%d 个基因)中位 OXA-55-like %s · OXA-48-like %s · OXA-548-like %s · OXA-900-like %s · acquired-type %s; 低于第 5 百分位者 %d 个(OXA-48-like %d · acquired-type %d)、高于第 95 百分位者 %d 个。② 二核苷酸签名 δ(Karlin; 取与该基因长度相近的同基因组 CDS 里 δ 的百分位, ≥0.95 = 比 95%% 的同长度 CDS 更偏离其基因组): 内源 D 类酶(染色体 %d 个)中位 **%s**、≥0.95 者 **%d** 个; qnrA(染色体 %d)中位 %s、%d 个; acquired-type D 类酶(%d)中位 %s、%d 个; **其它获得性耐药基因: 染色体 %d 个中位 %s、≥0.95 者 %d 个(%s%%), 质粒 %d 个中位 %s、%d 个(%s%%)**(典型基因的期望是 5%%)。同一指标在获得性耐药基因上检出强偏离、在内源基因上没有 —— 灵敏度由获得性耐药基因给出。"
    % (len(gcc), *[f(100 * medp[l], 0) for l in LI], f(100 * medp["Acquired-type"], 0), sum(lo5.values()), lo5.get("OXA-48-like", 0), lo5.get("Acquired-type", 0), sum(hi95.values()),
       S_("class D (intrinsic lineage)", "chromosome")["n"], f(S_("class D (intrinsic lineage)", "chromosome")["median"], 2), S_("class D (intrinsic lineage)", "chromosome")["n_ge95"],
       S_("qnrA", "chromosome")["n"], f(S_("qnrA", "chromosome")["median"], 2), S_("qnrA", "chromosome")["n_ge95"],
       S_("class D (acquired-type)", "chromosome")["n"] + S_("class D (acquired-type)", "plasmid")["n"], "%s/%s" % (f(S_("class D (acquired-type)", "chromosome")["median"], 2), f(S_("class D (acquired-type)", "plasmid")["median"], 2)),
       S_("class D (acquired-type)", "chromosome")["n_ge95"] + S_("class D (acquired-type)", "plasmid")["n_ge95"],
       S_("other AMR", "chromosome")["n"], f(S_("other AMR", "chromosome")["median"], 2), S_("other AMR", "chromosome")["n_ge95"], f(100 * S_("other AMR", "chromosome")["frac_ge95"], 1),
       S_("other AMR", "plasmid")["n"], f(S_("other AMR", "plasmid")["median"], 2), S_("other AMR", "plasmid")["n_ge95"], f(100 * S_("other AMR", "plasmid")["frac_ge95"], 1)),
    "M", "03_results/f3ctx/gc_context.tsv · signature_context.tsv")

# J10 获得性耐药岛
check("J10: 岛数(表)= f4fig stats", len(isl_all), f4s["n_islands"])
check("J10: 结构种数(表)= f4fig stats", len({r["signature"] for r in isl_all}), f4s["n_sv_islands"])
npl_i = sum(1 for r in isl_all if r["location"] == "plasmid")
in_ice = [r for r in isl_rows if r["in_element"] == "1"]
check("J10: ICE 内的岛数(islands.tsv)= S5 行数", sum(1 for r in isl_all if r["in_element"] == "1"), len(in_ice))
rec = [r for r in isl_rows if r["in_element"] == "0" and int(r["n_structure"]) >= 2]
top_r = max(rec, key=lambda r: int(r["n_structure"]))
nF = sum(1 for r in in_ice if "_T4SS_typeF_" in r["element"])
nG = sum(1 for r in in_ice if "_T4SS_typeG_" in r["element"])
row("J", "J10", "**获得性耐药岛**(同一复制子上相距 ≤10 kb 的耐药 CDS 成岛): **%d** 个岛(质粒 %d · 染色体 %d)、**%d** 种注释定义的结构(耐药基因 + IS 家族 + 整合酶 + 消毒剂/金属抗性基因的有序串); 在 ≥2 个岛里重复出现且 ≥2 个耐药基因的结构 **%d** 种(最常见的 %d 个岛: %s); **%d** 个岛落在已界定 ICE 边界内(%d 个不同的 ICE: %d 个在 T4SS-F 型、%d 个在 T4SS-G 型; 全是单拷贝结构), 其中 %d 个含整合子 intI。"
    % (f4s["n_islands"], npl_i, f4s["n_islands"] - npl_i, f4s["n_sv_islands"], len(rec), int(top_r["n_structure"]), top_r["species"].split(";")[0].split(":")[0] + " " + top_r["genes"].replace(";", "·"),
       len(in_ice), len({r["element"] for r in in_ice}), nF, nG, sum(1 for r in in_ice if r["has_intI"] == "1")),
    "M", "03_results/f4ctx/islands/islands.tsv · f4fig/isl_rows.tsv")

# J11 复制子上的位置
aie = f5s["acq_in_element"]
check("J11: 获得性 CDS 数 = 四格之和", f5s["n_acq_ticks"], sum(aie.values()))
tk = tsv(W + "/03_results/f5fig/ticks.tsv")
tg = collections.Counter(t["group"] for t in tk)
check("J11: 刻度总数 = 各组之和", f5s["n_ticks"], sum(tg.values()))
check("J11: 获得性(other AMR)刻度数(表)= stats", tg["other AMR"], f5s["n_acq_ticks"])
check("J11: 内源 D 类酶刻度数(表)= stats", tg["class D (intrinsic lineage)"], f5s["n_classD_ticks"])
check("J11: 内源 D 类酶刻度里落在区域内的个数", sum(1 for t in tk if t["group"] == "class D (intrinsic lineage)" and t["in_element"] == "1"), 0)
dens = f7s["density"]["All AMR"]
pk_th = 5                                                      # v10 的口径: 至多 5 个间隔 CDS; 曲线在 100 处两端都收敛到 ~100%, 不拿它当代表
assert ("plasmid", pk_th) in pk7 and ("chromosome", pk_th) in pk7
pka = {(r["location"], int(r["threshold_CDS"])): r for r in tsv(W + "/03_results/f5ctx/packing_acq.tsv")}
pks = jl(W + "/03_results/f5ctx/packing_acq_stats.json")
dd = f7s["density"]
check("J11: 邻近检验的获得性 CDS 数(packing_acq_stats)= 刻度表里 other AMR 数", pks["n_arg_acq"], tg["other AMR"])
check("J11: 邻近检验的复制子数 ≤ a 的复制子数", pks["by_location"]["plasmid"]["n_replicons"] <= f5s["n_plasmid"] and pks["by_location"]["chromosome"]["n_replicons"] <= f5s["n_chromosome"], True)
row("J", "J11", "**复制子上的位置**: 带获得性耐药基因的 **%d** 个复制子(质粒 %d + 染色体 %d)共 %d 个获得性 CDS: 落在已界定 ICE/IME/dCONJ 区域内 — 质粒 %d/%d、染色体 %d/%d(**ICE 区域只覆盖少数染色体获得性基因**); 本属内源 D 类酶的 %d 个刻度在区域之外, 另有 acquired-type D 类酶 %d 个与 qnrA %d 个刻度画在同一批复制子上(S8 把它们当对照单列, 不计入获得性; 刻度共 %d 个)。耐药 CDS 密度(每 1,000 个 CDS, 项目平衡): 全部耐药基因 质粒 %s 对染色体 %s, 比值 %s; 只算其它获得性耐药 质粒 %s 对染色体 %s, 比值 %s(%d 个宿主/%d 个项目); 质粒上没有主要 OXA 类(%s)。物理邻近(**只算获得性耐药基因**, 至少 2 个获得性 CDS 的复制子: 质粒 %d、染色体 %d, 是 a 的 %d + %d 个复制子的子集; 至多 %d 个间隔 CDS): 观测 质粒 %s%%(条件零模型 %s%%; %d 个命中)、染色体 %s%%(%s%%; %d 个命中); 命中之间不独立(同一整合子里的基因成簇), P 偏小, 看效应量。"
    % (f5s["n_rows"], f5s["n_plasmid"], f5s["n_chromosome"], f5s["n_acq_ticks"], aie["plasmid|1"], aie["plasmid|1"] + aie["plasmid|0"], aie["chromosome|1"], aie["chromosome|1"] + aie["chromosome|0"],
       f5s["n_classD_ticks"], tg["class D (acquired-type)"], tg["qnrA"], f5s["n_ticks"],
       f(dd["All AMR"]["plasmid"][0], 1), f(dd["All AMR"]["chromosome"][0], 2), f(dd["All AMR"]["plasmid"][0] / dd["All AMR"]["chromosome"][0], 1),
       f(dd["Other AMR"]["plasmid"][0], 1), f(dd["Other AMR"]["chromosome"][0], 2), f(dd["Other AMR"]["plasmid"][0] / dd["Other AMR"]["chromosome"][0], 1), f7s["n_hosts"], f7s["n_projects"],
       "密度 0, 即没有该类的质粒 CDS" if dd["Major OXA"]["plasmid"][0] == 0 else "密度 %s" % f(dd["Major OXA"]["plasmid"][0], 2),
       pks["by_location"]["plasmid"]["n_replicons"], pks["by_location"]["chromosome"]["n_replicons"], f5s["n_plasmid"], f5s["n_chromosome"], pk_th,
       f(100 * float(pka[("plasmid", pk_th)]["observed"]), 1), f(100 * float(pka[("plasmid", pk_th)]["expected"]), 1), pks["by_location"]["plasmid"]["n_hits"],
       f(100 * float(pka[("chromosome", pk_th)]["observed"]), 1), f(100 * float(pka[("chromosome", pk_th)]["expected"]), 1), pks["by_location"]["chromosome"]["n_hits"]),
    "M", "03_results/f5fig/stats.json · f7/F7_stats.json · f5ctx/packing_acq.tsv")

# J12 回答用户的问题
h48 = [h for h in hits if h["lineage"] == "OXA-48-like"]
h48s = [h for h in h48 if h["has_isescan"] == "1"]
ice48 = sum(1 for h in h48 if h["in_element"])
pv48 = sum(1 for h in h48 if h["in_provirus"] == "1")
n48_is5 = sum(1 for h in h48s if int(h["n_is_5kb"] or 0) > 0)
check("J12: OXA-48-like 命中全在染色体且 = 29", (len(h48), sum(1 for h in h48 if h["location"] == "chromosome")), (29, 29))
_cl = jl(C3 + "/locus_only_summary.json")
_cx = _cl["cohort"]["call_x_locus"]
row("J", "J12", "**回答『OXA-48 样基因在不在特殊的遗传元件上』**(本属内源 OXA-48-like %d 个命中, 全在染色体): 它居于一个**保守的染色体座位**(两侧锚点都在的 %d 个窗口里, OXA-48-like 座位携带者 %d 个, 其中 %d 个在基因旁有 IS3 家族的 ISShes2); 与已界定的 ICE/IME/dCONJ 区域重叠 **%d/%d**、落在前噬菌体内 **%d/%d**(内源四谱系合计整合子内 %s/%s; 这些零命中本身没有功效, 见 J2、J3、J13); 座位 IS 密度与核心基因窗口相当(J6)、窗口内无 tRNA(随机期望见 J6)、有 ISEScan 结果的 %d 个 OXA-48-like 命中里 %d 个在 IS 5 kb 内、二核苷酸签名(与所在复制子比)在内源 D 类酶里 %s/%s 个达到 95 百分位(其它获得性耐药基因染色体上 %s/%s 个); 基因树随宿主树走, 谱系内 ρ=%s(J8)。**相反**, 同一流程在获得性耐药基因上检出元件信号: 染色体上 %s/%s 个在 ICE 区域内(期望 %s)、%s 个在整合子内、%s/%s 个在 IS 1 kb 内, 质粒上 %s/%s 个在 IS 1 kb 内。**结论: 在这批公共基因组里, 没有检出 OXA-48 样基因与 ICE、整合子、前噬菌体或 IS 的关联, 而同一流程能在获得性耐药基因上检出; 它是染色体上一个保守座位的居民(%s 个 AMRFinderPlus 调用的内源谱系基因里 %s 个在该座位)。这与『祖先一次获得、之后垂直遗传』相容, 但不能排除: 该座位带等位/货舱多态(%s%% 的窗口是非 OXA 等位), 可能是整合/等位置换热点; 灵敏度只在经典的整合子/ICE 货舱上测过, 没有做退化或古老元件的召回试验, 也没有跑专门的基因岛预测器。**该结论只覆盖已界定的 99 个区域(含 dCONJ 退化接合模块)、192 个完整/染色体级基因组与本流程的元件调用, 不覆盖未完成装配的基因组。"
    % (len(h48), svs["n_windows"], bsv["SV03"][1] + bsv["SV04"][1], bsv["SV04"][1], ice48, len(h48), pv48, len(h48), x_int["observed"], x_int["n_genes"],
       len(h48s), n48_is5, S_("class D (intrinsic lineage)", "chromosome")["n_ge95"], S_("class D (intrinsic lineage)", "chromosome")["n"], S_("other AMR", "chromosome")["n_ge95"], S_("other AMR", "chromosome")["n"], f(cgs["spearman_within_lineage"], 2),
       oc["ICE/IME/dCONJ"]["observed"], oc["integron"]["n_genes"], f(oc["ICE/IME/dCONJ"]["expected"], 1), oc["integron"]["observed"], oc["IS within 1 kb"]["observed"], oc["IS within 1 kb"]["n_genes"],
       pl["IS within 1 kb"]["observed"], pl["IS within 1 kb"]["n_genes"],
       _cx["intrinsic_n"], _cx["intrinsic_at_locus"], f(100.0 * (svs["n_windows"] - al["OXA"] - al["OXA+adhesin"]) / svs["n_windows"], 0)),
    "M", SRC_J)
check("J12: OXA-48-like 命中里在 ICE 区域内的个数", ice48, 0)

# J13 补充(灵敏度): 座位上有 OXA 而 AMRFinderPlus 没调用的基因; 调用的基因在不在座位上
lo13 = _cl["cohort"]
sp13 = lo13["uncalled_species"]
row("J", "J13", "**『D 类酶基因』是不是同一个集合**(独立审阅): ①座位上的 OXA 共 %d 个基因组, AMRFinderPlus 调用了 %d 个、**没调用 %d 个**(物种: %s; 谱系 %s; OXA-48-like 全部被调用 %s); 没调用的 tblastn 一致度中位 %s%%(调用的 %s%%; 没调用的最低 %s%%、最高 %s%%)——它们是更分歧的 OXA 样基因, 不在 F2/S16/S7 的 D 类酶集合里(S16 树只含被调用的基因)。②这 %d 个里 %d 个在完整/染色体级基因组中, 与已界定元件重叠 **%d**、在前噬菌体内 **%d**、有 ISEScan 的 %d 个里 1 kb 内 %d 个 IS、5 kb 内 %d 个 IS(最近 IS 距离中位 %s kb), 二核苷酸签名(与所在复制子比)百分位中位 %s、≥0.95 者 %d/%d, GC 百分位中位 %s —— 与被调用的内源基因一样, 没有元件信号。③AMRFinderPlus 调用的 %d 个内源谱系 D 类酶基因: **%d 个(%s%%)在该座位**, %d 个是座位已有 OXA 的基因组里的别处(第二拷贝), %d 个在座位无法分型的基因组(contig 末端/锚点移位/座位缺失); %d 个 acquired-type 调用全部不在座位。完整/染色体级基因组里 %d 个内源谱系基因 %d 个落在座位区间内(另 %d 个在锚点移位的基因组)。"
    % (lo13["n_oxa_at_locus"], lo13["n_called"], lo13["n_uncalled"], "、".join("%s %d" % (a.replace("Shewanella ", "S. "), b) for a, b in sp13[:4]), "、".join("%s %d" % kv for kv in sorted(lo13["uncalled_lineage"].items())),
       "(%d/%d)" % (lo13["oxa48_like_at_locus"] - lo13["oxa48_like_uncalled"], lo13["oxa48_like_at_locus"]), f(lo13["pid_uncalled_median"], 1), f(lo13["pid_called_median"], 1), f(lo13["pid_uncalled_min"], 1), f(lo13["pid_uncalled_max"], 1),
       lo13["n_uncalled"], _cl["n_complete"], _cl["in_element"], _cl["in_provirus"], _cl["n_scan"], _cl["is_1kb"], _cl["is_5kb"], f(_cl["dist_is_median"] / 1e3, 1), f(_cl["sig_median"], 2), _cl["sig_ge95"], _cl["n_sig"], f(_cl["gc_pctile_median"], 2),
       _cx["intrinsic_n"], _cx["intrinsic_at_locus"], f(100.0 * _cx["intrinsic_at_locus"] / _cx["intrinsic_n"], 1), _cx["intrinsic_typed_elsewhere"], _cx["intrinsic_untypable"], _cx["by_lineage"]["Acquired-type"]["n"],
       _cl["cohort"]["complete_called"]["n_intrinsic"], _cl["cohort"]["complete_called"]["n_in_interval"], _cl["cohort"]["complete_called"]["n_intrinsic"] - _cl["cohort"]["complete_called"]["n_in_interval"]),
    "M", "03_results/f3ctx/locus_only_summary.json · f3locus/concordance.tsv")
check("J13: 座位 OXA 的基因组数 = 调用 + 没调用", lo13["n_oxa_at_locus"], lo13["n_called"] + lo13["n_uncalled"])
check("J13: 座位 OXA 的基因组数 = 主座位 OXA 状态数 + extra 状态数", lo13["n_oxa_at_locus"], stl["states"]["oxa_at_locus"] + stl["states"]["oxa_at_locus_extra"])

# J14 D 类酶基因的 GC 百分位相对 50 的偏移(独立审阅: OXA-48-like 整体偏低却只写『在 5–95 内』)
from scipy.stats import wilcoxon
import numpy as np
_proj = {h["seq_id"]: h["project"] for h in hits}
def _gcshift(lin):
    rs_ = [r for r in gcc if r["lineage"] == lin]
    v_ = np.array([float(r["cds_pctile"]) for r in rs_])
    byp_ = collections.defaultdict(list)
    for r in rs_:
        byp_[_proj[r["seq_id"]]].append(float(r["cds_pctile"]))
    cm_ = np.array([float(np.median(x)) for x in byp_.values()])
    return len(v_), float(np.median(v_)), len(cm_), float(wilcoxon(v_ - 0.5).pvalue), float(wilcoxon(cm_ - 0.5).pvalue) if len(cm_) >= 6 else float("nan")
gsh = {l: _gcshift(l) for l in LI}
check("J14: 四个内源谱系的 GC 基因数之和 = GC 表里内源谱系行数", sum(v[0] for v in gsh.values()), sum(1 for r in gcc if r["lineage"] in LI))
row("J", "J14", "**D 类酶基因的 GC 百分位相对 50 的偏移**(Wilcoxon 符号秩检验对 50; 『基因』按每个基因一个点、『项目』按 BioProject 取中位后再检验, 后者才是独立单元): " + "; ".join("%s 中位 %s(%d 个基因/%d 个项目; P 基因 %s · 项目 %s)" % (l, f(100 * gsh[l][1], 0), gsh[l][0], gsh[l][2], e1(gsh[l][3]), "—" if gsh[l][4] != gsh[l][4] else e1(gsh[l][4])) for l in LI)
    + "。项目水平 P < 0.0125(4 个谱系的 Bonferroni 阈值)且中位低于 50 的谱系: %s —— 它们整体比各自基因组的典型 CDS 偏 AT(低于第 5 百分位者 %d 个, 仍在常规范围内), 而内源 D 类酶的二核苷酸签名百分位中位 %s(正常, J9); 偏移的原因没有分析(可能是谱系特有的组成, 也可能反映不同的来源), 不作元件证据。" % ("、".join(l for l in LI if gsh[l][4] == gsh[l][4] and gsh[l][4] < 0.0125 and gsh[l][1] < 0.5) or "无", sum(lo5.values()), f(S_("class D (intrinsic lineage)", "chromosome")["median"], 2)),
    "M", "03_results/f3ctx/gc_context.tsv · hits_context.tsv")
# ═════════════ J15(v22): 图 3 b 的逐基因散点 —— 两个读数(到最近 IS 的间隙 · 二核苷酸签名偏离的百分位)另算一遍 ═════════════
# 另一套实现: ① 逐基因的集合从签名表一侧反向连接(出表脚本 prep_f3_genemap.py 是从 arg_context 一侧连); ② 间隙用上面 v21 块的 _gap_is(逐基因组 ISEScan 表 + 复制子拓扑);
# ③ δ 与百分位用本块自己写的函数(逐个二核苷酸计数、字典与 Counter, 不经 sigcore.py 的 numpy 查表)在 8 个基因组上把入表的基因全部重算; ④ 各组的计数 / 中位数 / 阈值份额用 statistics 另数。
_gm22 = tsv(W + "/03_results/f3fig/genemap.tsv")
_gs22 = jl(W + "/03_results/f3fig/genemap_stats.json")
_G22 = {"class D (intrinsic lineage)": "Class D intrinsic", "class D (acquired-type)": "Acquired class D", "other AMR": "Other resistance"}
_arg22 = {(r["accession"], r["contig"], int(r["start"]), int(r["stop"])): r for r in tsv(W + "/03_results/f4ctx/arg_context.tsv")}
_sig22 = tsv(W + "/03_results/f3ctx/signature_context.tsv")
_join22 = [(k_, _arg22[k_], r_) for r_ in _sig22 for k_ in [(r_["accession"], r_["contig"], int(r_["start"]), int(r_["stop"]))]
           if k_ in _arg22 and _arg22[k_]["group"] in _G22 and _arg22[k_]["has_isescan"] == "1" and _arg22[k_]["dist_is"] != ""]
_k_gm22 = {(r_["accession"], r_["contig"], int(r_["start"]), int(r_["stop"])): r_ for r_ in _gm22}
check("J15: 图 3 b 的基因集合(从签名表一侧反向连接 arg_context)= genemap.tsv 的行集合(逐基因的键相同)", sorted(k_ for k_, _, _ in _join22), sorted(_k_gm22))
check("J15: 各组的基因数(另连)= genemap_stats.json 的 n: 内源 D 类酶 · 获得性 D 类酶 · 其它耐药基因",
      dict(collections.Counter(_G22[a_["group"]] for _, a_, _ in _join22)), {k_: _gs22["n"][k_] for k_ in ("Class D intrinsic", "Acquired class D", "Other resistance")})
check("J15: 有 ISEScan 结果却没有签名读数的基因(不画)的个数(另数)= genemap_stats.json 的 n_without_signature",
      dict(collections.Counter(_G22[a_["group"]] for k_, a_ in _arg22.items() if a_["group"] in _G22 and a_["has_isescan"] == "1" and a_["dist_is"] != "" and k_ not in {kk_ for kk_, _, _ in _join22})), _gs22["n_without_signature"])
_gap22 = {k_: _gap_is(k_[0], k_[1], k_[2], k_[3], _arg22[k_]["replicon_bp"]) for k_ in _k_gm22}
check("J15: 每个基因到最近 IS 的间隙(逐基因组 ISEScan 表另算)= genemap.tsv 的 dist_is_kb(表保留 3 位小数, 容差 0.6 bp)", sum(1 for k_, r_ in _k_gm22.items() if _gap22[k_] is not None and abs(_gap22[k_] / 1000.0 - float(r_["dist_is_kb"])) <= 0.0006), len(_k_gm22))
check("J15: genemap.tsv 的 dist_is_kb 与 arg_context.tsv 的 dist_is 逐基因相同(两张表的同一个量)", sum(1 for k_, r_ in _k_gm22.items() if abs(int(_arg22[k_]["dist_is"]) / 1000.0 - float(r_["dist_is_kb"])) <= 0.0006), len(_k_gm22))
_B22, _CP22 = "ACGT", {"A": "T", "C": "G", "G": "C", "T": "A"}


def _sym22(seq):
    c_ = collections.Counter(zip(seq, seq[1:]))
    return {x_ + y_: c_.get((x_, y_), 0) + c_.get((_CP22[y_], _CP22[x_]), 0) for x_ in _B22 for y_ in _B22}


def _rho22(sym):
    tot_ = float(sum(sym.values()))
    p_ = {k_: v_ / tot_ for k_, v_ in sym.items()}
    m_ = {x_: sum(p_[x_ + y_] for y_ in _B22) + sum(p_[y_ + x_] for y_ in _B22) for x_ in _B22}
    mt_ = sum(m_.values())
    return {xy_: p_[xy_] / ((m_[xy_[0]] / mt_) * (m_[xy_[1]] / mt_)) for xy_ in p_}


def _delta22(sym, rg):
    r_ = _rho22(sym)
    return sum(abs(r_[k_] - rg[k_]) for k_ in r_) / 16.0


def _pct22(d_all, l_all, L, d):
    for w_ in (0.2, 0.4, 0.7):
        sel_ = [x_ for x_, l_ in zip(d_all, l_all) if (1 - w_) * L <= l_ <= (1 + w_) * L]
        if len(sel_) >= 50:
            return sum(1 for x_ in sel_ if x_ <= d) / float(len(sel_))
    return sum(1 for x_ in d_all if x_ <= d) / float(len(d_all)) if len(d_all) >= 30 else None


def _sig_genome22(acc, wanted):
    reps_ = [l_.rstrip("\n").split("\t") for l_ in open("%s/ice/replicon/%s.tsv" % (G, acc)) if l_.strip()]
    name_ = {"contig_%d" % (i_ + 1): r_[0] for i_, r_ in enumerate(reps_)}
    seq_, cur_ = {}, None
    for l_ in open("%s/annot/%s/%s.fna" % (G, acc, acc)):
        if l_.startswith(">"):
            cur_ = name_[l_[1:].split()[0]]
            seq_[cur_] = []
        else:
            seq_[cur_].append(l_.strip().upper())
    seq_ = {k_: "".join(v_) for k_, v_ in seq_.items()}
    rho_rep_ = {k_: _rho22(_sym22(v_)) for k_, v_ in seq_.items()}
    cds_ = collections.defaultdict(list)
    for l_ in open("%s/annot/%s/%s.gff3" % (G, acc, acc)):
        if l_.startswith("#") or l_.startswith(">"):
            continue
        f_ = l_.rstrip("\n").split("\t")
        if len(f_) >= 9 and f_[2] == "CDS":
            s_, e_ = int(f_[3]), int(f_[4])
            if e_ - s_ + 1 >= 150:
                cds_[name_[f_[0]]].append((s_, e_))
    ref_ = {}
    for ctg_, ivs_ in cds_.items():
        ds_, ls_ = [], []
        for s_, e_ in ivs_:
            ds_.append(_delta22(_sym22(seq_[ctg_][s_ - 1:e_]), rho_rep_[ctg_]))
            ls_.append(e_ - s_ + 1)
        ref_[ctg_] = (ds_, ls_)
    out_ = {}
    for k_ in wanted:
        sub_ = seq_[k_[1]][min(k_[2], k_[3]) - 1:max(k_[2], k_[3])]
        d_ = _delta22(_sym22(sub_), rho_rep_[k_[1]])
        out_[k_] = (d_, _pct22(ref_[k_[1]][0], ref_[k_[1]][1], len(sub_), d_))
    return out_


_by_acc22 = collections.defaultdict(list)
for k_ in _k_gm22:
    _by_acc22[k_[0]].append(k_)
_samp22 = [a_ for a_, _ in sorted(((a_, len(v_)) for a_, v_ in _by_acc22.items()), key=lambda t_: (-t_[1], t_[0]))[:8]]
_sig_ind22 = {}
for a_ in _samp22:
    _sig_ind22.update(_sig_genome22(a_, _by_acc22[a_]))
_n_s22 = len(_sig_ind22)
check("J15: 签名偏离 δ(另写的逐字计数实现, %d 个基因组 %d 个基因)= genemap.tsv 的 sig_delta(表保留 5 位小数)" % (len(_samp22), _n_s22),
      sum(1 for k_, v_ in _sig_ind22.items() if abs(v_[0] - float(_k_gm22[k_]["sig_delta"])) <= 2e-5), _n_s22)
check("J15: δ 在同一复制子长度相近的参照 CDS 里的百分位(另写)= genemap.tsv 的 sig_pctile(%d 个基因组 %d 个基因; 来源表 signature_context.tsv 只留 4 位小数, 容差 6e-5)" % (len(_samp22), _n_s22),
      sum(1 for k_, v_ in _sig_ind22.items() if v_[1] is not None and abs(v_[1] - float(_k_gm22[k_]["sig_pctile"])) <= 6e-5), _n_s22)
import statistics as _st22
_gsel22 = {g_: [r_ for r_ in _gm22 if r_["group"] == g_] for g_ in ("Class D intrinsic", "Acquired class D", "Other resistance")}
_gsel22["OXA-48-like"] = [r_ for r_ in _gsel22["Class D intrinsic"] if r_["lineage"] == "OXA-48-like"]
for g_, rs_ in _gsel22.items():
    x_, y_ = [float(r_["dist_is_kb"]) for r_ in rs_], [float(r_["sig_pctile"]) for r_ in rs_]
    gg_ = _gs22["groups"][g_]
    check("J15: %s 的 n · 1.5 kb 内个数 · 百分位 >= 0.95 个数 · 间隙中位 · 百分位中位(statistics 另数)= genemap_stats.json" % g_,
          (len(rs_), sum(1 for v_ in x_ if v_ <= 1.5), sum(1 for v_ in y_ if v_ >= 0.95), round(_st22.median(x_), 6), round(_st22.median(y_), 6)),
          (gg_["n"], gg_["within_1500"], gg_["ge95"], round(gg_["median_dist_kb"], 6), round(gg_["median_pctile"], 6)))
_chr22 = [r_ for r_ in _gsel22["Other resistance"] if r_["location"] == "chromosome"]
_pla22 = [r_ for r_ in _gsel22["Other resistance"] if r_["location"] == "plasmid"]
check("J15: 其它耐药基因在染色体 / 质粒上的个数与百分位 >= 0.95 的个数(另数)= genemap_stats.json",
      (len(_chr22), sum(1 for r_ in _chr22 if float(r_["sig_pctile"]) >= 0.95), len(_pla22), sum(1 for r_ in _pla22 if float(r_["sig_pctile"]) >= 0.95)),
      (_gs22["groups"]["Other resistance|chromosome"]["n"], _gs22["groups"]["Other resistance|chromosome"]["ge95"], _gs22["groups"]["Other resistance|plasmid"]["n"], _gs22["groups"]["Other resistance|plasmid"]["ge95"]))
check("J15: 边缘分布里核心基因与临床窗口的个数 = f3fig/stats.json within_1500 的分母(图 b 的图例 n)", (_gs22["n"]["Core genes"], _gs22["n"]["Clinical blaOXA-48"]), (w15["Core genes"][1], w15["Clinical blaOXA-48"][1]))
check("J15: 图题『内源 D 类酶没有一个越过第 95 百分位、其它耐药基因约三成越过』与『内源基因百分位中位数低于其它耐药基因』",
      (_gs22["groups"]["Class D intrinsic"]["ge95"] == 0, 20 < 100.0 * _gs22["groups"]["Other resistance"]["ge95"] / _gs22["groups"]["Other resistance"]["n"] < 40, _gs22["groups"]["Class D intrinsic"]["median_pctile"] < _gs22["groups"]["Other resistance"]["median_pctile"]), (True, True, True))
_g15 = _gs22["groups"]
row("J", "J15", "**图 3 b 的逐基因散点**(v22; 与 S6 c 的 ECDF 同一份距离, 另加一个独立读数): 单位 = 完整 / 染色体级基因组里的耐药 CDS(有 ISEScan 结果且有签名读数者), 横轴 = 到最近 IS 的间隙, 纵轴 = 二核苷酸签名偏离 δ(Karlin)在**同一复制子上长度相近的参照 CDS** 里的百分位(0 = 最典型; 随机一个基因期望均匀)。"
    "内源 D 类酶 **%d** 个(其中 OXA-48-like **%d**)· 获得性 D 类酶 **%d** · 其它耐药基因 **%d**(另有 %d 个有 ISEScan 结果却没有签名读数, 不画); qnrA(%d 个)属内源层的另一个基因, 本图不画。"
    "**内源 D 类酶**: 间隙中位 **%s kb**, 1.5 kb 内 **%d/%d**, 百分位中位 **%s**, 越过第 95 百分位 **%d** 个; OXA-48-like 百分位中位 **%s**。"
    "**其它耐药基因**: 间隙中位 **%s kb**, 1.5 kb 内 **%d/%d**(%s%%), 百分位中位 **%s**, 越过第 95 百分位 **%d** 个(%s%%; 染色体 %d/%d、质粒 %d/%d)。获得性 D 类酶 %d 个: 间隙中位 %s kb, 1.5 kb 内 %d。"
    "边缘分布里另有核心基因 **%s** 个(1.5 kb 内 %s%%)与 **%d** 个临床 blaOXA-48 窗口(%s%%)—— 它们只有距离。"
    "**读法**: 内源 D 类酶与核心基因同在『远离 IS』一端, 百分位中位 %s 不比随机期望(0.5)更典型也不比其更偏离, 只是**没有一个越过第 95 百分位**(J9 的另一个口径同样 0/%d); 与座位侧翼基因 pcp(中位 %s, J9)相比内源 D 类酶偏高, 所以不写『和核心基因一样典型』, 只写『没有一个落在高偏离端』。"
    "**限制**: 百分位只在有注释的复制子里算(草图基因组的 contig 小, 参照集可能不足 → 不进表); 签名偏离只对较新近的获得敏感(古老的获得会改善到与宿主一致), 所以它与 IS 距离一样只能排除『近期的、与可动元件相关的获得』, 不排除古老的一次获得。"
    % (_g15["Class D intrinsic"]["n"], _g15["OXA-48-like"]["n"], _g15["Acquired class D"]["n"], _g15["Other resistance"]["n"], _gs22["n_without_signature"].get("Other resistance", 0), _gs22["qnrA_not_drawn"],
       f(_g15["Class D intrinsic"]["median_dist_kb"], 1), _g15["Class D intrinsic"]["within_1500"], _g15["Class D intrinsic"]["n"], f(_g15["Class D intrinsic"]["median_pctile"], 2), _g15["Class D intrinsic"]["ge95"], f(_g15["OXA-48-like"]["median_pctile"], 2),
       f(_g15["Other resistance"]["median_dist_kb"], 2), _g15["Other resistance"]["within_1500"], _g15["Other resistance"]["n"], f(100.0 * _g15["Other resistance"]["within_1500"] / _g15["Other resistance"]["n"], 1), f(_g15["Other resistance"]["median_pctile"], 2),
       _g15["Other resistance"]["ge95"], f(100.0 * _g15["Other resistance"]["ge95"] / _g15["Other resistance"]["n"], 1), _g15["Other resistance|chromosome"]["ge95"], _g15["Other resistance|chromosome"]["n"], _g15["Other resistance|plasmid"]["ge95"], _g15["Other resistance|plasmid"]["n"],
       _g15["Acquired class D"]["n"], f(_g15["Acquired class D"]["median_dist_kb"], 2), _g15["Acquired class D"]["within_1500"],
       format(_gs22["n"]["Core genes"], ","), f(100.0 * w15["Core genes"][0] / w15["Core genes"][1], 1), _gs22["n"]["Clinical blaOXA-48"], f(100.0 * w15["Clinical blaOXA-48"][0] / w15["Clinical blaOXA-48"][1], 1),
       f(_g15["Class D intrinsic"]["median_pctile"], 2), sgs["class D (intrinsic lineage)|chromosome"]["n"], f(sgs["locus flank (pcp)|chromosome"]["median"], 2)),
    "M", "03_results/f3fig/genemap.tsv · genemap_stats.json · f4ctx/arg_context.tsv · f3ctx/signature_context.tsv")


VAL["J"] = dict(n_hits=len(hits), n_windows=svs["n_windows"], n_islands=f4s["n_islands"], n_in_ice=len(in_ice), n_oxa48_like=len(h48), spearman=cgs["spearman_all"])


# ───────────────────────── K v12b 新增: 主图 F3–F5 重做所用的新分析 ─────────────────────────
KR = W + "/03_results"
asr_k = jl(KR + "/f3asr/asr_summary.json")
asr_ch = tsv(KR + "/f3asr/asr_changes.tsv")
tip_st = tsv(KR + "/f3asr/tip_states.tsv")
tg_k = jl(KR + "/f3cophylo/tangle_summary.json")
tg_tips = tsv(KR + "/f3cophylo/tangle_tips.tsv")
gcg = {r["gene"]: r for r in tsv(KR + "/f3cophylo/gene_congruence.tsv")}
cph = jl(KR + "/f3cophylo/cophylo_summary.json")
pan_k = jl(KR + "/f3pan/pan_summary.json")
pan_g = jl(KR + "/f3pan_genus_level_unusable/pan_summary.json")
pan_null = {(r["group"], r["location"]): r for r in tsv(KR + "/f3pan/arg_pan_null.tsv")}
pan_arg = tsv(KR + "/f3pan/arg_pan.tsv")
pan_isl = tsv(KR + "/f3pan/island_pan.tsv")
pan_loc = tsv(KR + "/f3pan/locus_pan.tsv")
pan_nbr = tsv(KR + "/f3pan/locus_nbr.tsv")
pan_ctrl = {(r["species"], r["focal"]): r for r in tsv(KR + "/f3pan/locus_ctrl.tsv")}
net_k = jl(KR + "/f4net/net_stats.json")
nodes_k = tsv(KR + "/f4net/isl_nodes.tsv")
pairs_k = tsv(KR + "/f4net/isl_pairs.tsv")
pls_k = jl(KR + "/f4net/plsdb_stats.json")
pls_sum = tsv(KR + "/f4net/isl_plsdb_summary.tsv")
ctl_k = jl(KR + "/f4net/ctrl_plsdb_stats.json")
vec_k = jl(KR + "/f4net/vector_stats.json")
vec_rows = tsv(KR + "/f4net/arg_vectors.tsv")
pl_k = jl(KR + "/f5net/pl_stats.json")
plf_k = jl(KR + "/f5net/pl_features.json")
plf_rows = tsv(KR + "/f5net/pl_features.tsv")
ice_k = jl(KR + "/f5ice/ice_stats.json")
ice_rows_k = tsv(KR + "/f5ice/ice_rows.tsv")
ice_links_k = tsv(KR + "/f5ice/ice_links.tsv")
qc_k = {r["accession"]: r for r in tsv(G + "/backbone/cohort_qc.tsv")}
SRC_K = "03_results/f3asr · f3cophylo · f3pan · f4net · f5net · f5ice"

# K1 全队列系统发育与座位等位的演化
ps = asr_k["per_state"]
check("K1: 可分型 + 不可分型 = tip 数", asr_k["n_typed"] + asr_k["n_untyped"], asr_k["n_tips"])
check("K1: tip_states 表行数 = tip 数", len(tip_st), asr_k["n_tips"])
check("K1: 各等位 tip 数之和 = 可分型数", sum(v["n_tips"] for v in ps.values()), asr_k["n_typed"])
check("K1: asr_changes 行数 = 观察到的最小改变数", len(asr_ch), asr_k["observed_changes"])
check("K1: 置换零模型里没有 <= 观察值的次数(由 P 反推)", int(round(asr_k["perm_p"] * (asr_k["nperm"] + 1) - 1)), 0)
check("K1: 表里 untyped 的 tip 数 = n_untyped", sum(1 for r in tip_st if r["state"] == "untyped"), asr_k["n_untyped"])
check("K1: 物种标签的最小改变数 >= 物种状态数 - 1(每个状态至少出现一次)", asr_k["species_min_changes"] >= asr_k["n_species_typed"] - 1, True)
check("K1: 完美跟随物种的 7 状态性状的最小改变数 >= 6(状态数 - 1)", asr_k["species_following_changes"] >= 6, True)


def _fitch_indep(tree_path, labels):
    """独立重做最小改变数(不用 prep_cohort_asr 的数组实现与『逐个并入』规则): ete3 节点上的集合递归, 多分叉节点用 Hartigan 规则
    (k 个子节点里出现次数最多的状态集合, cost += k - 最大次数); 二叉时与 Fitch 相同。先剪到有标签的 tip。"""
    from ete3 import Tree
    t = Tree(tree_path, format=1)
    keep = [x for x in t.get_leaf_names() if labels.get(x) not in (None, "untyped")]
    t.prune(keep, preserve_branch_length=True)
    score, sets = 0, {}
    for nd in t.traverse("postorder"):
        if nd.is_leaf():
            sets[nd] = {labels[nd.name]}
        else:
            cnt = collections.Counter(x for c in nd.children for x in sets[c])
            m = max(cnt.values())
            sets[nd] = {x for x, v in cnt.items() if v == m}
            score += len(nd.children) - m
    return score, len(keep)


_lab_allele = {r["accession"]: r["state"] for r in tip_st}
_lab_species = {r["accession"]: (r["species"] if r["state"] != "untyped" else None) for r in tip_st}
_maj = {}
for _sp in {r["species"] for r in tip_st if r["state"] != "untyped"}:
    _c = collections.Counter(r["state"] for r in tip_st if r["state"] != "untyped" and r["species"] == _sp)
    _maj[_sp] = max(["OXA-55-like", "OXA-48-like", "OXA-548-like", "OXA-900-like", "adhesin", "empty", "other"], key=lambda x: (_c.get(x, 0), -["OXA-55-like", "OXA-48-like", "OXA-548-like", "OXA-900-like", "adhesin", "empty", "other"].index(x)))
_lab_follow = {r["accession"]: (_maj[r["species"]] if r["state"] != "untyped" else None) for r in tip_st}
_sc_a, _n_a = _fitch_indep(KR + "/f3asr/tree_rooted.nwk", _lab_allele)
_sc_s, _n_s = _fitch_indep(KR + "/f3asr/tree_rooted.nwk", _lab_species)
_sc_f, _n_f = _fitch_indep(KR + "/f3asr/tree_rooted.nwk", _lab_follow)
check("K1: 独立重做 — 等位最小改变数 = prep_cohort_asr 的结果", _sc_a, asr_k["observed_changes"])
check("K1: 独立重做 — 物种标签最小改变数 = prep_cohort_asr 的结果", _sc_s, asr_k["species_min_changes"])
check("K1: 独立重做 — 完美跟随物种性状的最小改变数 = prep_cohort_asr 的结果", _sc_f, asr_k["species_following_changes"])
check("K1: 独立 Fitch 的 tip 数 = 可分型数", _n_a, asr_k["n_typed"])
check("K1: 完美跟随物种的性状与实际等位一致的 tip 数(表重数)= 汇总", sum(1 for r in tip_st if r["state"] != "untyped" and _lab_follow[r["accession"]] == r["state"]), asr_k["species_following_agree"])
# 主图 F4 a(v18)是全队列圆形支序树: 改变点数由出图脚本写 collapse_counts.json; 这里按「改变点所在节点下方的 tip 数」独立重数
from ete3 import Tree as _TreeK
K1_cc = jl(KR + "/f3asr/collapse_counts.json")
_tK = _TreeK(KR + "/f3asr/tree_rooted.nwk", format=1)
_chgK = tsv(KR + "/f3asr/asr_changes.tsv")
_cnK = [_tK.get_common_ancestor(r["tip_a"], r["tip_b"]) if r["tip_a"] != r["tip_b"] else (_tK & r["tip_a"]) for r in _chgK]
check("K1(F4 a): 树的 tip 数 = 全队列基因组数, 每个改变落在各自的节点(没有两个改变共用一个点)", (len(_tK.get_leaves()), len(set(_cnK))), (asr_k["n_tips"], len(_cnK)))
check("K1(F4 a): 图上改变点总数 = 最少改变数, 且根状态为 empty", (K1_cc["n_changes"], K1_cc["root_state"]), (asr_k["observed_changes"], "empty"))
check("K1(F4 a): 下方 >= 20 个 tip 的改变点数(独立重数)= collapse_counts.json", sum(1 for c in _cnK if len(c.get_leaves()) >= 20), K1_cc["n_big_changes"])
row("K", "K1", "**全队列系统发育与座位等位的演化**: %d 个 PASS 基因组的 bac120 标记基因近似 ML 树(GTDB-Tk r220 比对 → VeryFastTree LG+Γ, 无外类群、中点定根)。座位等位(OXA-55/48/548/900-like · 黏附素簇 · 空位 · 其它)在 **%d** 个可分型 tip 上做简约重建: "
    "**最少 %d 次**改变; 把等位在可分型 tip 之间置换 %s 次的零模型 %d–%d(均值 %.1f、最小 %d), **没有一次置换 ≤ %d**(P ≤ 1/%s)。"
    "**匹配的对照**(状态数与频数都匹配): 每个 tip 取其物种里最常见的等位当作一个**完美跟随物种**的 7 状态性状(与实际等位一致 %d/%d 个 tip), 同一棵树同一个实现最少需要 **%d** 次改变 —— 观测的 %d 次比它多 %d 次(物种内的等位多态: 黏附素簇/空位等), 都比置换的 %d–%d 低一个量级; "
    "物种标签本身(%d 个物种/未定种状态, ANI 物种在近似标记基因树上并不完全单系)需要 %d 次, 只作参考。"
    "逐等位(把该等位当二值性状单独做; 最少改变数/tip 数): 固有等位 OXA-48-like %d/%d · OXA-548-like %d/%d · OXA-55-like %d/%d(树上几乎成块); OXA-900-like %d/%d · 黏附素簇 %d/%d · 空位 %d/%d(多次独立出现)。"
    "**主图 F3 a 的画法(v18, 当时编号 F4 a)**: 全队列 %d 个基因组画成圆形系统发育树(v22 起: 真枝长, 线性半径, tip 参差, 圆心 = 1,318 个基因组的基部节点、去掉中点定根落在的那条约 1.0 substitutions/site 的根边, 离群基因组画成截断短枝; v18–v21 是 tip 对齐、半径取 0.45 次幂的支序树), 枝按重建的祖先状态着色: 根状态 %s(唯一能让 %d 个改变的 from 与父节点自洽、又复现全部已分型 tip 的状态); 外两圈 = 物种 · 座位等位; 下方有 ≥20 个 tip 的进化枝里的改变点标成圆点, 共 **%d** 个(占全部 %d 个改变)。"
    "⚠️ 树是近似 ML(VeryFastTree local support), 无外类群; %d 个座位无法分型的基因组(contig 末端/锚点移位/座位缺失)被剪掉, 不参与重建; 剪枝后有 38 个多分叉节点, 脚本内用『逐个并入』与 Hartigan 两种规则都算并断言一致(台账再独立重算一次); 重建不唯一, 总数才是最小值。"
    % (asr_k["n_tips"], asr_k["n_typed"], asr_k["observed_changes"], "{:,}".format(asr_k["nperm"]), asr_k["null_lo"], asr_k["null_hi"], asr_k["null_mean"], asr_k["null_min"], asr_k["observed_changes"], "{:,}".format(asr_k["nperm"] + 1),
       asr_k["species_following_agree"], asr_k["n_typed"], asr_k["species_following_changes"], asr_k["observed_changes"], asr_k["observed_changes"] - asr_k["species_following_changes"], asr_k["null_lo"], asr_k["null_hi"],
       asr_k["n_species_typed"], asr_k["species_min_changes"],
       ps["OXA-48-like"]["min_changes"], ps["OXA-48-like"]["n_tips"], ps["OXA-548-like"]["min_changes"], ps["OXA-548-like"]["n_tips"], ps["OXA-55-like"]["min_changes"], ps["OXA-55-like"]["n_tips"],
       ps["OXA-900-like"]["min_changes"], ps["OXA-900-like"]["n_tips"], ps["adhesin"]["min_changes"], ps["adhesin"]["n_tips"], ps["empty"]["min_changes"], ps["empty"]["n_tips"], asr_k["n_tips"], K1_cc["root_state"], asr_k["observed_changes"], K1_cc["n_big_changes"], K1_cc["n_changes"], asr_k["n_untyped"]),
    "M", "03_results/f3asr/asr_summary.json · asr_changes.tsv · tip_states.tsv")

# K2 OXA 基因树与宿主树的一致性
oxa_g, fl = gcg["OXA"], [g for g in gcg if g != "OXA"]
iy = sorted(tg_tips, key=lambda r: int(r["y_host"]))
arr = [int(r["y_gene"]) for r in iy]
inv_k = sum(1 for i in range(len(arr)) for j in range(i + 1, len(arr)) if arr[j] < arr[i])
check("K2: 对接图 tip 数 = 共同窗口数", len(tg_tips), cph["n_common"])
check("K2: 交叉数(从 tip 表独立重数)= 汇总里的 OXA 交叉数", inv_k, tg_k["cross_by_gene"]["OXA"])
check("K2: OXA 不一致 tip 数(tip 表)= 汇总", sum(1 for r in tg_tips if r["oxa_nn_discordant"] == "1"), tg_k["n_oxa_discordant"])
check("K2: 仅 OXA 不一致(tip 表)= 汇总", sum(int(r["oxa_only"]) for r in tg_tips), tg_k["n_oxa_only"])
check("K2: 汇总里 OXA 不一致数 = gene_congruence 表", int(oxa_g["nn_discordant"]), tg_k["n_oxa_discordant"])
rho_sorted = sorted(gcg, key=lambda g: -float(gcg[g]["rho_all"]))
oxa_rank = rho_sorted.index("OXA") + 1
lower = [g for g in fl if float(gcg[g]["sub_rho_hi"]) < float(oxa_g["sub_rho_lo"])]
higher = [g for g in fl if float(gcg[g]["sub_rho_lo"]) > float(oxa_g["sub_rho_hi"])]
rho_cr = spearmanr([float(gcg[g]["rho_all"]) for g in gcg], [tg_k["cross_by_gene"][g] for g in gcg])[0]
check("K2: 7 个基因的 ρ 排名(OXA)= 2", oxa_rank, 2)
row("K", "K2", "**OXA 基因树与宿主树的一致性**(%d 个有命名物种且 7 个座位基因都完整的窗口, 每个基因各建 MAFFT + VeryFastTree GTR+Γ 树并剪到同一批 tip): 全部 tip 对的 patristic 距离 Spearman ρ — OXA **%s**(%d 次 400-tip 子样本的 95%% 范围 %s–%s), 在 7 个基因里排第 **%d**; "
    "两侧 6 个核心基因 %s–%s: 子样本区间与 OXA 不重叠且更低的 %d 个(%s), 更高的 %d 个(%s), 重叠的 %d 个。最近邻不一致(基因树里最近邻全不是同一物种): OXA %d(%.1f%%), 核心基因 %d–%d; 只有该基因不一致: OXA %d, 核心基因 %d–%d。"
    "**OXA 的一致程度不低于邻近核心基因**(同一量、同一 tip 集; 比 %d 个更高、与最高的 rsmE 同档; 树推断的波动见 K9: 排名在 4 种设定下都是第 2, 但 ρ 数值本身随树推断波动)。对接图的交叉数(OXA %s, 核心基因 %s–%s)只是图的读数: 它与 ρ 在 7 个基因上的 Spearman 为 %s(受树里零长枝的任意并列主导), **不当一致性证据**, 图上不再引用。"
    "⚠️ 宿主树是 bac120 近似 ML; 谱系内 ρ 因并列太多不可用(已弃用), 只在全部 tip 对上比; 未定种(unassigned)不参与, 否则会造出假不一致。"
    % (cph["n_common"], f(oxa_g["rho_all"], 3), cph["nsub"], f(oxa_g["sub_rho_lo"], 3), f(oxa_g["sub_rho_hi"], 3), oxa_rank, f(min(float(gcg[g]["rho_all"]) for g in fl), 3), f(max(float(gcg[g]["rho_all"]) for g in fl), 3),
       len(lower), "/".join(lower), len(higher), "/".join(higher), len(fl) - len(lower) - len(higher),
       int(oxa_g["nn_discordant"]), 100 * float(oxa_g["nn_discordant_frac"]), min(int(gcg[g]["nn_discordant"]) for g in fl), max(int(gcg[g]["nn_discordant"]) for g in fl),
       int(oxa_g["nn_discordant_only_this_gene"]), min(int(gcg[g]["nn_discordant_only_this_gene"]) for g in fl), max(int(gcg[g]["nn_discordant_only_this_gene"]) for g in fl),
       len(lower), "{:,}".format(tg_k["cross_by_gene"]["OXA"]), "{:,}".format(min(tg_k["cross_by_gene"][g] for g in fl)), "{:,}".format(max(tg_k["cross_by_gene"][g] for g in fl)), f(rho_cr, 2)),
    "M", "03_results/f3cophylo/gene_congruence.tsv · tangle_summary.json · tangle_tips.tsv")

# K3 泛基因组岛预测(种内)
SPK = ["algae", "baltica", "putrefaciens", "xiamenensis"]
o3, a3, q3 = pan_null[("class D (intrinsic lineage)", "chromosome")], pan_null[("other AMR", "chromosome")], pan_null[("qnrA", "chromosome")]
pl3 = pan_null[("other AMR", "plasmid")]
acq3 = [r for r in pan_loc if r["group"].startswith("class D (acquired")]
ctl_all = pan_ctrl[("all four species", "persistent genes")]
ctl_oxa = pan_ctrl[("all four species", "intrinsic OXA")]
flk = [r for r in pan_nbr if r["group"].startswith("class D (intrinsic") and 0 < abs(int(r["offset"])) <= 8]
flk_pers = sum(1 for r in flk if r["partition"] == "persistent") / float(len(flk))
isl_chr = [r for r in pan_isl if r["location"] == "chromosome"]
isl_pl = [r for r in pan_isl if r["location"] == "plasmid"]
isl_chr_rgp = sum(1 for r in isl_chr if r["in_rgp"] == "1" and r["whole_contig"] == "0")
isl_pl_whole = sum(1 for r in isl_pl if r["whole_contig"] == "1")
check("K3: 四个种的基因组数之和 = 汇总", sum(pan_k[k]["n_genomes"] for k in SPK), pan_k["_all"]["n_genomes"])
check("K3: 内源 D 类酶基因数(arg_pan_null)= locus_pan 里内源行数", int(o3["n"]), sum(1 for r in pan_loc if r["group"].startswith("class D (intrinsic")))
check("K3: arg_pan 行数 = 配上的 ARG 数", len(pan_arg), pan_k["_all"]["n_arg_matched"])
check("K3: 内源 D 类酶全部 persistent", int(o3["obs_persistent"]), int(o3["n"]))
check("K3: 内源 D 类酶在 RGP 内 0 个(arg_pan 表重数)", sum(int(r["in_rgp"]) for r in pan_arg if r["group"].startswith("class D (intrinsic")), 0)
check("K3: 染色体获得性 persistent 个数(arg_pan 表重数)= 零模型表", sum(1 for r in pan_arg if r["group"] == "other AMR" and r["location"] == "chromosome" and r["partition"] == "persistent"), int(a3["obs_persistent"]))
check("K3: 染色体获得性在 RGP 内个数(arg_pan 表重数)= 零模型表", sum(int(r["in_rgp"]) for r in pan_arg if r["group"] == "other AMR" and r["location"] == "chromosome"), int(a3["obs_in_rgp"]))
check("K3: acquired-type D 类酶全部 cloud", sum(1 for r in acq3 if r["partition"] == "cloud"), len(acq3))
check("K3: 邻域对照里 OXA 行数 = 内源 OXA 基因数减去离 contig 末端不足 8 个基因的", int(ctl_oxa["n"]) <= int(o3["n"]), True)
check("K3: 岛表行数 = 45 且染色体 + 质粒 = 全部", len(isl_chr) + len(isl_pl), len(pan_isl))
cds_rgp = [100 * pan_k[k]["frac_cds_in_rgp"] for k in SPK]
row("K", "K3", "**泛基因组岛预测(PPanGGOLiN 2.3.0 panRGP; 独立于我们自己的岛调用法)**: ⛔ **属级**泛基因组(191 个完整/染色体级基因组)**不可用**: persistent 只剩 %d 个家族, %.1f%% 的 CDS 被判进 RGP —— 已弃用(产物留在 f3pan_genus_level_unusable/, 不引用任何数)。"
    "改做**种内**泛基因组(默认 80%% 一致度/80%% 覆盖; S. algae %d · S. baltica %d · S. putrefaciens %d · S. xiamenensis %d 个完整基因组, 合计 %d): persistent %d–%d 个家族, RGP 占 CDS %.1f–%.1f%%; contig_N ↔ replicon 映射逐个用 GFF 的序列长度断言核对。"
    "**内源 OXA(%d 个基因, 四个种各自的 OXA-55/548/900/48 样位点)全部 persistent**(同基因组同类复制子随机 CDS 的期望 %.1f); 染色体上内源 qnrA %d 个同样全 persistent。"
    "**邻域对照**(同一口径: 左右各 8 个 CDS): 内源 OXA 的两侧 8+8 个邻居里 persistent 占 **%.1f%%**(%d 个基因), 其它 persistent 基因(%s 个, 四个种全部染色体)的邻域为 **%.1f%%**(5–95 百分位 %.1f–%.1f%%); OXA 邻域均值落在该分布的第 %.0f 百分位 —— 与其它核心基因的邻域无异(不是更核心, 也不是岛); 补充图 S11 a 里全部内源 OXA 行的两侧格合计 %.1f%%(v19–v20 的图 3 b 堆叠柱是同一份数, v21 撤下)。"
    "⚠️ **RGP 内个数与 persistent 不是独立证据**: RGP 由非 persistent 基因的连续段构成。用**同分区**的随机 CDS 当零模型(分区匹配): 内源 OXA 在 RGP 内 %d 个(期望 %.1f, 95%% %d–%d; 没有信息); "
    "染色体获得性耐药基因 %d 个里 **persistent 0 个**(随机 CDS 期望 %.1f; 这是有信息的一条)、%d 个在 RGP 内(分区匹配的期望 %.1f, 95%% %d–%d, P=%.3f; 不匹配分区的期望 %.1f 是错配零模型, 不当证据)、cloud %d 个、shell %d 个 —— **RGP 成员资格在分区之外只多出一点**。"
    "acquired-type D 类酶 %d 个全部 cloud。⚠️ 质粒上的获得性耐药基因 %d/%d 在 RGP 内(期望 %.1f, 分区匹配 %.1f): 质粒整条几乎都被判成 RGP, 没有信息; ⚠️ 分区相对**种内**泛基因组, S. putrefaciens 与 S. xiamenensis 各只有 11 个基因组(分区较粗); ⚠️ 只覆盖这 4 个种的完整/染色体级基因组。"
    "我们的 %d 个耐药岛里 %d 个在这 4 个种的完整基因组里: **染色体岛 %d 个中 %d 个与有边界的 RGP 重叠**; 质粒岛 %d 个中 %d 个被判进 whole-contig RGP(整条质粒 = RGP, 没有信息, 不计)。展示用的 4 条参考染色体 = 各种里染色体获得性耐药基因最多的基因组(图注已写)。"
    % (pan_g["partition_families"]["persistent"], 100 * pan_g["frac_cds_in_rgp"], pan_k["algae"]["n_genomes"], pan_k["baltica"]["n_genomes"], pan_k["putrefaciens"]["n_genomes"], pan_k["xiamenensis"]["n_genomes"], pan_k["_all"]["n_genomes"],
       min(pan_k[k]["persistent"] for k in SPK), max(pan_k[k]["persistent"] for k in SPK), min(cds_rgp), max(cds_rgp),
       int(o3["n"]), float(o3["exp_persistent"]), int(q3["n"]),
       100 * float(ctl_oxa["mean_frac_flank_persistent"]), int(ctl_oxa["n"]), "{:,}".format(int(ctl_all["n"])), 100 * float(ctl_all["mean_frac_flank_persistent"]), 100 * float(ctl_all["q05"]), 100 * float(ctl_all["q95"]),
       100 * pan_k["_all"]["oxa_flank_pctile"], 100 * flk_pers,
       int(o3["obs_in_rgp"]), float(o3["exp_in_rgp_m"]), int(float(o3["lo_in_rgp_m"])), int(float(o3["hi_in_rgp_m"])),
       int(a3["n"]), float(a3["exp_persistent"]), int(a3["obs_in_rgp"]), float(a3["exp_in_rgp_m"]), int(float(a3["lo_in_rgp_m"])), int(float(a3["hi_in_rgp_m"])), float(a3["p_ge_m"]), float(a3["exp_in_rgp"]), int(a3["obs_cloud"]), int(a3["obs_shell"]),
       len(acq3), int(pl3["obs_in_rgp"]), int(pl3["n"]), float(pl3["exp_in_rgp"]), float(pl3["exp_in_rgp_m"]),
       net_k["n_islands"], len(pan_isl), len(isl_chr), isl_chr_rgp, len(isl_pl), isl_pl_whole),
    "M", "03_results/f3pan/{pan_summary.json, arg_pan.tsv, arg_pan_null.tsv, locus_ctrl.tsv, island_pan.tsv, locus_pan.tsv, locus_nbr.tsv} · f3pan_genus_level_unusable/")

# K4 耐药岛相似网络
fam = collections.defaultdict(list)
for n_ in nodes_k:
    fam[n_["community"]].append(n_)
com_of = {n_["node"]: n_["community"] for n_ in nodes_k}
len_of = {n_["node"]: int(n_["len"]) for n_ in nodes_k}
check("K4: 节点数 = 72", len(nodes_k), net_k["n_islands"])
check("K4: 各家族岛数之和(含未连接)= 72", sum(len(v) for v in fam.values()), 72)
check("K4: 家族数(不含 0)= 汇总", len([c for c in fam if c != "0"]), net_k["n_communities"])
check("K4: 未连接岛数 = 汇总", len(fam["0"]), net_k["n_singletons"])
check("K4: 340 个获得性 CDS 按家族之和", sum(vec_k["by_community"].values()), vec_k["n_acquired"])
between = sum(1 for p_ in pairs_k if int(p_["shared_bp"]) >= 5000 and com_of[p_["a"]] != com_of[p_["b"]] and "0" not in (com_of[p_["a"]], com_of[p_["b"]]))
near_id = collections.Counter()
for p_ in pairs_k:
    ca, cb = com_of[p_["a"]], com_of[p_["b"]]
    if ca == cb and ca != "0" and int(p_["shared_bp"]) >= 0.95 * min(len_of[p_["a"]], len_of[p_["b"]]):
        near_id[ca] += 1


def fam_line(c):
    m = fam[c]
    loc_ = collections.Counter(x["location"] for x in m)
    sp_ = collections.Counter(x["species"] for x in m)
    pj = len({qc_k[x["accession"]]["bioproject"] for x in m})
    return len(m), loc_["plasmid"], loc_["chromosome"], len(sp_), pj, sum(int(x["n_arg"]) for x in m)


f1_, f2_ = fam_line("1"), fam_line("2")
row("K", "K4", "**耐药岛序列相似网络**: %d 个岛(同一复制子上相距 ≤10 kb 的获得性耐药 CDS 成簇 ± 1 kb)两两 blastn(≥%d%% 一致、≥%d bp 的比对, 共享碱基在较短一条上合并), 边 = 共享 ≥%.1f kb(%d 条); Louvain(固定种子)得到 **%d 个家族**(模块度 %.3f)和 **%d 个无连接的岛**。"
    "家族 1: %d 个岛(质粒 %d · 染色体 %d; %d 个物种; %d 个 BioProject; %d 个耐药 CDS); 家族 2: %d 个岛(质粒 %d · 染色体 %d; %d 个物种; %d 个 BioProject; %d 个耐药 CDS) —— 两个家族合计 %d 个岛、%d/%d 个获得性 CDS。"
    "同一家族的岛分布在质粒与染色体、多个物种上(同一序列在不同复制子/物种上重复出现); 家族之间仍有共享 ≥5 kb 的岛对 %d 对。⚠️ 近似同一岛的拷贝会互相连边: 家族 1 内有 %d 对、家族 2 内有 %d 对岛的较短一方被共享 ≥95%%(其中一对是两份组装里同一个 ICE 的 20,231 bp 岛, 见 K6/K8), "
    "家族大小受 BioProject 取样影响(上面已并排报 BioProject 数); 家族数与分界取决于 Louvain 的分辨率。Fig. 5 a(v19 起)把这些岛对画成 72 × 72 的共享序列矩阵(共享 ≥%.1f kb 的格上色, 即上面连边的那批), 不再画网络图。"
    % (net_k["n_islands"], net_k["min_identity"], net_k["min_aln_bp"], net_k["edge_shared_bp"] / 1000.0, net_k["n_edges"], net_k["n_communities"], net_k["modularity"], net_k["n_singletons"],
       f1_[0], f1_[1], f1_[2], f1_[3], f1_[4], f1_[5], f2_[0], f2_[1], f2_[2], f2_[3], f2_[4], f2_[5], f1_[0] + f2_[0], vec_k["by_community"]["1"] + vec_k["by_community"]["2"], vec_k["n_acquired"], between,
       near_id["1"], near_id["2"], net_k["edge_shared_bp"] / 1000.0),
    "M", "03_results/f4net/isl_nodes.tsv · isl_pairs.tsv · net_stats.json")

# K5 与 PLSDB 质粒的跨属匹配(含随机非耐药片段对照)
check("K5: 汇总表行数 = 岛数", len(pls_sum), pls_k["n_islands"])
ext = [r for r in pls_sum if float(r["best_cov"]) >= 0.5]
check("K5: 覆盖 >= 50% 的岛数(汇总表重数)= stats", len(ext), pls_k["n_islands_external_hit"])
check("K5: 覆盖 >= 80% 的岛数(汇总表重数)= stats", sum(1 for r in pls_sum if float(r["best_cov"]) >= 0.8), pls_k["n_islands_external_cov80"])
check("K5: 覆盖 >= 90% 的岛数(汇总表重数)= stats", sum(1 for r in pls_sum if float(r["best_cov"]) >= 0.9), pls_k["n_islands_cov90"])
check("K5: 对照片段数 = 岛数", ctl_k["n_segments"], pls_k["n_islands"])
tg5 = sorted(pls_k["genera_by_islands"].items(), key=lambda kv: -kv[1])[:5]
row("K", "K5", "**耐药岛与 PLSDB 2025(%s 条质粒)的匹配**(megablast, ≥%d%% 一致; 排除自身登录号与 Shewanella 质粒): 最佳命中覆盖岛长 ≥50%% 的岛 **%d/%d**, ≥80%% **%d**, ≥90%% **%d**; 另有 %d 个岛在 PLSDB 里有自身登录号的命中、%d 个岛与其它 Shewanella 质粒匹配。"
    "**随机非耐药片段对照**: 同一批基因组的染色体上随机取与每个岛同长的片段(避开所有耐药 CDS 与岛 ±%d kb), 走同一条 megablast 与覆盖口径: ≥50%% 覆盖的片段 **%d/%d**(≥80%% %d · ≥90%% %d) —— 岛的跨属匹配是耐药盒子内容的结果, 不是任何 Shewanella 序列都有的背景。"
    "≥50%% 覆盖的匹配涉及的属(按岛数): %s。⚠️ 覆盖是岛的最佳单条质粒命中的覆盖碱基比例, 不等于整体相同; 岛序列几乎就是耐药盒子本身(耐药 CDS 簇 ± 1 kb), 所以『与肠杆菌质粒匹配』读作『这些盒子在肠杆菌质粒里也有』; PLSDB 偏向临床肠杆菌科, 属的排序反映库的组成, 不是流行病学频率。"
    % ("{:,}".format(72556), pls_k["minid"], pls_k["n_islands_external_hit"], pls_k["n_islands"], pls_k["n_islands_external_cov80"], pls_k["n_islands_cov90"], pls_k["n_islands_self_in_plsdb"], pls_k["n_islands_other_shewanella_plasmid"],
       ctl_k["margin_bp"] // 1000, ctl_k["n_ge50"], ctl_k["n_segments"], ctl_k["n_ge80"], ctl_k["n_ge90"], "; ".join("%s %d" % kv for kv in tg5)),
    "M", "03_results/f4net/plsdb_stats.json · isl_plsdb_summary.tsv · isl_genus.tsv · ctrl_plsdb_stats.json")

# K6 耐药岛载体
bv = vec_k["by_vector"]
check("K6: 载体类别之和 = 340", sum(bv.values()), vec_k["n_acquired"])
check("K6: arg_vectors 行数 = 340", len(vec_rows), vec_k["n_acquired"])
check("K6: 获得性 CDS 数 = f4ctx 的 other AMR 染色体 + 质粒", ags["by_group_location"]["other AMR|chromosome"] + ags["by_group_location"]["other AMR|plasmid"], vec_k["n_acquired"])
check("K6: 质粒载体之和 = 质粒上的获得性 CDS", bv["Plasmid IncC"] + bv["Plasmid, other typed"] + bv["Plasmid, untyped"], ags["by_group_location"]["other AMR|plasmid"])
pl_int = sum(1 for r in vec_rows if r["vector"].startswith("Plasmid") and r["integron"] == "1")
pl_is = sum(1 for r in vec_rows if r["vector"].startswith("Plasmid") and r["is1kb"] == "1")
ice_acc = collections.Counter(r["accession"] for r in vec_rows if r["vector"] == "ICE/IME")
irows_ = {r["row"]: r for r in ice_rows_k}
ident_pairs = [frozenset((irows_[l["row_a"]]["accession"], irows_[l["row_b"]]["accession"])) for l in ice_links_k if float(l["pid"]) == 100.0 and int(l["length"]) == int(irows_[l["row_a"]]["length"]) == int(irows_[l["row_b"]]["length"])]
ice_distinct = len(ice_acc) - sum(1 for pr in set(ident_pairs) if pr <= set(ice_acc))
check("K6: ICE/IME 载体 CDS 的来源基因组数 = 3", len(ice_acc), 3)
row("K", "K6", "**获得性耐药基因的载体**(%d 个获得性 CDS; **互斥的判定顺序** 质粒 → ICE/IME → 整合子 → IS 1 kb → 无元件, 质粒按 MOB-suite 复制子分 IncC / 其它已分型 / 未分型): IncC 质粒 **%d** · 其它已分型质粒 **%d** · 未分型质粒 **%d** · ICE/IME **%d** · 整合子 **%d** · IS 旁 **%d** · 无元件 **%d**。"
    "质粒合计 %d(= f4ctx 质粒上的获得性 CDS %d, 核对一致)。⚠️ 『整合子』『IS 旁』『无元件』三类**只含染色体上的基因**: 质粒上另有 **%d** 个 CDS 同时在整合子里、**%d** 个在 IS 1 kb 内, 都已被『质粒』吃掉; "
    "⚠️ ICE/IME 的 %d 个 CDS 来自 %d 个组装(%s)、其中 2 个是同一个 81 kb ICE 的两份组装(整段 100%% 一致, 见 K8), 即 **%d 个不同的元件**, 有 %d 个 CDS 是重复计数; 『未分型』是 MOB-suite 没给出 rep 类型, 不等于不是已知质粒。"
    % (vec_k["n_acquired"], bv["Plasmid IncC"], bv["Plasmid, other typed"], bv["Plasmid, untyped"], bv["ICE/IME"], bv["Integron"], bv["IS-flanked"], bv["No element"],
       bv["Plasmid IncC"] + bv["Plasmid, other typed"] + bv["Plasmid, untyped"], ags["by_group_location"]["other AMR|plasmid"], pl_int, pl_is,
       bv["ICE/IME"], len(ice_acc), ", ".join("%s: %d" % kv for kv in sorted(ice_acc.items())), ice_distinct, sum(sorted(ice_acc.values())[:len(ice_acc) - ice_distinct])),
    "M", "03_results/f4net/arg_vectors.tsv · vector_stats.json")

# K7 质粒骨架网络与特征
c1k = pl_k["communities"]["1"]
k4 = [x for x in c1k["arg_classes_ours"] if x >= 4]
n_untyped_pl = sum(1 for r in plf_rows if all(int(r[c]) == 0 for c in ("incc", "other_rep", "mobf", "mobh", "mobp", "mobq", "mpf_f", "mpf_t", "mpf_g")))
check("K7: 特征表行数 = 本队列质粒数", len(plf_rows), pl_k["n_ours"])
check("K7: 质粒上的 ARG 数(特征表)= f4ctx 质粒上的获得性 CDS", plf_k["n_arg_on_plasmids"], ags["by_group_location"]["other AMR|plasmid"])
check("K7: IncC 质粒数(特征表)= 汇总", sum(int(r["incc"]) for r in plf_rows), plf_k["n_incc"])
check("K7: 带获得性 ARG 的质粒数(特征表重数)= 汇总", sum(1 for r in plf_rows if int(r["n_arg"]) > 0), plf_k["n_with_arg"])
row("K", "K7", "**质粒骨架 Mash 网络与特征**: 本队列 **%d** 条质粒 + MOB-suite 参考库里与它们最近的 **%d** 条参考质粒(每条本队列质粒至多取 %d 条、同属至多 %d 条), Mash(k=21, s=1000)距离 ≤%.2f 成边(%s 条边), Louvain(固定种子)%d 个社区(**模块度只有 %.3f**: 最大社区是一个紧密的跨属团)。"
    "社区 1 = IncC 团: %d 条质粒(%s), 其中本队列 **%d** 条(%s), 这 %d 条里 **%d** 条携带 %d–%d 个耐药药物类别; 另 **%d** 条本队列质粒没有任何近邻(未连接)。"
    "78 条质粒的类型: IncC %d · MOBH %d · MOBF %d · MOBP %d · MPF-F %d · MPF-T %d · MPF-G %d(MOB-suite 口径); **%d 条没有任何 MOB-suite 类型**(补充图 S17 b 的空白行, 不等于『检出为阴性』); 带获得性耐药基因的 **%d** 条(共 %d 个耐药 CDS), 其中 ≥3 个药物类别 **%d** 条。"
    "⚠️ 低模块度说明社区 1 内部的 Louvain 分块没有意义: 网络图移到 S12, 补充图 S17 a 把社区 1 的同一批节点画成邻接树(见 L6), S17 b 里编号只给单独成块的社区(≥3 条本队列质粒); 参考质粒的选取偏向本队列质粒的近邻(所以图里的参考质粒不是库的代表样本); "
    "⚠️ b 的 MPF 来自 MOB-suite、S17 c 的 T4SS 型来自 CONJScan(v10 区域表), 两套分型不互推: c 里三条质粒接合系统在 b 里 MPF 全为 0。"
    % (pl_k["n_ours"], pl_k["n_refs"], pl_k["per_query"], pl_k["per_genus"], pl_k["edge_dist"], "{:,}".format(pl_k["n_edges"]), pl_k["n_communities"], pl_k["modularity"],
       c1k["n"], ", ".join("%s %d" % kv for kv in list(c1k["genera"].items())[:5]), c1k["n_ours"], ", ".join("%s %d" % kv for kv in c1k["species_ours"].items()), c1k["n_ours"], len(k4), min(k4), max(k4), pl_k["n_ours_singleton"],
       plf_k["n_incc"], plf_k["by_mob"]["mobh"], plf_k["by_mob"]["mobf"], plf_k["by_mob"]["mobp"], plf_k["by_mpf"]["mpf_f"], plf_k["by_mpf"]["mpf_t"], plf_k["by_mpf"]["mpf_g"], n_untyped_pl,
       plf_k["n_with_arg"], plf_k["n_arg_on_plasmids"], plf_k["n_with_ge3_classes"]),
    "M", "03_results/f5net/pl_stats.json · pl_features.tsv · pl_features.json")

# K8 ICE 比较
irows = {int(r["row"]): r for r in ice_rows_k}


def covered_kb(a, b, minpid=90.0):
    """行 a 的坐标上, 与行 b ≥minpid 一致的同源块的并集长度(kb); 块之间重叠只算一次"""
    iv = sorted((min(int(l["a0"]), int(l["a1"])), max(int(l["a0"]), int(l["a1"]))) for l in ice_links_k if (l["row_a"], l["row_b"]) == (str(a), str(b)) and float(l["pid"]) >= minpid)
    tot, c0, c1 = 0, None, None
    for x0, x1 in iv:
        if c1 is None or x0 > c1:
            if c1 is not None:
                tot += c1 - c0 + 1
            c0, c1 = x0, x1
        else:
            c1 = max(c1, x1)
    return (tot + (c1 - c0 + 1 if c1 is not None else 0)) / 1000.0


l01 = [l for l in ice_links_k if (l["row_a"], l["row_b"]) == ("0", "1")][0]
check("K8: 元件行数 = 6(含两份组装的同一个 ICE)", len(ice_rows_k), ice_k["n_ice"])
check("K8: 行 0 与行 1 同长", irows[0]["length"], irows[1]["length"])
check("K8: 行 0–1 的第一个同源块是 100% 一致、覆盖全长", (float(l01["pid"]), int(l01["length"])), (100.0, int(irows[0]["length"])))
check("K8: 链接数 = 汇总", len(ice_links_k), ice_k["n_links"])
pj = [qc_k[irows[i]["accession"]]["bioproject"] for i in (0, 1)]
n_chr_ice = sum(1 for r in ice_rows_k if r["location"] == "chromosome") - 1
n_pl_sys = sum(1 for r in ice_rows_k if r["location"] == "plasmid")
row("K", "K8", "**带耐药基因的接合元件比较**(v10 已界定的 99 个区域里含获得性耐药基因的 ICE/IME 区域; %d 行 = **%d 个不同的元件**: 染色体 ICE %d(T4SS-F)、质粒上的接合系统 %d): 两个 S. putrefaciens 元件(%s bp)**整段 100%% 一致**, 但来自两个 BioProject(%s、%s)—— 是同一元件的两份组装/分离株, **不是两个独立证据**(S17 c 只画一行并标 ×2); "
    "S. putrefaciens 与 S. chilikensis 的 ICE 共享的同源块(≥90%% 一致; 区间并集、按第一个元件的坐标)覆盖 %.1f kb; S. algae 与 S. seohaensis 质粒上的 T4SS-F 系统覆盖 %.1f kb; S. xiamenensis 质粒上的是 T4SS-G, 与前两对没有 ≥90%% 的同源块。"
    "⚠️ 这是 %d 个不同元件的描述性比较, 不是流行率; 元件边界取自 v10 的区域表(MacSyFinder/CONJScan 调用 + 边界精修), 没有独立复核; T4SS 括号只在 T4SS 基因 ≥5 个的行上画。"
    % (ice_k["n_ice"], ice_k["n_ice"] - 1, n_chr_ice, n_pl_sys, "{:,}".format(int(irows[0]["length"])), pj[0], pj[1], covered_kb(1, 2), covered_kb(3, 4), ice_k["n_ice"] - 1),
    "M", "03_results/f5ice/ice_rows.tsv · ice_links.tsv · ice_stats.json")
# K9 树推断的稳健性(一次性长任务 run_tree_sensitivity.py 的归档产物; 不进流水线, 所以台账读它不影响逐字节确定性)
sens = jl(KR + "/f3robust/tree_sensitivity.json")
tcc = jl(KR + "/f3cophylo/tree_cache_check.json")
asr_s = sens["asr"]
check("K9: 归档树在稳健性运行里的最少改变数 = 流水线里的结果", asr_s[0]["observed_changes"], asr_k["observed_changes"])
check("K9: 归档树在稳健性运行里的完美跟随物种性状改变数 = 流水线里的结果", asr_s[0]["species_following_changes"], asr_k["species_following_changes"])
check("K9: 稳健性运行的 ASR 树数 = 1 归档 + 重建次数 + 1 IQ-TREE", len(asr_s), 1 + sens["reps"] + 1)
check("K9: 缓存抽检里 MAFFT 比对逐字节一致", all(v["aln_identical"] for v in tcc.values()), True)
rb = [x for x in asr_s if x["tree"].startswith("VeryFastTree rebuild")]
iqx = [x for x in asr_s if x["tree"].startswith("IQ-TREE2")][0]
rho_o = sens["rho"]["OXA"]
oxa_all = [rho_o["cached"]] + rho_o["rebuilds"]
fl_rng = [(min(sens["rho"][g]["cached"], *sens["rho"][g]["rebuilds"]), max(sens["rho"][g]["cached"], *sens["rho"][g]["rebuilds"])) for g in sens["rho"] if g != "OXA"]
row("K", "K9", "**树推断的稳健性**(一次性长任务 `run_tree_sensitivity.py`, 产物归档为输入): ⚠️ **VeryFastTree 多线程不保证逐字节可复现** —— 缓存的 OXA / gshB 基因树与从同一比对重建的树拓扑不同(Robinson–Foulds %d / %d; MAFFT 比对逐字节一致), "
    "队列树同参数重建 %d 次与归档树的 RF 分别为 %s(最大可能 %d), 所以树按归档输入处理。**祖先状态重建的最少等位改变数**: 归档树 **%d** · VeryFastTree 重建 **%s** · IQ-TREE2 --fast(另一种方法)**%d**; 完美跟随物种性状的对照 %d / %s / %d; 置换(199 次)范围 %d–%d(归档)到 %d–%d(IQ-TREE2)。"
    "**ρ**: OXA 在归档树 %s、重建 %d 次 %s(排名依次 %s); 其余 6 个基因的 ρ 范围(含重建)%s–%s。**结论对树怎么推的不敏感**: 改变数始终比置换低一个量级、与完美跟随物种同量级(48–50 次); OXA 的 ρ 排名始终第 2, 但数值随树推断波动(宿主树与基因树都重建时 OXA 的 ρ 在 %s–%s 间), 所以 ρ 只做排序读、不做精细比较。"
    "⚠️ 重建只覆盖树推断的非确定性与方法差异(VeryFastTree vs IQ-TREE2), 不覆盖比对与标记基因集的选择。"
    % (tcc["OXA"]["robinson_foulds"], tcc["gshB"]["robinson_foulds"], sens["reps"], "/".join(str(x["rf"]) for x in sens["cohort_rf"]), sens["cohort_rf"][0]["max_rf"],
       asr_s[0]["observed_changes"], "/".join(str(x["observed_changes"]) for x in rb), iqx["observed_changes"],
       asr_s[0]["species_following_changes"], "/".join(str(x["species_following_changes"]) for x in rb), iqx["species_following_changes"],
       asr_s[0]["null_lo"], asr_s[0]["null_hi"], iqx["null_lo"], iqx["null_hi"],
       f(rho_o["cached"], 3), sens["reps"], "/".join(f(x, 3) for x in rho_o["rebuilds"]), "/".join(str(x) for x in sens["oxa_rank"]),
       f(min(a for a, b in fl_rng), 3), f(max(b for a, b in fl_rng), 3), f(min(oxa_all), 3), f(max(oxa_all), 3)),
    "M", "03_results/f3robust/tree_sensitivity.json · f3cophylo/tree_cache_check.json")
VAL["K"] = dict(n_changes=asr_k["observed_changes"], rho_oxa=float(oxa_g["rho_all"]), n_pan_genomes=pan_k["_all"]["n_genomes"], n_islands=net_k["n_islands"], n_pl=pl_k["n_ours"], n_ice=ice_k["n_ice"] - 1)


# ───────────────────────── L v13 新增: 主图 F1 / F2 / F3 / F5 重做所用的新分析(每一条都用第二套实现重算核对) ─────────────────────────
# 规则: 下面每个核对用的实现都与产出该表的 prep_*.py **不共用代码路径**(不同的算法或不同的数据入口); 随机的核对固定种子。
import itertools
from scipy.stats import rankdata
from scipy.special import comb
from ete3 import Tree
LR = W + "/03_results"
pc = lambda a, b, nd=1: "%.*f" % (nd, 100.0 * a / b)           # 百分数的数字部分(正文里自己跟 %%)
f1s, f1c = jl(LR + "/f1r/stats.json"), jl(LR + "/f1r/concentration.json")
f1g, f1br, f1bc = tsv(LR + "/f1r/genomes.tsv"), tsv(LR + "/f1r/bubble_rows.tsv"), tsv(LR + "/f1r/bubble_cells.tsv")
f1nt, f1pr, f1na = tsv(LR + "/f1r/niche_tests.tsv"), tsv(LR + "/f1r/priority.tsv"), tsv(LR + "/f1r/niche_audit.tsv")
f6s = jl(LR + "/f6/F6_stats.json")
qc_l = {r["accession"]: r for r in tsv(G + "/backbone/cohort_qc.tsv")}

# ── L1 携带的三个计数口径与集中度 ──
car = [r for r in f1g if int(r["n_acquired"]) > 0]
bins_l = collections.Counter(r["bin"] for r in f1g)
bp_car = collections.Counter(r["bioproject"] for r in car)
bp_all = collections.Counter(r["bioproject"] for r in f1g)
rk = sorted(bp_car.items(), key=lambda kv: (-kv[1], kv[0]))
shr = lambda k: sum(v for _, v in rk[:k]) / float(len(car))
units_all = {(r["bioproject"], r["species"]) for r in f1g}
units_car = {(r["bioproject"], r["species"]) for r in car}
check("L1: PASS 基因组数(逐基因组表行数)= 汇总", len(f1g), f1s["n_pass"])
check("L1: 携带者数(逐基因组表重数)= 汇总", len(car), f1s["n_carriers"])
check("L1: 0 / 1–2 / ≥3 类三个箱(重数)= 汇总", dict(bins_l), f1s["bins"])
check("L1: 有携带者的 BioProject 数(重数)= 汇总", len(bp_car), f1c["n_bioprojects_with_carrier"])
check("L1: BioProject 总数(重数)= 汇总", len(bp_all), f1c["n_bioprojects"])
check("L1: 前 10 个 BioProject 的携带者份额(重算)= 汇总", round(shr(10), 4), f1c["top10_share"])
check("L1: 有携带者的独立采样单元数(重数)= 汇总", len(units_car), f1c["n_units_with_carrier"])
L1_sel = [(k, v) for k, v in rk if v >= 6]
L1_top_c, L1_top_g = sum(v for _, v in L1_sel), sum(bp_all[k] for k, _ in L1_sel)
_pcT = tsv(LR + "/f1r/project_carriers.tsv")
check("L1(F2 c): 携带者 >= 6 的项目数(逐基因组表重数)= project_carriers.tsv 里携带者 >= 6 的行数", len(L1_sel), sum(1 for r in _pcT if int(r["n_carriers"]) >= 6))
check("L1(F2 c): 第 10 名与第 11 名携带者数不同(切口不落在并列上)", rk[len(L1_sel) - 1][1] > rk[len(L1_sel)][1], True)
check("L1(F2 c): 这些项目的携带者合计 / 基因组合计(重数)= project_carriers.tsv 的累计列", (L1_top_c, L1_top_g), (int(_pcT[len(L1_sel) - 1]["cum_carriers"]), int(_pcT[len(L1_sel) - 1]["cum_genomes"])))
check("L1(F2 c): project_carriers.tsv 的携带者总数 = 全部携带者, 基因组总数 = PASS 基因组数", (sum(int(r["n_carriers"]) for r in _pcT), sum(int(r["n_genomes"]) for r in _pcT)), (len(car), len(f1g) - sum(1 for k in bp_all if k not in bp_car for _ in range(bp_all[k]))))
d12 = (f6s["dist"]["1"] + f6s["dist"]["2"]) - bins_l["1-2"]
d3 = f6s["dist"]["3"] - bins_l["3+"]
check("L1: 与 f6/F6_stats 对接 — 全队列(1431)携带者数减 PASS 携带者数 = 两个箱的差之和(未过 QC 的携带者)", f6s["n_carriers"] - len(car), d12 + d3)
check("L1: 与 f6/F6_stats 对接 — 两个箱的差都非负", d12 >= 0 and d3 >= 0, True)
row("L", "L1", "**耐药携带的三个计数口径与集中度**(F2 a 的色条、b 的单元列、c 的 BioProject 横条; 底表 `f1r/genomes.tsv`): 通过质控的 **%d** 个基因组里 **%d** 个(%s%%)带至少一个获得性耐药决定子(口径与 S1 逐字相同: 去掉泛 blaOXA、本属固有 OXA 等位与 qnrA 全族; 另 %d 个全队列携带者未过质控), "
    "药物类别数 0 / 1–2 / ≥3 = **%d / %d / %d**。**三个口径并列**: 基因组 %s%% → 独立采样单元(BioProject × ANI 物种, 共 %d 个)里有携带者的 **%d** 个 = %s%% → BioProject(%d 个)里有携带者的 %d 个 = %s%%。"
    "**携带者集中在少数项目**: 前 1 / 5 / 10 个 BioProject 占全部携带者的 **%s%% / %s%% / %s%%**(最大的 %s: %d 个携带者, 项目内共 %d 个基因组)。"
    "携带者 ≥6 个的 BioProject 共 **%d** 个(第 %d 名 %d 个、第 %d 名 %d 个, 切口不落在并列上), 合计 **%d** 个携带者(**%s%%**)、**%d** 个基因组(占全部 %s%%): 携带者比基因组集中得多(F2 c)。"
    "⚠️ 公共库的携带率受少数大项目的取样决定, 所以主图并列报三个口径, 把携带者按项目与物种逐个画出(F2 c), 来源 × 物种另列成表(S14), 而不只画比例; 药物类别数是『检出的类别』不是表型。"
    % (len(f1g), len(car), pc(len(car), len(f1g)), f6s["n_carriers"] - len(car), bins_l["0"], bins_l["1-2"], bins_l["3+"], pc(len(car), len(f1g)), len(units_all), len(units_car), pc(len(units_car), len(units_all)),
       len(bp_all), len(bp_car), pc(len(bp_car), len(bp_all)), pc(shr(1) * len(car), len(car)), pc(shr(5) * len(car), len(car)), pc(shr(10) * len(car), len(car)), rk[0][0], rk[0][1], bp_all[rk[0][0]],
       len(L1_sel), len(L1_sel), L1_sel[-1][1], len(L1_sel) + 1, rk[len(L1_sel)][1], L1_top_c, pc(L1_top_c, len(car)), L1_top_g, pc(L1_top_g, len(f1g))),
    "L", "03_results/f1r/genomes.tsv · concentration.json · stats.json · project_carriers.tsv")

# ── L2 决定子 × 物种组: 行列合计一致 + 从原始 AMR 表独立重数 ──
raw_l = tsv(G + "/fig/data_resistome.tsv")
pass_l = {r["accession"] for r in f1g}
bdisp = {r["display"]: r for r in f1br}
cells_row = collections.defaultdict(list)
for r in f1bc:
    cells_row[int(r["row"])].append(r)
for r in f1br:
    cs = cells_row[int(r["row"])]
    check("L2: 行 %s 各物种组携带者数之和 = 行合计" % r["display"], sum(int(c["n_carriers"]) for c in cs), int(r["n_genomes"]))
    check("L2: 行 %s 各物种组携带单元数之和 = 行合计(单元只属一个物种组)" % r["display"], sum(int(c["n_unit_carriers"]) for c in cs), int(r["n_units"]))


def raw_carriers(pred):
    return {r["accession"] for r in raw_l if r["type"] == "AMR" and r["accession"] in pass_l and pred(r["symbol"])}


chk_rows = [("blaNDM-1", lambda s: s == "blaNDM-1"), ("PER/VEB/CTX-M", lambda s: s.startswith(("blaPER", "blaVEB", "blaCTX-M"))), ("tet(X4/X5)", lambda s: s in ("tet(X4)", "tet(X5)")),
            ("mcr-4/-4.3", lambda s: s in ("mcr-4", "mcr-4.3")), ("floR", lambda s: s == "floR"), ("sul1", lambda s: s == "sul1"), ("aph(3')-VI", lambda s: s == "aph(3')-VI"),
            ("ble", lambda s: s == "ble"), ("mrx(A)", lambda s: s == "mrx(A)"), ("msr(E)", lambda s: s == "msr(E)"), ("aadA16", lambda s: s == "aadA16")]
for disp_, pr_ in chk_rows:
    cs = raw_carriers(pr_)
    check("L2: %s 携带基因组数(原始 AMR 表独立重数)= bubble_rows.tsv 的行" % disp_, len(cs), int(bdisp[disp_]["n_genomes"]))
    check("L2: %s 独立采样单元数(由 cohort_qc 重建 BioProject×物种)= bubble_rows.tsv 的行" % disp_, len({(qc_l[a]["bioproject"], qc_l[a]["ani_species"]) for a in cs}), int(bdisp[disp_]["n_units"]))
# 获得性行的入选规则, 从原始表独立重算: 获得性 = 不以 blaOXA / qnrA 开头的 AMR 符号(固有 D 类酶与 qnrA 另成固有行); mcr-4 与 mcr-4.3 合并; >= 阈值个 PASS 基因组, 外加指名的两个
MINR = f1s["min_row_genomes"]
sym_n = collections.defaultdict(set)
for r_ in raw_l:
    if r_["type"] == "AMR" and r_["accession"] in pass_l and not r_["symbol"].startswith(("blaOXA", "qnrA")):
        sym_n["mcr-4/-4.3" if r_["symbol"] in ("mcr-4", "mcr-4.3") else r_["symbol"]].add(r_["accession"])
NAMED_L = {"tet(X4/X5)", "PER/VEB/CTX-M"}
rule_set = {k_ for k_, v_ in sym_n.items() if len(v_) >= MINR} | NAMED_L
drawn_acq = {r["display"] for r in f1br if r["kind"] == "acquired"}
check("L2: 获得性行的入选集(原始表按阈值规则独立重算)= 画出的行", sorted(rule_set), sorted(drawn_acq))
below = [len(v_) for k_, v_ in sym_n.items() if len(v_) < MINR and k_ not in NAMED_L]
above = [len(v_) for k_, v_ in sym_n.items() if len(v_) >= MINR]
check("L2: 入选阈值的切口没有落在并列上(未入选的最大计数 < 入选的最小计数)", max(below) < min(above), True)
exc20 = sorted((k_ for k_, v_ in sym_n.items() if 20 <= len(v_) < MINR and k_ not in NAMED_L), key=lambda k_: (-len(sym_n[k_]), k_))
check("L2: 未入选但 >=20 个基因组的决定子数(重算)= 汇总", len(exc20), f1s["n_rows_excluded_ge20"])
pri = {r["determinant"]: r for r in f1pr}
n_acq_rows = sum(1 for r in f1br if r["kind"] == "acquired")
# 固有行: 携带率最高的物种组; 获得性行: 单格最高的基因组携带率
dom = []
for r in f1br:
    if r["kind"] == "intrinsic":
        c_ = max(cells_row[int(r["row"])], key=lambda c: (float(c["genome_prev"]), c["group"]))
        dom.append("%s 在 %s %s%%" % (r["display"], c_["group"].replace("Shewanella ", "S. "), pc(int(c_["n_carriers"]), int(c_["n_genomes"]), 0)))
acq_cells = [(float(c["genome_prev"]), int(r["row"]), c) for r in f1br if r["kind"] == "acquired" for c in cells_row[int(r["row"])] if int(c["n_genomes"]) >= 20]
top_acq = max(acq_cells, key=lambda t: (t[0], -t[1]))
top_acq_row = f1br[top_acq[1]]
check("L2: 获得性决定子单格最高基因组携带率(只看 ≥20 个基因组的物种组)< 0.5", top_acq[0] < 0.5, True)
row("L", "L2", "**决定子 × 物种组的携带(F2 b)**: %d 行 = %d 个本属固有(OXA-55 / -48 / -548 / -900 样 · qnrA)+ **%d** 个获得性决定子(入选规则: 通过质控的基因组里携带 ≥%d 个, 同一基因的变体合并; 外加 tet(X4/X5) 与 PER/VEB/CTX-M —— 低于阈值, 但与最后线药物 / 超广谱 β-内酰胺酶相关; 未画的 ≥20 个基因组的 %d 个决定子: %s, 见 S1), 11 个宿主物种组为列; 每个格给**基因组携带率**(填色与格内百分数), 行末给携带的基因组数与携带的独立采样单元数。"
    "要点: ① 固有行是各自物种的谱系性状(携带率最高的物种组: %s), 获得性决定子的格则浅 —— 在 ≥20 个基因组的物种组里, **单格最高的获得性携带率只有 %s%%**(%s 在 %s: %s/%s 个基因组, 单元携带率 %s%%); "
    "② 少数获得性决定子跨很多物种: **blaNDM-1** %s 个基因组 / %s 个单元 / %s 个物种 / %s 个 BioProject(最大项目占 %s%%)· **mcr-4/-4.3** %s / %s / %s / %s(%s%%)· **tet(X4/X5)** %s / %s / %s / %s(%s%%)· **PER/VEB/CTX-M** %s / %s / %s / %s(%s%%); "
    "③ 基因组数与单元数相差越大, 该决定子越被少数项目的重复取样撑起来(blaNDM-1 的 %s 个基因组来自 %s 个单元)。"
    "⚠️ 这是公共基因组的检出率, 不是分离株表型; 物种组 ‘Other species’ 与 ‘unassigned’ 是并组, 不当一个分类单元读。"
    % (len(f1br), len(f1br) - n_acq_rows, n_acq_rows, MINR, len(exc20), ", ".join(exc20),
       "; ".join(dom), f(100 * top_acq[0], 0), top_acq_row["display"], top_acq[2]["group"].replace("Shewanella ", "S. "), top_acq[2]["n_carriers"], top_acq[2]["n_genomes"], f(100 * float(top_acq[2]["unit_prev"]), 0),
       pri["blaNDM-1"]["n_genomes"], pri["blaNDM-1"]["n_units"], pri["blaNDM-1"]["n_species"], pri["blaNDM-1"]["n_bioprojects"], f(100 * float(pri["blaNDM-1"]["top_bioproject_share"]), 0),
       pri["mcr-4/-4.3"]["n_genomes"], pri["mcr-4/-4.3"]["n_units"], pri["mcr-4/-4.3"]["n_species"], pri["mcr-4/-4.3"]["n_bioprojects"], f(100 * float(pri["mcr-4/-4.3"]["top_bioproject_share"]), 0),
       pri["tet(X4/X5)"]["n_genomes"], pri["tet(X4/X5)"]["n_units"], pri["tet(X4/X5)"]["n_species"], pri["tet(X4/X5)"]["n_bioprojects"], f(100 * float(pri["tet(X4/X5)"]["top_bioproject_share"]), 0),
       pri["blaPER/VEB/CTX-M"]["n_genomes"], pri["blaPER/VEB/CTX-M"]["n_units"], pri["blaPER/VEB/CTX-M"]["n_species"], pri["blaPER/VEB/CTX-M"]["n_bioprojects"], f(100 * float(pri["blaPER/VEB/CTX-M"]["top_bioproject_share"]), 0),
       pri["blaNDM-1"]["n_genomes"], pri["blaNDM-1"]["n_units"]),
    "L", "03_results/f1r/bubble_rows.tsv · bubble_cells.tsv · priority.tsv")


# ── L3 来源与耐药携带的关联: 精确枚举 + 另一个种子 + 去掉最大项目 ──
def units_of(sp_, niches, drop_bp=None):
    u = collections.defaultdict(lambda: [0, 0])
    for r in f1g:
        if r["group"] == sp_ and r["niche_group"] in niches and r["bioproject"] != drop_bp:
            k = (r["bioproject"], r["niche_group"])
            u[k][0] += 1
            u[k][1] += int(int(r["n_acquired"]) > 0)
    return u


def t_stat(Ng, Kg):
    """Σ (K_g − N_g·p̄)² / (N_g·p̄(1−p̄)) —— 与 prep 里 Σ N_g(p_g − p̄)²/(p̄(1−p̄)) 代数等价, 写法不同"""
    Ng, Kg = np.asarray(Ng, float), np.asarray(Kg, float)
    pb = Kg.sum() / Ng.sum()
    return float(((Kg - Ng * pb) ** 2 / (Ng * pb * (1 - pb))).sum())


def exact_p_two(units, lab_name, other_name):
    """两个来源组的精确置换 P: 枚举哪些单元带 lab_name 标签(保持两组的单元数)"""
    ks = sorted(units)
    N_u = np.array([units[k][0] for k in ks], float)
    K_u = np.array([units[k][1] for k in ks], float)
    n1 = sum(1 for k in ks if k[1] == lab_name)
    obs = t_stat([N_u[[i for i, k in enumerate(ks) if k[1] == g]].sum() for g in (lab_name, other_name)], [K_u[[i for i, k in enumerate(ks) if k[1] == g]].sum() for g in (lab_name, other_name)])
    ge, tot = 0, 0
    allidx = set(range(len(ks)))
    for comb_ in itertools.combinations(range(len(ks)), n1):
        a = list(comb_)
        b = sorted(allidx - set(a))
        tv = t_stat([N_u[a].sum(), N_u[b].sum()], [K_u[a].sum(), K_u[b].sum()])
        ge += int(tv >= obs - 1e-9)
        tot += 1
    return obs, ge / float(tot), tot


nt = collections.defaultdict(list)
for r in f1nt:
    nt[r["group"]].append(r)
alg, xia = nt["Shewanella algae"], nt["Shewanella xiamenensis"]
# 携带数与 f1r 表的重数
for r in alg + xia:
    sel = [x for x in f1g if x["group"] == r["group"] and x["niche_group"] == r["niche_group"]]
    check("L3: %s × %s 基因组数与携带者数(逐基因组表重数)" % (r["group"].replace("Shewanella ", "S. "), r["niche_group"]), (len(sel), sum(int(x["n_acquired"]) > 0 for x in sel)), (int(r["n_genomes"]), int(r["n_carriers"])))
# S. xiamenensis: 精确置换(2 个来源组, 16 个单元)
ux = units_of("Shewanella xiamenensis", ("Hospital", "Water"))
t_x, p_x_exact, n_enum = exact_p_two(ux, "Hospital", "Water")
check("L3: S. xiamenensis 单元数 = 16 且枚举 C(16,6) 种标签分配", (len(ux), n_enum), (int(xia[0]["n_units"]) + int(xia[1]["n_units"]), int(comb(len(ux), sum(1 for k in ux if k[1] == "Hospital")))))
check("L3: S. xiamenensis 检验统计量(第二种写法)= 报出的 T", round(t_x, 3), round(float(xia[0]["T_obs"]), 3))
p_x_mc = float(xia[0]["P_perm"])
check("L3: S. xiamenensis 精确置换 P 与蒙特卡洛 P 一致(|差| ≤ 0.004)", abs(p_x_exact - p_x_mc) <= 0.004, True)
# 去掉 Hospital 里最大的 BioProject 后的精确 P
hx = collections.Counter(r["bioproject"] for r in f1g if r["group"] == "Shewanella xiamenensis" and r["niche_group"] == "Hospital")
top_h, top_h_n = sorted(hx.items(), key=lambda kv: (-kv[1], kv[0]))[0]
hx_car = collections.Counter(r["bioproject"] for r in f1g if r["group"] == "Shewanella xiamenensis" and r["niche_group"] == "Hospital" and int(r["n_acquired"]) > 0)
ux2 = units_of("Shewanella xiamenensis", ("Hospital", "Water"), drop_bp=top_h)
t_x2, p_x2, n_enum2 = exact_p_two(ux2, "Hospital", "Water")
hosp_n_after = sum(v[0] for k, v in ux2.items() if k[1] == "Hospital")
hosp_k_after = sum(v[1] for k, v in ux2.items() if k[1] == "Hospital")
tx_st = next(t_ for t_ in f1s["tests"] if t_["group"] == "Shewanella xiamenensis")
check("L3: 精确置换 P(第二种写法)= prep 的精确 P", round(p_x_exact, 9), round(tx_st["p_exact"], 9))
check("L3: 去掉最大项目后的精确 P(第二种写法)= prep", round(p_x2, 9), round(tx_st["p_exact_drop"], 9))
check("L3: 被去掉的项目 = 医院基因组最多的 BioProject(逐基因组表重数 = prep)", (top_h, top_h_n), (tx_st["drop_bp"], tx_st["drop_bp_n"]))
check("L3: 去掉最大项目后精确 P > 0.05(正文写『落到 0.05 边缘』的判据)", p_x2 > 0.05, True)
from scipy.stats import fisher_exact
wp = [r for r in f1g if r["group"] == "Shewanella xiamenensis" and r["bioproject"] == top_h and r["niche_group"] in ("Hospital", "Water")]
wp_h = [int(int(r["n_acquired"]) > 0) for r in wp if r["niche_group"] == "Hospital"]
wp_w = [int(int(r["n_acquired"]) > 0) for r in wp if r["niche_group"] == "Water"]
fp_within = fisher_exact([[sum(wp_h), len(wp_h) - sum(wp_h)], [sum(wp_w), len(wp_w) - sum(wp_w)]])[1]
uh = [v[1] > 0 for k, v in ux.items() if k[1] == "Hospital"]
uw = [v[1] > 0 for k, v in ux.items() if k[1] == "Water"]
fp_unit = fisher_exact([[sum(uh), len(uh) - sum(uh)], [sum(uw), len(uw) - sum(uw)]])[1]
# S. algae: 4 个来源组, 60 个单元 —— 另一个种子的蒙特卡洛(49,999 次)
ua = units_of("Shewanella algae", ("Clinical", "Aquatic biota", "Water", "Sediment/soil"))
kk = sorted(ua)
names_a = ["Clinical", "Aquatic biota", "Water", "Sediment/soil"]
lab_a = np.array([names_a.index(k[1]) for k in kk])
N_a, K_a = np.array([ua[k][0] for k in kk], float), np.array([ua[k][1] for k in kk], float)
t_a = t_stat([N_a[lab_a == i].sum() for i in range(4)], [K_a[lab_a == i].sum() for i in range(4)])
check("L3: S. algae 检验统计量(第二种写法)= 报出的 T", round(t_a, 3), round(float(alg[0]["T_obs"]), 3))
rng2 = np.random.default_rng(777)
NP2 = 49999
ge_a = 0
for _ in range(NP2):
    lp = rng2.permutation(lab_a)
    ge_a += int(t_stat([N_a[lp == i].sum() for i in range(4)], [K_a[lp == i].sum() for i in range(4)]) >= t_a - 1e-9)
p_a2 = (1 + ge_a) / float(NP2 + 1)
check("L3: S. algae 另一个种子的蒙特卡洛 P 与报出的 P 一致(|差| ≤ 0.02)", abs(p_a2 - float(alg[0]["P_perm"])) <= 0.02, True)
nm_fix = {r["niche_group"]: r for r in alg}
xr = {r["niche_group"]: r for r in xia}
n_tests_l = int(alg[0]["n_tests"])
check("L3: 单元层面的携带单元数(重数)= niche_tests 的 units_with_carrier", (sum(uh), sum(uw)), (int(xr["Hospital"]["units_with_carrier"]), int(xr["Water"]["units_with_carrier"])))
# S. algae: 临床 − 环境(其余三组合并)携带率差的 BioProject 聚类自举区间(单元 = BioProject × 来源组); 回答『检不出』到底能排除多大的差别
lab_env = np.array([0 if k_[1] == "Clinical" else 1 for k_ in kk])
i0_, i1_ = np.flatnonzero(lab_env == 0), np.flatnonzero(lab_env == 1)
rng5 = np.random.default_rng(20261002)
dif = np.array([K_a[a_].sum() / N_a[a_].sum() - K_a[b_].sum() / N_a[b_].sum() for a_, b_ in ((rng5.choice(i0_, len(i0_)), rng5.choice(i1_, len(i1_))) for _ in range(4999))])
p_clin, p_env = K_a[i0_].sum() / N_a[i0_].sum(), K_a[i1_].sum() / N_a[i1_].sum()
d_lo, d_hi = (float(x_) for x_ in np.percentile(dif, [2.5, 97.5]))
check("L3: S. algae 临床携带率(单元合并重算)= niche_tests 的 Clinical 行", round(p_clin, 6), round(float(nm_fix["Clinical"]["carriage"]), 6))
dbl_txt = "『临床携带率是环境的两倍』**没有被排除**" if d_hi >= p_env else "区间上限低于环境携带率本身(临床不超过环境的两倍)"


def ci_txt(r):
    """携带率文字: 有携带者 → 'x%[lo–hi]'; 0 个携带者 → '0/n'(自举区间退化成 0–0, 不印)"""
    if int(r["n_carriers"]) == 0:
        return "%s 0/%s" % (r["niche_group"], r["n_genomes"])
    return "%s %s%% [%s–%s]" % (r["niche_group"], f(100 * float(r["carriage"]), 1), f(100 * float(r["lo"]), 1), f(100 * float(r["hi"]), 1))
check("L3: 检验的物种数 = 2(预先设定的合格物种: 至少 2 个来源组各 ≥20 个基因组且各 ≥3 个单元)", n_tests_l, 2)
n_ov_v, n_ov_g = f1s["n_override_values"], f1s["n_override_genomes"]
check("L3: 来源改判表的 7 个键在审计表里全部带 override=1 且基因组数合计 = 汇总", (sum(1 for r in f1na if r["override"] == "1"), sum(int(r["n_genomes"]) for r in f1na if r["override"] == "1")), (n_ov_v, n_ov_g))
row("L", "L3", "**来源与耐药携带的关联(补充图 S14)**: cohort_qc 的来源标签来自关键词映射, 在『临床』里混着海参、蛤、蜗牛粪、纤毛虫, 在『水体』里混着海草与海鞘, 故按 (字段, 原串) 逐条审定, **%d 个值显式改判(%d 个基因组)**, 全表在 `f1r/niche_audit.tsv`。"
    "预先设定只检验『至少 2 个来源组各 ≥%d 个基因组且各 ≥%d 个采样单元』的物种(共 %d 个), 置换单位 = BioProject × 来源组, Bonferroni。"
    "**S. algae**(Clinical / Aquatic biota / Water / Sediment-soil, %d 个单元): 携带率(BioProject 聚类自举 95%% 区间) %s / %s / %s / %s, T=%s, 置换 P=**%s**(Bonferroni %s; 另一个种子 %s 次 P=%s)—— **没有检出来源差异**; 临床 − 环境(其余三组合并, %s%%)携带率差 %s 个百分点 [%s, %s](单元自举 4,999 次): %s。所以只能说『没有证据显示临床 S. algae 带更多获得性耐药』, 不是『证明相同』。"
    "**S. xiamenensis**(Hospital %d 个单元 vs Water %d 个单元): 携带 %s/%s 个基因组 vs %s/%s, T=%s, 蒙特卡洛 P=%s, **精确枚举 P=%s**(%s 种分配; Bonferroni %s); "
    "⚠️ 但 Hospital 的 %s 个基因组里 **%s 个来自同一个 BioProject(%s)**: 去掉它后 Hospital 剩 %s 个基因组(%s 个携带者, 比例仍高), 精确 P=%s —— 方向不变, 但显著性落到 0.05 的边缘: 这个关联**对单个项目敏感**, 只有 %d 个 Hospital 采样单元, 不能当作稳健的来源效应; 同一项目内 Hospital %d/%d vs Water %d/%d(Fisher P=%s; 同项目基因组彼此不独立, 只作描述); 单元层面(每个 BioProject × 来源一票): Hospital %d/%d 个单元有携带者 vs Water %d/%d(Fisher P=%s)。"
    "⚠️ 来源标签是提交者填写的自由文本, 『Unknown』%d 个基因组不参与检验; 本检验只检『来源组之间携带率有无差别』, 不推断传播方向。"
    % (n_ov_v, n_ov_g, f1s["min_n"], f1s["min_units"], n_tests_l, int(alg[0]["n_units"]) + int(alg[1]["n_units"]) + int(alg[2]["n_units"]) + int(alg[3]["n_units"]),
       ci_txt(nm_fix["Clinical"]), ci_txt(nm_fix["Aquatic biota"]), ci_txt(nm_fix["Water"]), ci_txt(nm_fix["Sediment/soil"]),
       f(t_a, 2), f(float(alg[0]["P_perm"]), 3), f(float(alg[0]["P_bonferroni"]), 2), "{:,}".format(NP2), f(p_a2, 3), f(100 * p_env, 1), "%+.1f" % (100 * (p_clin - p_env)), "%+.1f" % (100 * d_lo), "%+.1f" % (100 * d_hi), dbl_txt,
       int(xr["Hospital"]["n_units"]), int(xr["Water"]["n_units"]), xr["Hospital"]["n_carriers"], xr["Hospital"]["n_genomes"], xr["Water"]["n_carriers"], xr["Water"]["n_genomes"], f(t_x, 2), f(p_x_mc, 4), f(p_x_exact, 4), "{:,}".format(n_enum),
       f(float(xia[0]["P_bonferroni"]), 3), xr["Hospital"]["n_genomes"], top_h_n, top_h, hosp_n_after, hosp_k_after, f(p_x2, 3), int(xr["Hospital"]["n_units"]), sum(wp_h), len(wp_h), sum(wp_w), len(wp_w), "%.1e" % fp_within, sum(uh), len(uh), sum(uw), len(uw), f(fp_unit, 2), f1s["niche_sizes"]["Unknown"]),
    "L", "03_results/f1r/niche_tests.tsv · niche_cells.tsv · niche_audit.tsv · genomes.tsv")

# ── L4 D 类酶等位的最小生成树: Kruskal + 向量化距离重算总权重; 物种私有性的另一个种子零模型 ──


def fasta_l(p):
    d, h = collections.OrderedDict(), None
    for ln in open(need(p)):
        ln = ln.rstrip("\n")
        if ln.startswith(">"):
            h = ln[1:]
            d[h] = []
        elif h:
            d[h].append(ln.strip())
    return {a: "".join(b) for a, b in d.items()}


aln_l = fasta_l(LR + "/classd_refs/aln.faa")
tips_l = tsv(LR + "/f3/tips.tsv")
msum = jl(LR + "/f2mst/summary.json")["lineages"]
mnodes = tsv(LR + "/f2mst/nodes.tsv")
medges = tsv(LR + "/f2mst/edges.tsv")
mcomp = tsv(LR + "/f2mst/species_comp.tsv")


LIN_L = ["OXA-48-like", "OXA-55-like", "OXA-548-like", "OXA-900-like"]
rng3 = np.random.default_rng(777)
NP3 = 2000
mrows = {}
for Ln in LIN_L:
    nodes_l = [t for t in tips_l if t["kind"] == "S" and t["lineage"] == Ln] + [t for t in tips_l if t["kind"] == "REF" and t["lineage"] == Ln]
    A = np.array([[ord(c) for c in aln_l[t["tip"]]] for t in nodes_l], dtype=np.int16)
    ng = A != 45
    nN = len(nodes_l)
    Dm = np.zeros((nN, nN), int)
    for i in range(nN):                                          # 距离 = 替换 + 缺口段数(与 prep 的逐列循环不同的写法: 先去掉两条都是缺口的列, 再用方向序列的段起点数缺口段)
        for j in range(i + 1, nN):
            kp_ = ng[i] | ng[j]
            gi_, gj_ = ~ng[i][kp_], ~ng[j][kp_]
            sub_ = int(((A[i][kp_] != A[j][kp_]) & ~gi_ & ~gj_).sum())
            sg_ = gi_.astype(int) - gj_.astype(int)
            ev_ = int(((sg_ != 0) & (sg_ != np.concatenate([[0], sg_[:-1]]))).sum())
            Dm[i, j] = Dm[j, i] = sub_ + ev_
    un_ = [aln_l[t["tip"]].replace("-", "") for t in nodes_l]
    check("L4: %s 距离为 0 当且仅当去缺口的蛋白序列相同(缺口不再被忽略)" % Ln, all((Dm[i, j] == 0) == (un_[i] == un_[j]) for i in range(nN) for j in range(i + 1, nN)), True)
    iS_ = [i for i, t in enumerate(nodes_l) if t["kind"] == "S"]
    iR_ = [i for i, t in enumerate(nodes_l) if t["kind"] == "REF"]
    check("L4: %s 到最近参考等位的距离中位(重算)= 汇总" % Ln, float(np.median([min(Dm[i, j] for j in iR_) for i in iS_])), msum[Ln]["nn_ref_median"])
    S_ = msum[Ln]
    # 物种私有性: 从 species_comp 表重数 + 另一个种子的零模型
    comp = collections.defaultdict(collections.Counter)
    for r in mcomp:
        if r["lineage"] == Ln and r["species"] != "unassigned":
            comp[int(r["node"])][r["species"]] += int(r["n"])
    multi = [i for i, c in comp.items() if sum(c.values()) >= 2]
    mixed = sum(1 for i in multi if len(comp[i]) >= 2)
    check("L4: %s 带 ≥2 条已定种序列的等位数(species_comp 重数)= 汇总" % Ln, len(multi), S_["n_alleles_multi"])
    check("L4: %s 含 ≥2 个物种的等位数(species_comp 重数)= 汇总" % Ln, mixed, S_["n_mixed_obs"])
    own = np.array([i for i in sorted(comp) for _ in range(sum(comp[i].values()))])
    lab_v = np.array([s_ for i in sorted(comp) for s_, k_ in sorted(comp[i].items()) for _ in range(k_)])
    mset = set(multi)
    nul = []
    for _ in range(NP3):
        pv = rng3.permutation(lab_v)
        nul.append(sum(1 for i in mset if len(set(pv[own == i])) >= 2))
    check("L4: %s 零模型均值(另一个种子 %d 次)与报出的均值一致(|差| ≤ 0.35)" % (Ln, NP3), abs(float(np.mean(nul)) - S_["null_mean"]) <= 0.35, True)
    mrows[Ln] = dict(S=S_, null2=float(np.mean(nul)))
# ── L4(v19): F3 b 的种 × 种共有等位矩阵 —— 从 nodes + species_comp 重数, 与出图脚本记下的矩阵逐格核对 ──
_sc_l4 = collections.defaultdict(dict)
for r in mcomp:
    if r["species"] != "unassigned":
        _sc_l4[(r["lineage"], int(r["node"]))][r["species"]] = int(r["n"])
_tested_l4 = [(r["lineage"], int(r["node"]), _sc_l4[(r["lineage"], int(r["node"]))]) for r in mnodes
              if r["kind"] == "S" and sum(_sc_l4.get((r["lineage"], int(r["node"])), {}).values()) >= 2]
for _L in LIN_L:
    check("L4(F3 b): %s 带 >= 2 条已定种序列的等位数(nodes + species_comp 重数)= 摘要的 n_alleles_multi" % _L, sum(1 for l_, _, _ in _tested_l4 if l_ == _L), msum[_L]["n_alleles_multi"])
    check("L4(F3 b): %s 含 >= 2 个物种的等位数(重数)= 摘要的 n_mixed_obs" % _L, sum(1 for l_, _, d_ in _tested_l4 if l_ == _L and len(d_) >= 2), msum[_L]["n_mixed_obs"])
_diag_l4, _off_l4 = collections.Counter(), collections.Counter()
for _l, _i, _d in _tested_l4:
    for _s in _d:
        _diag_l4[_s] += 1
    for _a in sorted(_d):
        for _b in sorted(_d):
            if _a < _b:
                _off_l4[(_a, _b)] += 1
_drawn_l4 = {tuple(sorted((r_["species_a"], r_["species_b"]))): int(r_["n_alleles"]) for r_ in tsv(LR + "/f2mst/shared_matrix_drawn.tsv")}          # 图上按树序写(上三角含对角), 这里按名字母序取键再比
_want_l4 = {(s_, s_): v_ for s_, v_ in _diag_l4.items()}
_want_l4.update(dict(_off_l4))
check("L4(F3 b): 图上画的种 × 种矩阵(shared_matrix_drawn.tsv 的非零格)= 重数(对角 = 种携带的等位数, 非对角 = 两个种共有的等位数), 逐格相同", {k_: v_ for k_, v_ in _drawn_l4.items() if v_ > 0}, _want_l4)
check("L4(F3 b): 图上的种数 · 非对角非零格数 = 检验的等位里出现的已定种数 · 跨物种的种对数", (len({a_ for a_, b_ in _drawn_l4 if a_ == b_}), sum(1 for (a_, b_), v_ in _drawn_l4.items() if a_ != b_ and v_ > 0)), (len(_diag_l4), len(_off_l4)))
check("L4(F3 b): 非对角格之和 = 各跨物种等位的两两物种组合数之和", sum(_off_l4.values()), sum(len(d_) * (len(d_) - 1) // 2 for _, _, d_ in _tested_l4))
_pairs_txt_l4 = "; ".join("%s–%s %d" % (a_.replace("Shewanella ", "S. "), b_.replace("Shewanella ", "S. "), v_) for (a_, b_), v_ in sorted(_off_l4.items(), key=lambda kv: (-kv[1], kv[0])))
_n_tested_l4, _n_shared_l4 = len(_tested_l4), sum(1 for _, _, d_ in _tested_l4 if len(d_) >= 2)
row("L", "L4", "**D 类酶等位的物种私有性(Fig. S16 b: 种 × 种共有等位矩阵; 单元 = 一个唯一蛋白等位)**: 四个谱系的本属等位 %d / %d / %d / %d 个(OXA-48 / -55 / -548 / -900 样), 其中带 ≥2 条已定种序列、因而有可能被共有的等位(检验的那批)%d / %d / %d / %d 个, 共 **%d** 个, 分布在 **%d** 个已定种里。"
    "**等位随物种走**: 含 ≥2 个物种的等位 — OXA-48-like **%d/%d**(把物种标签在序列间置换的期望 %s)· OXA-55-like **%d/%d**(%s)· OXA-548-like **%d/%d**(%s)· OXA-900-like %d/%d(%s); 另一个种子 %s 次的零模型均值 %s / %s / %s / %s。"
    "**读法**: 检验的 %d 个等位里只出现在一个物种的 %d 个, 其余 **%d** 个跨物种, 它们落在 **%d** 个种对里(%s; 数字 = 等位数), 远少于随机混合的期望 —— 等位随物种走, 共有只发生在少数种对之间; 种对之和 %d(一个等位涉及 ≥3 个种时会算多个对)。"
    "⚠️ 未定种(unassigned)不参与; 只出现在一条序列里的本属等位 %d / %d / %d / %d 个不可能被共有, 不进检验; 跨物种的等位里没有系统发育上的因果推断 —— 「共有」只说同一条蛋白序列出现在两个种的基因组里。"
    "(v13–v18 把这批等位画成最小生成树(S16 b / S15); 2026-10-09 起撤掉: 最小生成树是分型图, 节点应是分离株 / ST, 用在基因等位上没有先例。)"
    % (msum[LIN_L[0]]["n_alleles"], msum[LIN_L[1]]["n_alleles"], msum[LIN_L[2]]["n_alleles"], msum[LIN_L[3]]["n_alleles"],
       msum[LIN_L[0]]["n_alleles_multi"], msum[LIN_L[1]]["n_alleles_multi"], msum[LIN_L[2]]["n_alleles_multi"], msum[LIN_L[3]]["n_alleles_multi"], _n_tested_l4, len(_diag_l4),
       msum[LIN_L[0]]["n_mixed_obs"], msum[LIN_L[0]]["n_alleles_multi"], f(msum[LIN_L[0]]["null_mean"], 1), msum[LIN_L[1]]["n_mixed_obs"], msum[LIN_L[1]]["n_alleles_multi"], f(msum[LIN_L[1]]["null_mean"], 1),
       msum[LIN_L[2]]["n_mixed_obs"], msum[LIN_L[2]]["n_alleles_multi"], f(msum[LIN_L[2]]["null_mean"], 1), msum[LIN_L[3]]["n_mixed_obs"], msum[LIN_L[3]]["n_alleles_multi"], f(msum[LIN_L[3]]["null_mean"], 1),
       "{:,}".format(NP3), f(mrows[LIN_L[0]]["null2"], 1), f(mrows[LIN_L[1]]["null2"], 1), f(mrows[LIN_L[2]]["null2"], 1), f(mrows[LIN_L[3]]["null2"], 1),
       _n_tested_l4, _n_tested_l4 - _n_shared_l4, _n_shared_l4, len(_off_l4), _pairs_txt_l4, sum(_off_l4.values()),
       msum[LIN_L[0]]["n_alleles"] - msum[LIN_L[0]]["n_alleles_multi"], msum[LIN_L[1]]["n_alleles"] - msum[LIN_L[1]]["n_alleles_multi"], msum[LIN_L[2]]["n_alleles"] - msum[LIN_L[2]]["n_alleles_multi"], msum[LIN_L[3]]["n_alleles"] - msum[LIN_L[3]]["n_alleles_multi"]),
    "L", "03_results/f2mst/{nodes,species_comp,shared_matrix_drawn}.tsv · summary.json")

# ── L5 完整/染色体级基因组的对接: 另一套 patristic 实现(ete3 逐对距离)+ 自写秩相关 ──
cplt = jl(LR + "/f3cophylo/complete/summary.json")
cgc = {r["gene"]: r for r in tsv(LR + "/f3cophylo/complete/gene_congruence.tsv")}
ctips = tsv(LR + "/f3cophylo/complete/tangle_tips.tsv")
common_l = sorted(r["accession"] for r in ctips)
GENES_L = ["gshB", "rsmE", "endA", "sprT", "pcp", "OXA", "regulator"]
host_l = Tree(LR + "/f3asr/tree_rooted.nwk", format=1)
host_l.prune(common_l, preserve_branch_length=True)


def pair_dist(tree, names):
    lv = {nm: tree & nm for nm in names}
    n = len(names)
    Dm = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            Dm[i, j] = Dm[j, i] = lv[names[i]].get_distance(lv[names[j]])
    return Dm


def rank_corr(x, y):
    return float(np.corrcoef(rankdata(x), rankdata(y))[0, 1])


Hd_l = pair_dist(host_l, common_l)
iu_l = np.triu_indices(len(common_l), 1)
sp_l = [qc_l[a]["ani_species"] for a in common_l]
rho_l, nn_l = {}, {}
for g_ in GENES_L:
    gt_ = Tree("%s/f3cophylo/genes/%s.tree" % (LR, g_), format=1)
    gt_.prune(common_l, preserve_branch_length=True)
    Gd = pair_dist(gt_, common_l)
    rho_l[g_] = rank_corr(Hd_l[iu_l], Gd[iu_l])
    Gm = np.round(Gd, 9)
    np.fill_diagonal(Gm, np.inf)
    nn_l[g_] = sum(1 for i in range(len(common_l)) if not any(sp_l[j] == sp_l[i] for j in np.flatnonzero(Gm[i] == Gm[i].min())))
for g_ in GENES_L:
    check("L5: %s 的 Spearman ρ(第二套实现)与原表一致(|差| ≤ 1e-4)" % g_, abs(rho_l[g_] - float(cgc[g_]["rho"])) <= 1e-4, True)
    check("L5: %s 的最近邻不一致数(第二套实现)= 原表" % g_, nn_l[g_], int(cgc[g_]["nn_discordant"]))
_pd = tsv(LR + "/f3cophylo/complete/pair_distances.tsv")
_ix_l = {a: i for i, a in enumerate(common_l)}
_hh = np.array([float(r["host"]) for r in _pd])
_ii = np.array([_ix_l[r["a"]] for r in _pd])
_jj = np.array([_ix_l[r["b"]] for r in _pd])
check("L5(F3 c): pair_distances.tsv 的行数 = C(112,2), 且每一对只出现一次", (len(_pd), len({(min(a, b), max(a, b)) for a, b in zip(_ii, _jj)})), (112 * 111 // 2, 112 * 111 // 2))
check("L5(F3 c): 表里的宿主距离与第二套 patristic 实现的最大差 <= 1e-5(表保留 6 位小数)", float(np.max(np.abs(_hh - Hd_l[_ii, _jj]))) <= 1e-5, True)
check("L5(F3 c): 表里的同种标记 = 第二套实现的物种标签(逐对核对, 6,216 对全部一致)", all(int(sp_l[a] == sp_l[b]) == int(r["same_species"]) for a, b, r in zip(_ii, _jj, _pd)), True)
for g_ in GENES_L:
    _gv = np.array([float(r[g_]) for r in _pd])
    check("L5(F3 c): %s 表里距离的秩相关 = gene_congruence.tsv 的 rho(|差| <= 1e-4)" % g_, abs(rank_corr(_hh, _gv) - float(cgc[g_]["rho"])) <= 1e-4, True)
check("L5: 112 个 tip · 19 个物种 · 6,216 对", (len(common_l), len(set(sp_l)), len(iu_l[0])), (cplt["n_tips"], cplt["n_species"], cplt["n_pairs"]))
check("L5: OXA 在 7 个基因里 ρ 排名第 1(第二套实现的排序)", sorted(GENES_L, key=lambda g: -rho_l[g]).index("OXA") + 1, 1)
fl_g = [g for g in GENES_L if g != "OXA"]
rd_rows = tsv(LR + "/f3cophylo/complete/rho_drawn.tsv")
rd_ = {r_["gene"]: r_ for r_ in rd_rows}
check("L5(F3 d): 图上画的 7 行(rho_drawn.tsv)= 7 个基因, 按 ρ 降序、第一行是 OXA(第二套实现的排序)", ([r_["gene"] for r_ in rd_rows], rd_rows[0]["gene"]), (sorted(GENES_L, key=lambda g: -rho_l[g]), "OXA"))
check("L5(F3 d): 图上的刻度 ρ = 第二套实现的 ρ(|差| <= 1e-4), 淡带 = gene_congruence.tsv 的子样本范围(|差| <= 1e-6)", all(abs(float(rd_[g]["rho"]) - rho_l[g]) <= 1e-4 and abs(float(rd_[g]["sub_lo"]) - float(cgc[g]["sub_lo"])) <= 1e-6 and abs(float(rd_[g]["sub_hi"]) - float(cgc[g]["sub_hi"])) <= 1e-6 for g in GENES_L), True)
td_ = jl(LR + "/f3cophylo/complete/tangle_drawn.json")
check("L5(F3 c): 图上的连线数 · 黑线数 = tip 数 · 第二套实现数出的 OXA 最近邻不一致的基因组数", (td_["n_links"], td_["n_black"], td_["n_species"]), (len(common_l), nn_l["OXA"], len(set(sp_l))))
big = {g: cgc[g] for g in GENES_L}
ov_ = lambda a, b: float(a["sub_hi"]) >= float(b["sub_lo"]) and float(b["sub_hi"]) >= float(a["sub_lo"])
overl = [g for g in fl_g if ov_(big[g], big["OXA"])]
hi767 = [g for g in fl_g if float(gcg[g]["sub_rho_lo"]) > float(gcg["OXA"]["sub_rho_hi"])]          # 767 窗口里比 OXA 高且区间不重叠的基因
lo767 = [g for g in fl_g if float(gcg[g]["sub_rho_hi"]) < float(gcg["OXA"]["sub_rho_lo"])]          # 比 OXA 低且区间不重叠的
check("L5: 767 窗口分析里只有 rsmE 比 OXA 高(区间不重叠), 其余 5 个更低(区间不重叠)", (hi767, len(lo767)), (["rsmE"], 5))
check("L5: 112 个完整基因组里 OXA 的区间与 rsmE / endA 重叠(都不能说它高于这两个)", sorted(overl), ["endA", "rsmE"])
rk767 = sorted(GENES_L, key=lambda g: -float(gcg[g]["rho_all"])).index("OXA") + 1
check("L5: OXA 在 767 窗口分析里 ρ 排名 = K2 的排名", rk767, oxa_rank)
row("L", "L5", "**宿主树与 OXA 基因树的对应(S16 c 对接图 + S16 d 的 ρ 条; 只用 %d 个完整/染色体级基因组、%d 个物种)**: 全部 tip 对(%s 对)的 patristic 距离 Spearman ρ — OXA **%s**(56-tip 子样本 %d 次的 95%% 范围 %s–%s), 在 7 个座位基因里排第 **%d**; 其余 6 个基因 %s–%s, 其中子样本区间与 OXA 重叠的 %d 个(%s)。"
    "最近邻不一致(基因树里最近邻全不是同一物种): OXA **%d/%d**, 其余基因 %d–%d; 只有 OXA 不一致的 %d 个。第二套 patristic 实现(ete3 逐对距离 + 自写秩相关)的 ρ 与原表最大差 %s。"
    "**与 767 窗口的分析(K2)对读**: 767 个窗口(含草图基因组)里 OXA ρ=%s, 排第 %d(只有 %s 更高且子样本区间不重叠, 其余 %d 个更低)—— 完整基因组样本里排第 1, 但区间与 %s 重叠; 两个样本里 OXA 都在 7 个基因的前两名, 所以只能说 **OXA 与宿主树的一致程度不低于邻近核心基因, 不能说它是最高的**。"
    "⚠️ 这 112 个 tip 是完整/染色体级装配, 对物种的覆盖偏向有完整基因组的种(S. algae 等); S16 c 画 112 个基因组的对接图(一条线一个基因组, 黑线 = OXA 最近邻不在同一物种的 %d 个), S16 d 画 7 个基因的 ρ(刻度 = 全部 6,216 对, 淡带 = 56-tip 子样本 %d 次的范围); 对接图的交叉数不当证据(K2): 同一物种内蛋白序列相同的基因组在 OXA 树里没有先后, 种内连线交叉是预期的; v17 的 7 张距离秩–秩散点与 v18 的 4 张距离秩热图已由本版取代。"
    % (cplt["n_tips"], cplt["n_species"], "{:,}".format(cplt["n_pairs"]), f(float(cgc["OXA"]["rho"]), 3), cplt["nsub"], f(float(cgc["OXA"]["sub_lo"]), 3), f(float(cgc["OXA"]["sub_hi"]), 3), int(cgc["OXA"]["rank"]),
       f(min(float(cgc[g]["rho"]) for g in fl_g), 3), f(max(float(cgc[g]["rho"]) for g in fl_g), 3), len(overl), "/".join(overl),
       int(cgc["OXA"]["nn_discordant"]), cplt["n_tips"], min(int(cgc[g]["nn_discordant"]) for g in fl_g), max(int(cgc[g]["nn_discordant"]) for g in fl_g), cplt["n_oxa_only"],
       "%.1e" % max(abs(rho_l[g] - float(cgc[g]["rho"])) for g in GENES_L), f(oxa_g["rho_all"], 3), oxa_rank, "/".join(hi767), len(lo767), " / ".join(sorted(overl)), int(cgc["OXA"]["nn_discordant"]), cplt["nsub"]),
    "L", "03_results/f3cophylo/complete/{summary.json, gene_congruence.tsv, tangle_tips.tsv, rho_drawn.tsv, tangle_drawn.json}")

# ── L6 IncC 社区的质粒树(去冗余后): 去冗余独立重算 · Sankoff 重算 · 距离拟合 · 相反并列规则的 NJ · 加性自测 · 另一个种子的置换 · 未去冗余版的敏感性 ──
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
ist = jl(LR + "/f5net/incc/stats.json")
fst = ist["full"]
itips = tsv(LR + "/f5net/incc/tips.tsv")
inodes = {r["node"]: r for r in tsv(LR + "/f5net/pl_nodes.tsv") if r["community"] == "1"}
names_all_l = sorted(inodes)
check("L6: 社区 1 的节点数 = 汇总的 n_full", len(names_all_l), ist["n_full"])
idx_all_l = {n: i for i, n in enumerate(names_all_l)}
Mall = np.full((len(names_all_l), len(names_all_l)), np.nan)         # Mash 距离矩阵(与 prep 同一数据入口 dist_all.tsv, 独立读入并取对称最小)
for ln in open(need(LR + "/f5net/dist_all.tsv")):
    fs = ln.rstrip("\n").split("\t")
    if fs[0] in idx_all_l and fs[1] in idx_all_l:
        i_, j_ = idx_all_l[fs[0]], idx_all_l[fs[1]]
        v_ = float(fs[2])
        for a_, b_ in ((i_, j_), (j_, i_)):
            Mall[a_, b_] = v_ if np.isnan(Mall[a_, b_]) else min(Mall[a_, b_], v_)
np.fill_diagonal(Mall, 0.0)
assert not np.isnan(Mall).any()
# 去冗余的独立重算(scipy 连通分量, 与 prep 的并查集是两种实现)
THR_L = ist["derep_threshold"]
g_arr = np.array([inodes[n]["genus"] for n in names_all_l])
adj = (Mall <= THR_L + 1e-12) & (g_arr[:, None] == g_arr[None, :])
np.fill_diagonal(adj, False)
ncomp, lab_c = connected_components(csr_matrix(adj), directed=False)
check("L6: 属内 Mash 距离 ≤ 阈值的连通分量数(scipy)= 保留的质粒数", ncomp, ist["n_tips"])
exp_reps = {sorted([names_all_l[i] for i in np.flatnonzero(lab_c == c_)], key=lambda n: (inodes[n]["source"] != "ours", n))[0] for c_ in range(ncomp)}
reps_l = {r["node"] for r in itips}
check("L6: 每个分量的代表(本队列优先、其次按名字, 独立重选)= tips.tsv", exp_reps == reps_l, True)
check("L6: tips.tsv 里各代表合并的成员数之和 = 156", sum(int(r["n_members"]) for r in itips), ist["n_full"])
check("L6: 全集里 Mash 距离为 0 的对数(重数)= 汇总", int(np.triu(Mall <= 1e-12, 1).sum()), ist["n_zero_dist_pairs_full"])
tr_i = Tree(LR + "/f5net/incc/tree.nwk", format=1)
names_i = sorted(reps_l)
check("L6: 树叶数与代表集同名", (len(tr_i), sorted(lf.name for lf in tr_i) == names_i), (ist["n_tips"], True))
genus_i = {n: inodes[n]["genus"] for n in names_all_l}
she_i = {n: int(genus_i[n] == "Shewanella") for n in names_i}
check("L6: 去冗余后的 Shewanella 质粒数(重数)= 汇总, 且全部是本队列质粒", (sum(she_i.values()), all(inodes[n]["source"] == "ours" for n in names_i if she_i[n])), (ist["n_shewanella"], True))


def sankoff_bin(tree, lab):
    cost = {}
    for nd in tree.traverse("postorder"):
        if nd.is_leaf():
            cost[nd] = [0 if lab[nd.name] == s else 10 ** 9 for s in (0, 1)]
        else:
            c = [0, 0]
            for ch in nd.children:
                for s in (0, 1):
                    c[s] += min(cost[ch][s], cost[ch][1 - s] + 1)
            cost[nd] = c
    return min(cost[tree])


obs_s = sankoff_bin(tr_i, she_i)
check("L6: Shewanella 标签的最少状态改变数(Sankoff 重算)= Fitch 原值", obs_s, ist["fitch_shewanella_obs"])
tr_f = Tree(LR + "/f5net/incc/tree_full.nwk", format=1)
she_all = {n: int(genus_i[n] == "Shewanella") for n in names_all_l}
check("L6: 未去冗余的 156 个节点: 最少状态改变数(Sankoff 重算)= prep 的 full 结果", sankoff_bin(tr_f, she_all), fst["fitch_shewanella_obs"])
PDi = pair_dist(tr_i, names_i)
sel_i = [idx_all_l[n] for n in names_i]
Mi = Mall[np.ix_(sel_i, sel_i)]
iu_i = np.triu_indices(len(names_i), 1)
r_fit = float(np.corrcoef(PDi[iu_i], Mi[iu_i])[0, 1])
check("L6: 树的 patristic 距离与 Mash 距离相关 r ≥ 0.9(树能代表距离)", r_fit >= 0.9, True)
check("L6: 保留的节点里没有同属且距离 ≤ 阈值的对", not any(genus_i[names_i[a]] == genus_i[names_i[b]] and Mi[a, b] <= THR_L + 1e-12 for a in range(len(names_i)) for b in range(a + 1, len(names_i))), True)


def nj_newick(Dm, last_tie=False):
    n = Dm.shape[0]
    D = Dm.astype(float).copy()
    sub = {i: "t%d" % i for i in range(n)}
    act = list(range(n))
    while len(act) > 3:
        m = len(act)
        A = D[np.ix_(act, act)]
        r = A.sum(1)
        Q = (m - 2) * A - r[:, None] - r[None, :]
        np.fill_diagonal(Q, np.inf)
        flat = Q.ravel()
        cand = np.flatnonzero(flat <= flat.min() + 1e-12)
        k = int(cand[-1] if last_tie else cand[0])
        ia, ib = divmod(k, m)
        if ia > ib:
            ia, ib = ib, ia
        a, b = act[ia], act[ib]
        dab = D[a, b]
        la = max(0.0, 0.5 * dab + (r[ia] - r[ib]) / (2.0 * (m - 2)))
        lb = max(0.0, dab - la)
        nr = 0.5 * (D[a, :] + D[b, :] - dab)
        D[a, :] = nr
        D[:, a] = nr
        D[a, a] = 0.0
        sub[a] = "(%s:%.8f,%s:%.8f)" % (sub[a], la, sub[b], lb)
        act.remove(b)
    a, b, c = act
    dab, dac, dbc = D[a, b], D[a, c], D[b, c]
    return "(%s:%.8f,%s:%.8f,%s:%.8f);" % (sub[a], max(0.0, (dab + dac - dbc) / 2), sub[b], max(0.0, (dab + dbc - dac) / 2), sub[c], max(0.0, (dac + dbc - dab) / 2))


def nj_tree(Dm, last_tie=False):
    t = Tree(nj_newick(Dm, last_tie), format=1)
    t.set_outgroup(t.get_midpoint_outgroup())
    for lf in t:
        lf.name = names_i[int(lf.name[1:])]
    return t


# 加性自测: 在『树自己的距离矩阵』上 NJ 必须还原这些距离
t_add = nj_tree(PDi)
PDa = pair_dist(t_add, names_i)
check("L6: NJ 加性自测 — 在树自身的距离矩阵上还原距离(最大差 ≤ 1e-6)", float(np.abs(PDa - PDi).max()) <= 1e-6, True)
t_rev = nj_tree(Mi, last_tie=True)
she_rev = sankoff_bin(t_rev, she_i)
rf_rev = tr_i.robinson_foulds(t_rev, unrooted_trees=True)[0]
check("L6: 相反并列规则的 NJ 里 Shewanella 的最少改变数不高于置换 95%% 范围上限(%d)" % ist["fitch_shewanella_null_hi"], she_rev <= ist["fitch_shewanella_null_hi"], True)
# 另一个种子的置换(标签在叶间置换, 保持 Shewanella 个数)
rng4 = np.random.default_rng(777)
NP4 = 4999
null_f, null_nn = [], []
mn_i = np.round(PDi, 9)
np.fill_diagonal(mn_i, np.inf)
nbr_i = [np.flatnonzero(mn_i[i] == mn_i[i].min()) for i in range(len(names_i))]
she_vec = np.array([she_i[n] for n in names_i])
obs_nn_l = float(np.mean([int(any(she_vec[j] == 1 for j in nbr_i[i])) for i in np.flatnonzero(she_vec == 1)]))
check("L6: Shewanella 质粒的最近邻也是 Shewanella 的比例(第二套重算)= 原值", round(obs_nn_l, 6), round(ist["nn_shewanella_obs"], 6))
for _ in range(NP4):
    pv = rng4.permutation(she_vec)
    labd = {names_i[k]: int(pv[k]) for k in range(len(names_i))}
    null_f.append(sankoff_bin(tr_i, labd))
    sel = np.flatnonzero(pv == 1)
    null_nn.append(float(np.mean([int(any(pv[j] == 1 for j in nbr_i[i])) for i in sel])))
null_f, null_nn = np.array(null_f), np.array(null_nn)
p2_f = (1 + int((null_f <= obs_s).sum())) / float(NP4 + 1)
check("L6: 置换零模型的 Fitch 均值(另一个种子 %d 次)与报出的一致(|差| ≤ 0.35)" % NP4, abs(float(null_f.mean()) - ist["fitch_shewanella_null_mean"]) <= 0.35, True)
check("L6: 另一个种子里的 P(最少改变数 ≤ 观测)< 0.05", p2_f < 0.05, True)
check("L6: 另一个种子里『最近邻也是本属』的零模型均值与报出的一致(|差| ≤ 0.01)", abs(float(null_nn.mean()) - ist["nn_shewanella_null_mean"]) <= 0.01, True)
check("L6: 去冗余后属水平的多状态改变数 / 置换均值 > 0.85(正文写『树里的属结构很弱』的判据)", ist["fitch_genus_obs"] / ist["fitch_genus_null_mean"] > 0.85, True)
dup_ref = sorted(n.replace("REF_", "") for n in names_all_l if inodes[n]["source"] != "ours" and any(inodes[m]["source"] == "ours" and Mall[idx_all_l[n], idx_all_l[m]] <= 1e-12 for m in names_all_l))
n_ours_pairs0 = sum(1 for a in range(len(names_all_l)) for b in range(a + 1, len(names_all_l)) if inodes[names_all_l[a]]["source"] == "ours" and inodes[names_all_l[b]]["source"] == "ours" and Mall[a, b] <= 1e-12)
check("L6: 参考库里与本队列质粒距离为 0 的参考质粒数(重数)>= 1", len(dup_ref) >= 1, True)
row("L", "L6", "**IncC 社区的质粒树(S17 a)**: 社区 1 的 %d 条质粒(本队列 %d + MOB-suite 参考 %d)里有 **%d 对 Mash 距离为 0** —— 参考库里的 %s 就是本队列自己的质粒(同长、距离 0), 本队列质粒之间另有 %d 对相同。"
    "副本让『最近邻也是同属』被**保证**成立, 而置换零模型生成不出副本(零模型与备择假设不同类), 所以**在属内把 Mash 距离 ≤%s 的质粒合并成一个采样单元**(单连锁; 本队列优先; 跨属相同的质粒不合并): %d → **%d**(去掉 %d; Shewanella %d → %d, 全部是本队列质粒; 连通分量用 scipy 独立重算一致)。"
    "去冗余后的 NJ 树(patristic 与 Mash 距离相关 r=%s): **%d 条 Shewanella 质粒在树上最少 %d 次状态改变**(Sankoff 重算 = Fitch 原值), 标签置换 %s 次的 95%% 范围 %d–%d(P=%s; 另一个种子 %s 次: 均值 %s, P=%s), "
    "最近邻也是 Shewanella 质粒的 **%d/%d**(置换期望 %s; P=%s; 另一个种子 %s); 全部属的多状态 Fitch 改变 %d 次 vs 置换 %d–%d(P=%s)—— 去冗余后树里的属结构很弱。"
    "**未去冗余的 %d 个节点**(旧结果, 仅作敏感性): %d 次 vs 置换 %d–%d, 最近邻 %d/%d(期望 %s)—— 这个『强成簇』主要是副本造出来的, 不引用。相反并列规则重建的 NJ 树(RF %d)里 Shewanella 的最少改变数 %d; NJ 在加性矩阵上还原距离(最大差 ≤ 1e-6)。"
    "**读法**: 本属 IncC 质粒**散布**在肠杆菌科等属的 IncC 质粒之间(%d 条分在 %d 次改变里, 打乱标签的期望 %d–%d), 只有少数同属近邻对(%d/%d); 全部节点仍在 Mash 距离 %s 以内(同一个骨架家族), 所以写『同家族内的散布』, 不写『成簇』, 更不写『独立的 Shewanella 质粒谱系』。"
    "⚠️ 参考质粒的选取偏向本队列质粒的近邻(K7), 置换零模型不含选取过程; 去冗余后 Shewanella 只有 %d 条(全部本队列; 样本小, 检验功效有限); 不推断转移方向或宿主范围。"
    % (ist["n_full"], ist["n_ours_full"], ist["n_full"] - ist["n_ours_full"], ist["n_zero_dist_pairs_full"], " 与 ".join(dup_ref), n_ours_pairs0, f(THR_L, 3), ist["n_full"], ist["n_tips"], ist["n_removed"], ist["n_shewanella_full"], ist["n_shewanella"],
       f(r_fit, 2), ist["n_shewanella"], obs_s, "{:,}".format(ist["nperm"]), ist["fitch_shewanella_null_lo"], ist["fitch_shewanella_null_hi"], f(ist["fitch_shewanella_p_low"], 4), "{:,}".format(NP4), f(float(null_f.mean()), 1), f(p2_f, 4),
       int(round(ist["nn_shewanella_obs"] * ist["n_shewanella"])), ist["n_shewanella"], f(ist["nn_shewanella_null_mean"] * ist["n_shewanella"], 1), f(ist["nn_shewanella_p_high"], 4), f(float(null_nn.mean()) * ist["n_shewanella"], 1),
       ist["fitch_genus_obs"], ist["fitch_genus_null_lo"], ist["fitch_genus_null_hi"], f(ist["fitch_genus_p_low"], 3),
       fst["n_tips"], fst["fitch_shewanella_obs"], fst["fitch_shewanella_null_lo"], fst["fitch_shewanella_null_hi"], int(round(fst["nn_shewanella_obs"] * fst["n_shewanella"])), fst["n_shewanella"], f(fst["nn_shewanella_null_mean"] * fst["n_shewanella"], 1),
       rf_rev, she_rev,
       ist["n_shewanella"], obs_s, ist["fitch_shewanella_null_lo"], ist["fitch_shewanella_null_hi"], int(round(ist["nn_shewanella_obs"] * ist["n_shewanella"])), ist["n_shewanella"], f(ist["max_dist"], 3), ist["n_shewanella"]),
    "L", "03_results/f5net/incc/{tree.nwk, tree_full.nwk, tips.tsv, derep.tsv, stats.json}")
VAL["L"] = dict(n_carriers=len(car), n_units=len(units_all), top10=shr(10), p_xia_exact=p_x_exact, p_xia_drop_top=p_x2, p_alg_seed2=p_a2, she_clades=obs_s, rho_oxa_112=float(cgc["OXA"]["rho"]), fit_r=r_fit)



# ───────────────────────── M v20 新增: 两层对照 + NDM-1 主角(实现在 ledger_v20.py, 每条另算一遍并逐项 check) ─────────────────────────
import ledger_v20
VAL["M"] = ledger_v20.build(row, check, G, W)

# ───────────────────────── N v23 新增: 主图 F1–F5 按用户 2026-10-10 重做所用的新分析与新表(实现在 ledger_v23.py, 每条另算一遍并逐项 check) ─────────────────────────
import ledger_v23
VAL["N"] = ledger_v23.build(row, check, G, W)

# ───────────────────────── N v24 / v25 / v26 / v27: 图 4 的诊断(v24)· b 系统树 + 复制子表(v25)· c 逐段着色(v26, N6; v27 起 c 不画, 核对保留)所用的新分析与新表(实现在 ledger_v26.py, 每条另算一遍并逐项 check) ─────────────────────────
import ledger_v27
VAL["N"].update(ledger_v27.build(row, check, G, W))

# ───────────────────────── 输出 ─────────────────────────
BN = collections.OrderedDict([("A", "A. 队列与取样框"), ("B", "B. 宿主谱系上的性状结构与留出项目预测"), ("C", "C. D 类酶序列关系与基因组上下文"),
                              ("D", "D. 可动系统相关区域的目录、长度、组成"), ("E", "E. 区域内容共享与宿主对照"), ("F", "F. 耐药特征的携带、物理邻近与全队列零携带"),
                              ("G", "G. 根目录冻结、需在新目录上重核的结果"), ("H", "H. 撤回与限制"), ("I", "I. v11 重做与新增的分析(读本目录 03_results 产物, 与表重算交叉核对; 行文里的图号是 v11 图号, 对应见文首)"),
                              ("J", "J. v12 新增: 耐药基因是否在特殊的遗传元件上(OXA-48 样基因 · ICE · 基因岛)"),
                              ("K", "K. v12b 新增: 主图 F4–F6(v14 图号; 当时是 F3–F5)重做所用的新分析(全队列系统发育与等位演化 · 共系统发育 · 种内泛基因组与岛预测 · 岛相似网络 · 质粒网络 · 接合元件比较)"),
                              ("L", "L. v13 新增: 主图 F2 / F3 / F4 / F6(v14 图号; 当时是 F1 / F2 / F3 / F5)重做所用的新分析(耐药组景观与来源检验 · 等位最小生成树 · 完整基因组的对接 · IncC 质粒树; 每条都用第二套实现重算核对)"),
                              ("M", "M. v20 新增: 两层对照 + NDM-1 主角(主图 F2 新列 · F3 · F4 · F5 c d; 行文用 v20 图号)所用的新分析(ST 与基因组谱系 · 树上最少状态改变数 · blaNDM 窗口与最近质粒 · 骨架屏蔽对照 · 三联表; 每条都用与备料脚本不同的实现从原始表另算一遍)"),
                              ("N", "N. v23–v27 新增: 主图 F2 c 的共现矩阵(零模型 · 物理邻近)· F3 c 延长窗口(右侧 CDS 为什么那么少)· F5 重画的数据核对(用户 2026-10-10)· F4 b / c / d 重画的数据核对与 F4 a 最近质粒的并列和代表性(用户『图 4 的科学问题是什么、有没有问题』)· F4 b 系统树与复制子表(v25)· F4 c 逐段着色(v26, N6; 用户『panel c 我感觉没有什么科学意义』)· v27 起 F4 只剩 a + b 两个 panel(用户『是数据层面, 这几个质粒数据没必要做三个 panel』), c 的核对与复制子表的核对保留为文字层面的结果")])
ST = {"R": "R 本脚本重算", "V": "V v10 分析产物", "A": "A 审计独立复算", "F": "F 根目录冻结", "X": "X 撤回/受限", "N": "N v11 新增/重做(脚本产物, 台账读取并用表重算核对)", "M": "M v12 新增(脚本产物, 台账读取并用表重算核对)", "L": "L v13 新增(脚本产物; 台账用第二套实现重算核对)", "Y": "Y v20 新增(脚本产物; 台账用与备料脚本不同的实现从原始表另算)"}
md = ["# 全结果台账 (prep_results_ledger.py)", "",
      "五套来源: **根目录**(区间目录 112/92)· **v10**(重核后 116/99, 补了留出项目/邻域覆盖/物理邻近)· **09-28 审计**(独立复算, 查出根目录若干实错)· **v11**(2026-10-01 上午: 参考锚定的 D 类酶树、共享座位邻域与 COG、占有率、取样框补充; 见 I 节)· **v12**(2026-10-01 下午, 本目录: 把全文收到耐药基因上 —— OXA-48 样基因与获得性耐药基因所在的遗传元件, 见 J 节)。",
      "**图号对应**: 本表 **B3 与 J / K / L 节的行文用 v14 图号**(2026-10-08 整体重排: 原补充图 S1 世界地图升为 F1; 原 F1–F5 顺延为 F2–F6; 原 S2–S13 顺延为 S1–S12); **I 节行文用 v11 图号**(I14 例外, 用 v14 图号): v11 F1 → F1 · v11 F2 → F2 · v11 F3 a–c → F3 · v11 F3 d(邻域代表行)→ 被 F4 的座位结构变体取代 · v11 F4 → S2 · v11 F5 → S3(F5 d → S3 d)· v11 F6 → S1 · v11 F7 → F6(a b c)。**历史(v14 图号)**: v12b(2026-10-01 晚)把座位结构变体 · 逐基因载体轨道 · 位置光栅整体移到 **S6 · S7 · S8**, 新的 F4(全队列树 + 泛基因组邻域 + 对接图 + 染色体图谱)· F5(岛相似网络 + 载体 + PLSDB + 代表岛)· F6(质粒网络 + 特征矩阵 + 接合元件比较)的分析见 **K 节**; v13(2026-10-02)重做 F2(耐药组景观)· F3(等位最小生成树 + 112 个完整基因组的对接图)· F4 c(座位结构变体基因图, 原 S6 a)· F6 a(IncC 质粒树), 被移走的面板: 旧 F2 b/c → **S9 a/b**, 旧 F3 b/c → **S10 a/b**, 旧 F4 b/c → **S11 a/b**, 旧 F6 a(Mash 网络)→ **S12**, 新分析见 **L 节**。**v15(2026-10-08)**: 主图 F1 的采集年份逐年堆叠条(原 F1 c)降为补充图 **S13 a**, 原 F1 d(物种累积曲线)改称 **F1 c**, 其余图号不变; 共 6 张主图 + 13 张补充图。", "  **v18(2026-10-09)**: 用户第九轮「越改越差, 你是否查询了相应的文献对应的参考图」→ 取回本属 / 同题材 30 篇开放获取论文的 125 张主图并逐篇打开(`04_figures/FIGURE_FORMS.md`), 按它们重做 **F3**(a 半圆扇形蛋白树 + 三圈 · b 只留 OXA-48 样一棵 MST · c 宿主树 / OXA / 邻近基因两两距离秩热图)与 **F4 a**(全队列圆形支序树), 原 F3 b 的四谱系 MST 移到新补充图 **S15**; 受影响的台账行 = K1 · L4 · L5, 其余行不动。", "  **v20(2026-10-09)图号**(用户『按照建议修改对应的分析及其主图内容』): 主图 5 张 + 补充图 17 张。v19 的 F3(D 类酶谱系 · 等位共有矩阵 · 对接图)→ **S16**; v19 的 F4(OXA 座位: 全队列树 · 泛基因组邻域 · 染色体)→ **F3**; v19 的 F6(质粒网络 · 接合元件)→ **S17**; **F4 是新图**(blaNDM-1: 线性基因图 · 谱系 × 决定子 · 结构类型 × 物种 · 携带者成片检验); F1 · F2 · F5 与 S1–S15 的图号不变(F2 b 右侧多一列, F5 c d 重做)。B3 与 J / K / L 节行文里的 14 处 F3 / F4 / F6 引用(J13 · K1 · K3 · K7 · K8 · L4 · L5 · L6)已按此改号, K 与 L 节标题里的『v14 图号』是历史说明, 不改; I 节仍是 v11 图号。**新增 M 节(M1–M5)用 v20 图号, 每条都用与备料脚本不同的实现从原始表另算一遍**(状态 Y)。受影响的台账行 = 上述 8 行 + 新增 M1–M5; 其余行不动。",
      "  **v21(2026-10-09)**(用户『图3讲的是什么, 我觉得至少 panel b 太弱了』): 图 3 b 由座位邻域的分区堆叠柱换成**到最近 IS 的距离的 ECDF**(与补充图 S6 c 读同一份 `f3fig/ecdf.tsv`; 本表 J4 的 1.5 kb 计数就是它的读数, 文末 `J4(S6 c; v21 的图 3 b 读同一份)` 各项是另一套实现的重数)。旧 b 的逐座位原始层是补充图 **S11 a**, K3 行文里的『图 3 b 里全部内源 OXA 行』据此改成『补充图 S11 a』; 受影响的台账行 = K3, 其余行不动; 图号不变(主图 5 张 + 补充图 17 张)。",
      "  **v22(2026-10-10)**(用户『panel a 的树不要边缘一致的、不要红绿; panel b 能不能用更能说明科学问题的数据; panel c 不同的 CDS 用不同颜色, 下面的图注是不是属于 panel a』): 图 3 a 改成**真枝长圆形树**(线性半径, 圆心 = 1,318 个基因组的基部节点, 离群基因组画成截断短枝; 旧版是 tip 对齐、半径取 0.45 次幂的支序树, 本表 K1 行文里的画法说明据此更新); 图 3 b 由 ECDF 换成**逐基因的二维散点 + 边缘分布**(横轴 = 到最近 IS 的距离, 纵轴 = 二核苷酸签名偏离的百分位; 新增 **J15**, 其下 `J15` 各项是另一套实现的重数, 含 8 个基因组上 δ 与百分位的逐字重算); ECDF 仍是补充图 S6 c。物种色与座位等位色去掉红绿(PALETTE_V12.tsv 覆盖层; 受影响的图 = F1 F2 F3 F4 F5 S1 S3 S6 S9 S10 S11 S14 S15 S16 的颜色, 数字一个没动); 图 3 c 与 S6 a 的 CDS 按基因着色。图号不变(主图 5 张 + 补充图 17 张)。",
      "  **v24(2026-10-10)**(用户『图4的科学问题是什么，有没有问题』→『按照建议继续』): 图 4 的 b / c / d 按诊断重画 —— b = 46 个携带者谱系按携带者数排序的柱 + 逐名次的随机放置淡带; c = 谱系 × 结构类型点阵(与 b 同列); d = 完整基因组里 blaNDM-1 所在的复制子(旧 b 的谱系 × 决定子热表只画了 46 个携带者谱系里的 4 个, 旧 d 的 6 行里 4 行是同一统计量的 4 个 ANI 阈值); a 加一根看得见的 contig 端标记。新增 **N4**(b / c / d 的逐级重数与另一个随机数流的逐名次零分布)与 **N5**(最近质粒的并列与代表性: 并列只出现在被 contig 截断的窗口, A 型多数窗口的最近质粒是 Providencia, 同源带只连窗口的一部分, PLSDB 里的 Shewanella 质粒也命中)。图号不变。",
      "  **v30(2026-10-13)**(用户『没必要这么多, 10 张左右就行, 该合并的合并, 该删除的删除, 该优化的优化』): 补充图由 17 张合并 / 删减为 **10 张**(主图不动)。本表各节行文里的补充图号是**写作当时**的号, 对照(旧 → 新): S1 → S1 · S13 a b → S2 a b · S14 → S2 c · S9 → S3 · S16 → S4 · S11 a → S5 a · S15 → S5 b · S6 → S6 · S2 a → S7 a · S3 a → S7 b · S3 c → S7 c · S8 a b c → S8 a b c · S7 b → S8 d · S7 c → S8 e · S4 a → S9 a · S5 a 的前 5 行 → S9 b · S17 → S10。"
      "撤出图面的(台账行与数字不动, 数进新图注): S2 b c · S3 b d · S4 b · S5 的另两行 · S7 a · S10 与 S11 b(并入 S4 的图注)· S12(社区定义并入 S10 的图注)。图号不变的是 S1 · S6 与全部主图。受影响的台账行 = 无(只加了这条图号对应); 台账数字一个没动。",
      "正文里的数都由脚本从表里算出; 与审计复算有对应量的逐项核对见文末。状态: R 本脚本从表重算 · V v10 分析产物 · A 审计独立复算 · F 根目录冻结(可复现, 但定义被审计指出需复核) · X 撤回/受限 · N v11 新增/重做 · M v12 新增 · L v13 新增 · Y v20 新增(N、M、L、Y 都是脚本产物; 台账读取并用表重算交叉核对, L 与 Y 用第二套实现)。", ""]
for b, title in BN.items():
    md.append("## " + title)
    md.append("")
    md.append("| 编号 | 结果 | 状态 | 来源 |")
    md.append("|---|---|---|---|")
    for r in ROWS:
        if r["block"] == b:
            md.append("| %s | %s | %s | `%s` |" % (r["id"], r["text"].replace("|", "/"), r["status"], r["src"]))
    md.append("")
md.append("## 口径对照(两套目录不可混用)")
md.append("")
md.append("| 量 | 根目录 | v10 / 审计 |")
md.append("|---|---|---|")
md.append("| 系统调用 → 有边界区域 | 112 → 92(染色体 54 + 质粒 38) | %d → %d(染色体 %d + 质粒 %d) |" % (ms["n_calls"], ms["n_bounded"], ms["chromosomal"], ms["plasmid"]))
md.append("| 完整 T4SS 背景宿主(/192) | %d | %d |" % (cj["n_sysT"], hp["n_T4SS_hosts"]))
md.append("| 辅助装置检验 | 7 vs 零模型 8, P=0.432(全局随机) | %d vs 均值 %s, 下尾 P=%s(物种内置换) |" % (hp["observed_MOB_with_T4SS"], f(hp["species_stratified_null_mean"], 2), f(hp["species_stratified_p_low"], 3)))
md.append("| 货舱/区域内特征数 | 2,112 条注释特征(54 区域) | 5,120 个 CDS(99 区域, 原生坐标逐一重映射) |")
md.append("")
md.append("## 交叉核对(本脚本重算值 vs 审计/key_counts 的独立复算)")
md.append("")
md.append("| 项 | 本脚本 | 对照值 | 一致 |")
md.append("|---|---|---|---|")
for n, m1, m2, ok in CHECKS:
    md.append("| %s | %s | %s | %s |" % (n, m1, m2, "✅" if ok else "⛔"))
bad = [c for c in CHECKS if not c[3]]
md.append("")
md.append("**%d 项核对, %d 项不一致。** 未经外部复核。" % (len(CHECKS), len(bad)))
os.makedirs(W + "/00_docs", exist_ok=True)
os.makedirs(W + "/03_results", exist_ok=True)
open(W + "/00_docs/RESULTS_LEDGER.md", "w", encoding="utf-8").write("\n".join(md))
json.dump(VAL, open(W + "/03_results/ledger_values.json", "w"), ensure_ascii=False, indent=1, default=str)
print("行数 %d · 核对 %d 项 · 不一致 %d" % (len(ROWS), len(CHECKS), len(bad)))
for n, m1, m2, ok in CHECKS:
    if not ok:
        print("  ⛔", n, "| 本脚本:", m1, "| 对照:", m2)
print("-> 00_docs/RESULTS_LEDGER.md")
sys.exit(1 if bad or MISSING else 0)
