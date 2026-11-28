#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT : gi/isescan/<acc>/fna/<acc>.fna.tsv(192 个完整基因组的全基因组 IS 表) · ice/replicon/<acc>.tsv · 03_results/f3locus/windows/{windows.tsv, isescan/ids.fna.tsv}
OUTPUT: 03_results/f3ctx/is_density.json

座位窗口里 IS 稀不稀? 窗口(平均 13.6 kb)里 ISEScan 共 10 个 IS / 17.22 Mb = 0.58 个/Mb。
对照: 在同一批完整基因组里随机放同样长度的窗口(每个基因组 400 个), 只数『整个落在窗口内』的 IS(与窗口抽取后再跑 ISEScan 的条件一致: 跨边的 IS 被切断后不会被调出)。
"""
import csv, json, os
import numpy as np
import ctxlib
G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
L = V + "/03_results/f3locus"
rng = np.random.default_rng(20261001)
comp = [l.strip() for l in open(G + "/ice/complete.txt") if l.strip()]
def tsv(p):
    return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))
win = tsv(L + "/windows/windows.tsv")
wl = np.array([int(w["length"]) for w in win])
n_win_obs = len(win); bp_obs = int(wl.sum())
is_obs = len(tsv(L + "/windows/isescan/ids.fna.tsv"))
mean_len = int(wl.mean())
per_genome = []
tot_is = tot_bp = 0
exp_contained = 0.0
sim_bp = 0
rt_n = rt_hit = 0                                                # 随机窗口里含 tRNA 的个数(有 Bakta 注释的基因组)
for acc in comp:
    p = "%s/gi/isescan/%s/fna/%s.fna.tsv" % (G, acc, acc)
    if not os.path.exists(p):
        continue
    reps = {}
    for line in open("%s/ice/replicon/%s.tsv" % (G, acc)):
        f = line.rstrip("\n").split("\t"); reps[f[0]] = int(f[1])
    iss = tsv(p)
    glen = sum(reps.values())
    per_genome.append((acc, len(iss), glen))
    tot_is += len(iss); tot_bp += glen
    # 随机窗口: 在所有复制子上按长度加权取起点
    names = list(reps); lens = np.array([reps[n] for n in names], dtype=float)
    k = 400
    ch = rng.choice(len(names), size=k, p=lens / lens.sum())
    cnt = 0
    trn = ctxlib.load_trna(acc) if ctxlib.has_annot(acc) else None
    for c in ch:
        n = names[c]; Lr = reps[n]
        if Lr <= mean_len: continue
        s = int(rng.integers(1, Lr - mean_len + 1)); e = s + mean_len - 1
        if trn is not None:
            rt_n += 1
            rt_hit += 1 if any(a_ >= s and b_ <= e for (a_, b_) in trn.get(n, [])) else 0
        for r in iss:
            if r["seqID"] == n:
                a, b = sorted((int(r["isBegin"]), int(r["isEnd"])))
                if a >= s and b <= e: cnt += 1
    exp_contained += cnt; sim_bp += k * mean_len
dens_genome = tot_is / (tot_bp / 1e6)
dens_win_sim = exp_contained / (sim_bp / 1e6)
dens_obs = is_obs / (bp_obs / 1e6)
# 泊松: 在随机窗口密度下, 观测 17.22 Mb 里 <= 10 个的概率
from scipy.stats import poisson
mu = dens_win_sim * (bp_obs / 1e6)
out = dict(n_genomes_isescan=len(per_genome), genome_wide_IS_per_Mb=dens_genome, random_window_contained_IS_per_Mb=dens_win_sim, locus_windows_IS_per_Mb=dens_obs,
           n_windows=n_win_obs, window_bp=bp_obs, IS_in_windows=is_obs, expected_IS_in_windows=mu, poisson_p_le=float(poisson.cdf(is_obs, mu)), ratio_random_over_locus=dens_win_sim / dens_obs)
# 独立审阅: ① 对照不该只用「随机窗口」(含大量可移动的附属 DNA): 同一座位里没有 OXA 的窗口(空位点 · 黏附素簇 · 其它)是同一批锚点侧翼、同样位于保守座位, 用它们作内部对照;
#           ② 座位普查只在两侧锚点都在同一 contig 上的窗口里量 IS, 草图 contig 末端被 IS 打断的基因组进不了窗口: 另报只用完整/染色体级基因组的窗口
sw = tsv(L + "/sv/sv_windows.tsv")


def dens(rows):
    bp = sum(int(r["length"]) for r in rows)
    n = sum(len([x for x in (r["is_in_interval"] + "," + r["is_outside_interval"]).replace(";", ",").split(",") if x]) for r in rows)      # 这两列写的是 IS 家族名(一格一个), 不是计数
    return dict(n_windows=len(rows), window_bp=bp, n_IS=n, IS_per_Mb=(n / (bp / 1e6)) if bp else None)


out["by_allele"] = {a: dens([r for r in sw if r["allele"] == a]) for a in sorted({r["allele"] for r in sw})}
out["oxa_windows"] = dens([r for r in sw if r["allele"] in ("OXA", "OXA+adhesin")])
out["non_oxa_windows"] = dens([r for r in sw if r["allele"] not in ("OXA", "OXA+adhesin")])
out["complete_only"] = dens([r for r in sw if r["level"] in ("Complete Genome", "Chromosome")])
out["draft_only"] = dens([r for r in sw if r["level"] not in ("Complete Genome", "Chromosome")])
cw = [r for r in sw if r["level"] in ("Complete Genome", "Chromosome")]
out["complete_oxa"] = dens([r for r in cw if r["allele"] in ("OXA", "OXA+adhesin")])
out["complete_non_oxa"] = dens([r for r in cw if r["allele"] not in ("OXA", "OXA+adhesin")])
mu_c = dens_win_sim * (out["complete_only"]["window_bp"] / 1e6)                 # 只看完整/染色体级基因组: 窗口不会被装配断点选择, 对照(随机窗口)也取自完整基因组
out["complete_only"]["expected_IS_random_windows"] = mu_c
out["complete_only"]["poisson_p_le"] = float(poisson.cdf(out["complete_only"]["n_IS"], mu_c))
# ③ 核心基因锚定窗口(独立审阅 #5): 随机窗口里有大量附属 DNA, 它的 IS 密度高不说明座位特殊 —— 对照要取同样以核心基因为锚点的窗口。
#    锚点 = Bakta 注释里的看家基因(核糖体蛋白 · RNA 聚合酶 α/β/β' · DNA 促旋酶 A/B · 延伸因子 Tu/G · ATP 合酶亚基 · 翻译起始因子 · DnaK/DnaJ · 60 kDa 伴侣蛋白 · NusA/NusG),
#    窗口 = 以锚点 CDS 中点为中心、长度同座位窗口(平均长), 不越过复制子端点; IS 只数整个落在窗口内的。窗口之间有重叠(核糖体蛋白成簇), 所以不确定度按基因组自举。
import ctxlib
core_g = {}                                                     # acc -> (n_windows, n_IS, bp, n_windows_with_IS)
no_annot_core = []
h_ = mean_len // 2
for acc in comp:
    ip = "%s/gi/isescan/%s/fna/%s.fna.tsv" % (G, acc, acc)
    if not os.path.exists(ip):
        continue
    if not ctxlib.has_annot(acc):
        no_annot_core.append(acc)
        continue
    reps_ = {}
    for line_ in open("%s/ice/replicon/%s.tsv" % (G, acc)):
        f2_ = line_.rstrip("\n").split("\t")
        reps_[f2_[0]] = int(f2_[1])
    iss_ = {}
    for r in tsv(ip):
        a_, b_ = sorted((int(r["isBegin"]), int(r["isEnd"])))
        iss_.setdefault(r["seqID"], []).append((a_, b_))
    nw = ni = nwi = nwt = 0
    trn_c = ctxlib.load_trna(acc)
    for ctg, cs, ce in ctxlib.load_core_anchors(acc):
        mid = (cs + ce) // 2
        ws, we = mid - h_, mid - h_ + mean_len - 1
        if ws < 1 or we > reps_[ctg]:
            continue
        k_ = sum(1 for (a_, b_) in iss_.get(ctg, []) if a_ >= ws and b_ <= we)
        nw += 1
        ni += k_
        nwi += 1 if k_ else 0
        nwt += 1 if any(a_ >= ws and b_ <= we for (a_, b_) in trn_c.get(ctg, [])) else 0
    core_g[acc] = (nw, ni, nw * mean_len, nwi, nwt)
accs_c = sorted(core_g)
tot = lambda ix, k: sum(core_g[accs_c[i]][k] for i in ix)
all_ix = list(range(len(accs_c)))
rng_b = np.random.default_rng(20261001)
bs = []
for _ in range(2000):
    ix = rng_b.integers(0, len(accs_c), len(accs_c))
    bs.append(tot(ix, 1) / (tot(ix, 2) / 1e6))
out["core_anchored"] = dict(n_genomes=len(accs_c), n_windows=tot(all_ix, 0), window_bp=tot(all_ix, 2), n_IS=tot(all_ix, 1), IS_per_Mb=tot(all_ix, 1) / (tot(all_ix, 2) / 1e6),
                            boot_lo=float(np.percentile(bs, 2.5)), boot_hi=float(np.percentile(bs, 97.5)), frac_windows_with_IS=tot(all_ix, 3) / float(tot(all_ix, 0)),
                            window_len=mean_len, no_bakta_annotation=no_annot_core, nboot=2000)
# tRNA: 座位窗口里 tRNA 基因的个数要和期望比(基因岛常整合在 tRNA 基因处; 0 个本身没有说服力): 随机同长窗口与核心基因窗口里含 tRNA 的比例, 以及座位窗口的实测
sw_t = [int(r["n_trna"] or 0) for r in sw]
out["tRNA"] = dict(random_window_frac=rt_hit / float(rt_n), n_random_windows=rt_n, core_window_frac=tot(all_ix, 4) / float(tot(all_ix, 0)), n_core_windows=tot(all_ix, 0),
                   locus_windows_with_tRNA=sum(1 for x in sw_t if x > 0), n_locus_windows=len(sw_t), expected_locus_windows_random=rt_hit / float(rt_n) * len(sw_t))
# 座位窗口(完整/染色体级)的同一指标: 每个窗口有无 IS, 与按基因组自举的密度区间
cw_n = lambda r: len([x for x in (r["is_in_interval"] + "," + r["is_outside_interval"]).replace(";", ",").split(",") if x])
byg = {}
for r in cw:
    byg.setdefault(r["accession"], []).append(r)
ga = sorted(byg)
gb = []
for _ in range(2000):
    ix = rng_b.integers(0, len(ga), len(ga))
    n_ = sum(cw_n(r) for i in ix for r in byg[ga[i]])
    b_ = sum(int(r["length"]) for i in ix for r in byg[ga[i]])
    gb.append(n_ / (b_ / 1e6))
out["complete_only"]["boot_lo"], out["complete_only"]["boot_hi"] = float(np.percentile(gb, 2.5)), float(np.percentile(gb, 97.5))
out["complete_only"]["frac_windows_with_IS"] = sum(1 for r in cw if cw_n(r) > 0) / float(len(cw))
out["complete_only"]["n_genomes"] = len(ga)
assert sum(d["n_IS"] for d in out["by_allele"].values()) == is_obs, (sum(d["n_IS"] for d in out["by_allele"].values()), is_obs)
assert out["complete_only"]["n_windows"] + out["draft_only"]["n_windows"] == n_win_obs
json.dump(out, open(V + "/03_results/f3ctx/is_density.json", "w"), indent=1)
print(json.dumps(out, indent=1))
