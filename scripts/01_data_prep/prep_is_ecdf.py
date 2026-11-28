#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT : 03_results/f4ctx/arg_context.tsv(515 个耐药 CDS, 含到最近 IS 的距离与复制子) · gi/isescan(全基因组 IS 表) · ice/replicon
OUTPUT: 03_results/f4ctx/is_ecdf.tsv · is_ecdf_stats.json

问题: 各类耐药基因离最近的 IS 有多远, 与『随机放置在同一复制子上』比? 单元 = 耐药 CDS(完整基因组里, 有 ISEScan 结果者)。
曲线 = 距离 <= d 的基因占比(ECDF); 零模型 = 每个基因在自己的复制子上随机放(起点均匀, 保持基因长度), 同样数量重复 999 次, 逐点取 2.5-97.5% 作带。
分组: class D(本属固有谱系) · qnrA · 其它耐药基因(非 OXA 谱系、非 qnrA)。
"""
import collections, csv, json, os, sys
import numpy as np
G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = V + "/03_results/f4ctx"
sys.path.insert(0, V + "/05_scripts")
from ctxlib import tsv   # noqa: E402
rng = np.random.default_rng(20261001)
NREP = 999
arg = [r for r in tsv(OUT + "/arg_context.tsv") if r["has_isescan"] == "1" and r["dist_is"] != ""]
GROUPS = [("class D (intrinsic lineage)", "Class D intrinsic"), ("qnrA", "qnrA"), ("other AMR", "Other AMR")]
grid = np.unique(np.round(np.logspace(np.log10(0.05), np.log10(700), 60), 4))     # kb
IS = collections.defaultdict(list)
for acc in {a["accession"] for a in arg}:
    for r in tsv("%s/gi/isescan/%s/fna/%s.fna.tsv" % (G, acc, acc)):
        a, b = sorted((int(r["isBegin"]), int(r["isEnd"])))
        IS[(acc, r["seqID"])].append((a, b))
def gaps(s, g, L, ivs):
    """长度 g 的基因起点 s(数组)到最近 IS 的环形间隙"""
    e = s + g - 1
    best = np.full(s.shape, np.inf)
    for (a, b) in ivs:
        for sh in (0, L, -L):
            aa, bb = a + sh, b + sh
            d = np.where(e < aa, aa - e, np.where(s > bb, s - bb, 0))
            best = np.minimum(best, d)
    return best
rows, stats = [], {}
for key, lab in GROUPS:
    sel = [a for a in arg if a["group"] == key]
    obs = np.array([int(a["dist_is"]) for a in sel]) / 1000.0
    obs_curve = np.array([(obs <= d).mean() for d in grid])
    reps = np.zeros((NREP, len(grid)))
    for k in range(NREP):
        dd = np.empty(len(sel))
        for i, a in enumerate(sel):
            L = int(a["replicon_bp"]); g = int(a["stop"]) - int(a["start"]) + 1
            s = rng.integers(1, L + 1, size=1)
            dd[i] = gaps(s, g, L, IS.get((a["accession"], a["contig"]), []))[0] / 1000.0 if IS.get((a["accession"], a["contig"])) else np.inf
        reps[k] = [(dd <= d).mean() for d in grid]
    lo, hi, mu = np.percentile(reps, 2.5, axis=0), np.percentile(reps, 97.5, axis=0), reps.mean(axis=0)
    for j, d in enumerate(grid):
        rows.append((lab, d, obs_curve[j], lo[j], hi[j], mu[j], len(sel)))
    # 单点读数: 1 kb 与 5 kb 内
    stats[lab] = dict(n=len(sel), within_1kb=[float((obs <= 1).mean()), float(lo[np.argmin(abs(grid - 1))]), float(hi[np.argmin(abs(grid - 1))])],
                      within_5kb=[float((obs <= 5).mean()), float(np.interp(5, grid, lo)), float(np.interp(5, grid, hi))], median_kb=float(np.median(obs)))
with open(OUT + "/is_ecdf.tsv", "w") as fh:
    fh.write("group\td_kb\tobserved\tnull_lo\tnull_hi\tnull_mean\tn\n")
    for r in rows:
        fh.write("%s\t%.4f\t%.5f\t%.5f\t%.5f\t%.5f\t%d\n" % r)
json.dump(dict(nrep=NREP, seed=20261001, groups=stats), open(OUT + "/is_ecdf_stats.json", "w"), indent=1)
print(json.dumps(stats, indent=1))
