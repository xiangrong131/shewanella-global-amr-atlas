#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
获得性耐药基因的物理邻近(只算 other AMR 一组): 每个耐药 CDS 与同一复制子上最近的另一个获得性耐药 CDS 之间隔着几个 CDS。
INPUT : 03_results/f4ctx/arg_context.tsv(group == other AMR) · annot/<acc>/<acc>.{fna,gff3}(Bakta CDS 顺序) · ice/replicon · 03_results/f7/packing_rows.tsv(只取阈值网格)
OUTPUT: 03_results/f5ctx/packing_acq.tsv · packing_acq_stats.json

为什么重做: v10 的邻近检验把本属固有的 D 类酶与 qnrA 也算进「耐药命中」, 染色体上的邻近因此混进了固有基因(独立审阅指出); 这里只取获得性一组, 与图 5 a 的行集一致。
统计: 对每个有 >= 2 个获得性耐药 CDS 的复制子, 把每个命中映射到 Bakta CDS 的序号(重叠 >= 50% 的那个 CDS), 命中间的间隔 = 序号差 − 1(环状复制子绕回, 线性则不绕);
      每个命中取到最近邻居的间隔 d, 阈值 t 下的观测 = 全部命中里 d <= t 的比例(按质粒 / 染色体分开汇总)。
零模型: 保持每个复制子的 CDS 数、命中数与拓扑, 把命中随机放在 CDS 序号上(无放回), 999 次; 给 2.5 / 97.5% 范围与上尾 P。命中互不独立(同一个整合子里的基因成簇), 所以 P 偏小, 看效应量。
"""
import collections, csv, json
import numpy as np
from sigcore import Annot

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = V + "/03_results/f5ctx"
SEED, NREP = 20261001, 999
tsv = lambda p: list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))
TH = sorted({int(r["threshold_CDS"]) for r in tsv(V + "/03_results/f7/packing_rows.tsv")})
arg = [r for r in tsv(V + "/03_results/f4ctx/arg_context.tsv") if r["group"] == "other AMR"]
by = collections.defaultdict(list)
for r in arg:
    by[r["accession"]].append(r)
units, unmapped = [], 0                                           # (location, N_cds, circular, 命中序号 list)
for acc in sorted(by):
    an = Annot(acc)                                               # 耐药行所在的基因组都有 Bakta 注释(prep_signature 同样断言)
    per = collections.defaultdict(set)
    for r in by[acc]:
        cds = an.cds[r["contig"]]
        s0, s1 = sorted((int(r["start"]), int(r["stop"])))
        best, bi = 0, None
        for i, (a, b) in enumerate(cds):
            ov = min(b, s1) - max(a, s0) + 1
            if ov > best:
                best, bi = ov, i
        if bi is None or best < 0.5 * (s1 - s0 + 1):
            unmapped += 1
            continue
        per[r["contig"]].add(bi)
    for ctg, idx in per.items():
        if len(idx) >= 2:
            units.append((an.type[ctg], len(an.cds[ctg]), an.topology[ctg] == "circular", sorted(idx)))


def nn_gaps(idx, N, circ):
    idx = np.sort(np.asarray(idx))
    k = len(idx)
    gap = np.diff(idx) - 1
    left = np.concatenate([[np.inf], gap])
    right = np.concatenate([gap, [np.inf]])
    if circ:
        wrap = idx[0] + N - idx[-1] - 1
        left[0], right[-1] = wrap, wrap
    return np.minimum(left, right)


def stat(us_gaps):
    d = np.concatenate(us_gaps) if us_gaps else np.array([])
    return np.array([(d <= t).sum() for t in TH]), len(d)


rng = np.random.default_rng(SEED)
rows, stats = [], {}
for loc in ("plasmid", "chromosome"):
    U = [u for u in units if u[0] == loc]
    obs, nh = stat([nn_gaps(u[3], u[1], u[2]) for u in U])
    null = np.zeros((NREP, len(TH)))
    for b in range(NREP):
        gs = [nn_gaps(rng.choice(u[1], size=len(u[3]), replace=False), u[1], u[2]) for u in U]
        null[b] = stat(gs)[0]
    for j, t in enumerate(TH):
        rows.append(dict(location=loc, threshold_CDS=t, observed=obs[j] / nh, expected=float(null[:, j].mean()) / nh, null_lo=float(np.percentile(null[:, j], 2.5)) / nh,
                         null_hi=float(np.percentile(null[:, j], 97.5)) / nh, n_replicons=len(U), n_hits=nh, null_p=float((1 + (null[:, j] >= obs[j]).sum()) / (NREP + 1))))
    stats[loc] = dict(n_replicons=len(U), n_hits=nh)
cols = list(rows[0].keys())
with open(OUT + "/packing_acq.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(("%.6g" % r[c]) if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
json.dump(dict(thresholds=TH, nrep=NREP, seed=SEED, unmapped_hits=unmapped, by_location=stats, n_arg_acq=len(arg)), open(OUT + "/packing_acq_stats.json", "w"), indent=1)
print(json.dumps(stats), "unmapped", unmapped)
for r in rows:
    if r["threshold_CDS"] in (0, 5, 20):
        print(r["location"], r["threshold_CDS"], "obs %.3f exp %.3f [%.3f, %.3f] P=%.4f" % (r["observed"], r["expected"], r["null_lo"], r["null_hi"], r["null_p"]))
