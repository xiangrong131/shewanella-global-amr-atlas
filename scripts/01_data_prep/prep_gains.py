#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v20 · 两层对照的树上度量: 每个耐药决定子在全队列 bac120 树上「最少要换几次状态」对「保持流行率的标签置换」。
INPUT : 03_results/phylo_cohort/cohort.treefile(1,319 个 PASS 基因组的近似 ML 树, 无外类群) · 03_results/f1r/presence.tsv(F2 b 的 28 行 × 基因组携带 0/1, 与 F2 b 同一批集合)
        · backbone/cohort_qc.tsv(采样单元 = BioProject × ANI 物种; 装配等级 / 完整度)
OUTPUT: 03_results/f_gains/{gains.tsv, gains_summary.json}

生物学问题: 内源层(OXA-55/48/548/900-like · qnrA)与获得性层(NDM-1 等)在系统发育上的行为是否真的不同? 若获得性决定子也像内源那样跟着谱系走, 「两层」就不成立;
  若它们在树上的最少改变数接近置换零模型, 就是散落出现。判据: 观测/置换均值(越小越像谱系性状, ~1 = 与随机排布无异)。
  反过来的话: 获得性行的比值若 ≤ 内源行的上界, 稿件里「内源层随谱系、获得性层零散」这一句要删。
两个 tip 集合并排(同一把尺子, 只换 tip):
  · unit  — 每个采样单元(BioProject × ANI 物种)取 1 个代表基因组(装配等级最高 → 完整度最高 → 污染最低 → 登记号最小), 单元里任一基因组携带即记携带 —— 去掉同一项目内近乎相同基因组的重复计数;
  · genome — 全部 1,319 个基因组(项目内克隆会让「成片」被高估, 只作敏感性)。
最少改变数 = 简约分数(Hartigan 规则处理多分叉; 用 Sankoff 动态规划独立重算核对每个观测值, 自测含随机标签); 零模型 = 把携带标签在 tip 之间随机置换 NPERM 次(保持携带者个数)。
注意(记忆: origin_counts_include_homoplasy): 「最少改变数」把重组 / 同塑 / 水平获得都算进去 —— 图注写「appeared repeatedly / state changes」, 不写「acquired」。
"""
import collections, csv, json, os, sys
import numpy as np
from ete3 import Tree

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = V + "/03_results/f_gains"
os.makedirs(OUT, exist_ok=True)
NPERM, SEED = 9999, 20261009
TREE = V + "/03_results/phylo_cohort/cohort.treefile"
LEVEL_RANK = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def clean(n):
    for suf in (".fna.gz", ".fna", ".gz"):
        if n.endswith(suf):
            n = n[:-len(suf)]
    return n[3:] if n.startswith("u__") else n


qc = {r["accession"]: r for r in tsv(G + "/backbone/cohort_qc.tsv")}
pres = tsv(V + "/03_results/f1r/presence.tsv")
traits = [k for k in pres[0].keys() if k != "accession"]
rows = {r["accession"]: r for r in pres}
rowinfo = {r["key"]: r for r in tsv(V + "/03_results/f1r/bubble_rows.tsv")}
assert len(rows) == 1319 and len(traits) == 28 and set(traits) == set(rowinfo)
for k in traits:                                                  # 与 F2 b 的行计数逐行对账(同一把尺子)
    assert sum(int(rows[a][k]) for a in rows) == int(rowinfo[k]["n_genomes"]), k

t = Tree(TREE, format=1)
for lf in t:
    lf.name = clean(lf.name)
assert set(t.get_leaf_names()) == set(rows), (len(t.get_leaf_names()), len(rows))

# ── 采样单元与代表 ──
unit_of = {a: (qc[a]["bioproject"], qc[a]["ani_species"]) for a in rows}
by_unit = collections.defaultdict(list)
for a in rows:
    by_unit[unit_of[a]].append(a)


def rep_key(a):
    q = qc[a]
    return (LEVEL_RANK.get(q["assembly_level"], 9), -float(q["completeness"] or 0), float(q["contamination"] or 0), a)


rep = {u: sorted(m, key=rep_key)[0] for u, m in by_unit.items()}
assert len(rep) == 558, len(rep)                                  # 与台账 L1 的 558 个采样单元一致


def build(tips):
    """剪到 tips, 返回后序结构(节点编号、孩子表)。"""
    tp = t.copy()
    tp.prune(sorted(tips), preserve_branch_length=True)
    order = list(tp.traverse("postorder"))
    for i, nd in enumerate(order):
        nd.add_feature("nid", i)
    child = [[c.nid for c in nd.children] for nd in order]
    leaf_ids = [nd.nid for nd in order if nd.is_leaf()]
    leaf_names = {nd.nid: nd.name for nd in order if nd.is_leaf()}
    return order, child, leaf_ids, leaf_names


def hartigan_vec(child, leaf_ids, S0):
    """S0: (n_leaf, nperm) 的 0/1 状态; 返回 (nperm,) 最少改变数。Hartigan 规则(多分叉节点 cost += k − 最大出现次数; 状态集 = 达到最大次数的状态), 向量化: 每个节点一个 uint8 位集(状态 0 → 1, 状态 1 → 2)。
    ⛔ 不用「逐个并入」的 Fitch: 多分叉节点上它与孩子顺序有关, 会少算(孩子 {0}{0}{1}{1}{1} 给 1, 星状多分叉应是 2)。"""
    nn = len(child)
    nperm = S0.shape[1]
    S = [None] * nn
    li = {nid: j for j, nid in enumerate(leaf_ids)}
    score = np.zeros(nperm, dtype=np.int32)
    for i in range(nn):
        if i in li:
            S[i] = (np.uint8(1) << S0[li[i]]).astype(np.uint8)
        else:
            k = len(child[i])
            c0 = np.zeros(nperm, dtype=np.int16)
            c1 = np.zeros(nperm, dtype=np.int16)
            for c in child[i]:
                c0 += (S[c] & 1) > 0
                c1 += (S[c] & 2) > 0
            m = np.maximum(c0, c1)
            score += (k - m).astype(np.int32)
            S[i] = ((c0 == m).astype(np.uint8)) | ((c1 == m).astype(np.uint8) << 1)
    return score


def sankoff_scalar(child, leaf_ids, s0):
    """独立实现(Sankoff 动态规划, 代价阵 0/1): 单个标签向量 → 最少改变数。多分叉节点按星状处理, 与 Hartigan 规则必须一致。"""
    nn = len(child)
    li = {nid: j for j, nid in enumerate(leaf_ids)}
    INF = 10 ** 9
    cost = []
    for i in range(nn):
        if i in li:
            x = int(s0[li[i]])
            cost.append([0 if x == 0 else INF, 0 if x == 1 else INF])
        else:
            cur = [0, 0]
            for c in child[i]:
                cc = cost[c]
                for st in (0, 1):
                    cur[st] += min(cc[st], cc[1 - st] + 1)
            cost.append(cur)
    return min(cost[nn - 1])


def selftest(order, child, leaf_ids, leaf_names):
    """已知答案: ① 全部同状态 = 0 次; ② 恰为一个单系类群的标签 = 1 次(取一个孩子数 >= 20 个 tip 的内部节点); ③ 两种实现一致。"""
    n = len(leaf_ids)
    z = np.zeros((n, 1), dtype=np.uint8)
    assert hartigan_vec(child, leaf_ids, z)[0] == 0
    sizes = {}
    for nd in order:
        sizes[nd.nid] = 1 if nd.is_leaf() else sum(sizes[c.nid] for c in nd.children)
    cand = [nd for nd in order if not nd.is_leaf() and 20 <= sizes[nd.nid] <= n // 2]
    nd = cand[0]
    mem = {x.name for x in nd.iter_leaves()}
    v = np.array([[1 if leaf_names[nid] in mem else 0] for nid in leaf_ids], dtype=np.uint8)
    assert hartigan_vec(child, leaf_ids, v)[0] == 1, "单系类群应只需 1 次改变"
    rng = np.random.default_rng(7)
    for _ in range(25):
        w = rng.integers(0, 2, size=(n, 1)).astype(np.uint8)
        assert hartigan_vec(child, leaf_ids, w)[0] == sankoff_scalar(child, leaf_ids, w[:, 0])
    return True


out_rows, summ = [], {"nperm": NPERM, "seed": SEED}
for level, tips in (("unit", sorted(rep.values())), ("genome", sorted(rows))):
    order, child, leaf_ids, leaf_names = build(tips)
    assert selftest(order, child, leaf_ids, leaf_names)
    nL = len(leaf_ids)
    names = [leaf_names[nid] for nid in leaf_ids]
    rng = np.random.default_rng(SEED + (0 if level == "unit" else 1))
    # 一组置换索引, 所有性状共用(保持各性状携带者个数; 不同性状的置换彼此相关无妨, 每个性状各自的零分布是边缘分布)
    order_idx = np.argsort(rng.random((NPERM, nL)), axis=1)             # (nperm, nL): 每行一个置换
    for k in traits:
        if level == "unit":
            unit_has = collections.defaultdict(int)
            for a in rows:
                if int(rows[a][k]):
                    unit_has[unit_of[a]] = 1
            base = np.array([unit_has.get(unit_of[nm], 0) for nm in names], dtype=np.uint8)
        else:
            base = np.array([int(rows[nm][k]) for nm in names], dtype=np.uint8)
        nc = int(base.sum())
        obs = int(hartigan_vec(child, leaf_ids, base[:, None])[0])
        assert obs == sankoff_scalar(child, leaf_ids, base)
        S0 = base[order_idx].T                                              # (nL, nperm): 置换后的标签
        null = hartigan_vec(child, leaf_ids, S0)
        p_le = (1 + int((null <= obs).sum())) / (NPERM + 1)
        out_rows.append(dict(trait=k, kind=rowinfo[k]["kind"], level=level, n_tips=nL, n_carrier_tips=nc, obs_changes=obs, null_mean=float(null.mean()),
                             null_lo=int(np.percentile(null, 2.5)), null_hi=int(np.percentile(null, 97.5)), null_min=int(null.min()), ratio=obs / float(null.mean()) if null.mean() else float("nan"), p_le=p_le))
    summ["%s_tips" % level] = nL
cols = ["trait", "kind", "level", "n_tips", "n_carrier_tips", "obs_changes", "null_mean", "null_lo", "null_hi", "null_min", "ratio", "p_le"]
with open(OUT + "/gains.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in out_rows:
        fh.write("\t".join(("%.4f" % r[c]) if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
for level in ("unit", "genome"):
    rs = [r for r in out_rows if r["level"] == level]
    intr = [r["ratio"] for r in rs if r["kind"] == "intrinsic"]
    acq = [r["ratio"] for r in rs if r["kind"] == "acquired"]
    summ[level] = dict(intrinsic_ratio_max=max(intr), intrinsic_ratio_min=min(intr), acquired_ratio_min=min(acq), acquired_ratio_max=max(acq), n_intrinsic=len(intr), n_acquired=len(acq))
json.dump(summ, open(OUT + "/gains_summary.json", "w"), indent=1)
for r in out_rows:
    if r["level"] == "unit":
        print("%-14s %-9s tips=%d carr=%3d obs=%3d null=%.1f [%d,%d] ratio=%.2f p=%.4f" % (r["trait"], r["kind"], r["n_tips"], r["n_carrier_tips"], r["obs_changes"], r["null_mean"], r["null_lo"], r["null_hi"], r["ratio"], r["p_le"]))
print(json.dumps(summ))
