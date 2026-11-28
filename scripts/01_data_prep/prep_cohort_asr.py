#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
座位等位在全队列树上的演化历史: 简约法祖先状态重建(Fitch)—— 沿树数一数座位等位(OXA 谱系 / 黏附素簇 / 空位点 / 其它)换过几次。
INPUT : 03_results/phylo_cohort/cohort.treefile(1,319 个 PASS 基因组的 bac120 近似 ML 树; 无外类群, 中点定根) · 03_results/f3locus/sv/sv_windows.tsv(座位等位)
        · 03_results/f3/tips.tsv 不用 · backbone/cohort_qc.tsv(种)
OUTPUT: 03_results/f3asr/{tree_rooted.nwk, tip_states.tsv, asr_nodes.tsv, asr_changes.tsv, asr_summary.json}

问题(独立审阅 #3): 『保守座位』也是整合热点的特征。要区分「祖先获得一次、之后垂直遗传」与「反复的等位置换」, 要在系统发育上数: 这个座位的等位在整棵树上最少要换几次?
状态 = 座位上的等位类: OXA-55-like · OXA-48-like · OXA-548-like · OXA-900-like(座位上有 OXA 且 tblastn 谱系)· adhesin(黏附素簇替代)· empty(空位点)· other(其它插入);
座位无法分型(contig 末端 / 锚点移位 / 座位缺失, 以及 OXA+黏附素共存的 1 个窗口)的基因组从树上剪掉, 不参与重建(与分型成功率有关, 写进汇总)。
最小改变数 = Fitch 简约分数; 零模型 = 把状态在可分型的 tip 之间随机置换 9,999 次(保持各状态个数, 抹掉系统发育结构)的简约分数。
置换的分母口径同 F1 b(最小改变数对置换范围)。祖先状态不唯一时按固定规则取(优先继承父节点状态, 否则按状态顺序), 所以「各类改变各几次」是一种一致的重建, 不是唯一解, 总数才是最小值。
剪到可分型 tip 后有 38 个多分叉节点(VeryFastTree 对相同序列给出多分叉); 多分叉按『逐个并入』处理, 台账 K1 用 Hartigan 规则(k − 最大次数)独立重算, 等位与物种标签两个量都与本脚本一致。
"""
import collections, csv, json, os, sys
import numpy as np
from ete3 import Tree

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = os.environ.get("ASR_OUT", V + "/03_results/f3asr")           # 稳健性分析(run_tree_sensitivity.py)用环境变量换树与输出目录; 流水线里用默认值
TREE = os.environ.get("ASR_TREE", V + "/03_results/phylo_cohort/cohort.treefile")
NPERM, SEED = int(os.environ.get("ASR_NPERM", "9999")), 20261001
STATES = ["OXA-55-like", "OXA-48-like", "OXA-548-like", "OXA-900-like", "adhesin", "empty", "other"]
os.makedirs(OUT, exist_ok=True)


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def clean(n):
    for suf in (".fna.gz", ".fna", ".gz"):
        if n.endswith(suf):
            n = n[:-len(suf)]
    return n[3:] if n.startswith("u__") else n


t = Tree(TREE, format=1)
for lf in t:
    lf.name = clean(lf.name)
# 定根: 队列树没有外类群 → 中点
t.set_outgroup(t.get_midpoint_outgroup())
t.ladderize()
t.write(format=1, outfile=OUT + "/tree_rooted.nwk")
sw = {r["accession"]: r for r in tsv(V + "/03_results/f3locus/sv/sv_windows.tsv")}
sp = {r["accession"]: r["ani_species"] for r in tsv(G + "/backbone/cohort_qc.tsv")}
state = {}
for a, r in sw.items():
    al, ln = r["allele"], r["lineage"]
    if al == "OXA":
        s = ln if ln in STATES else None
    elif al in ("adhesin", "empty", "other"):
        s = al
    else:
        s = None                                      # OXA+adhesin(1 个窗口)与无谱系的 OXA 不入重建
    if s:
        state[a] = s
leaves = set(t.get_leaf_names())
typed = sorted(a for a in state if a in leaves)
untyped = sorted(leaves - set(typed))
tp = t.copy()
tp.prune(typed, preserve_branch_length=True)
assert len(tp.get_leaf_names()) == len(typed)
print("树 %d 个 tip; 可分型 %d; 剪掉 %d" % (len(leaves), len(typed), len(untyped)))
si = {s: i for i, s in enumerate(STATES)}
# ── Fitch(无序多状态): 两遍 ──
order = list(tp.traverse("postorder"))
for i, nd in enumerate(order):
    nd.add_feature("nid", i)
nn = len(order)
child = [[c.nid for c in nd.children] for nd in order]
is_leaf = [nd.is_leaf() for nd in order]
tipstate = np.full(nn, -1)
for nd in order:
    if nd.is_leaf():
        tipstate[nd.nid] = si[state[nd.name]]


def fitch_score(tipstate):
    sets = [None] * nn
    score = 0
    for i in range(nn):
        if is_leaf[i]:
            sets[i] = 1 << int(tipstate[i])
        else:
            inter = sets[child[i][0]]
            uni = sets[child[i][0]]
            for c in child[i][1:]:
                inter &= sets[c]
                uni |= sets[c]
            # 多分叉: Fitch 推广(逐个并入): 这里按两两顺序处理
            cur = sets[child[i][0]]
            for c in child[i][1:]:
                x = cur & sets[c]
                if x:
                    cur = x
                else:
                    cur = cur | sets[c]
                    score += 1
            sets[i] = cur
    return score, sets


obs, sets = fitch_score(tipstate)
# 向下一遍: 固定规则取状态
root = order[-1]
assign = [-1] * nn
parent = [-1] * nn
for i in range(nn):
    for c in child[i]:
        parent[c] = i


def pick(sset, prefer):
    if prefer >= 0 and (sset >> prefer) & 1:
        return prefer
    for k in range(len(STATES)):
        if (sset >> k) & 1:
            return k


assign[nn - 1] = pick(sets[nn - 1], -1)
for i in range(nn - 2, -1, -1):
    assign[i] = int(tipstate[i]) if is_leaf[i] else pick(sets[i], assign[parent[i]])
changes = []
for i in range(nn - 1):
    if assign[i] != assign[parent[i]]:
        changes.append((i, assign[parent[i]], assign[i]))
assert len(changes) >= obs
n_tips_below = {}
for nd in order:
    n_tips_below[nd.nid] = 1 if nd.is_leaf() else sum(n_tips_below[c.nid] for c in nd.children)
# 零模型: 置换
rng = np.random.default_rng(SEED)
lf_ids = [i for i in range(nn) if is_leaf[i]]
base = tipstate[lf_ids].copy()
null = np.empty(NPERM, dtype=int)
for b in range(NPERM):
    ts = tipstate.copy()
    ts[lf_ids] = rng.permutation(base)
    null[b] = fitch_score(ts)[0]
p = (1 + np.sum(null <= obs)) / (NPERM + 1)
# 匹配的对照量: 物种标签本身(同一批可分型 tip、同一个 Fitch 实现)最少要改变几次 —— 等位若只是跟着物种走, 改变数应与物种数同量级
sp_states = sorted({sp.get(nd.name, "") for nd in order if nd.is_leaf()})
sp_idx = {x: i for i, x in enumerate(sp_states)}
tipsp = np.full(nn, -1)
for nd in order:
    if nd.is_leaf():
        tipsp[nd.nid] = sp_idx[sp.get(nd.name, "")]
sp_changes, _ = fitch_score(tipsp)
n_species_typed = len(sp_states)
# 匹配的对照 ②(状态数与频数都匹配): 每个 tip 取「它所在物种里最常见的等位」当作一个**完美跟随物种**的 7 状态性状, 同一棵树、同一个 Fitch 算最少改变数
maj_state = {}
for spn in sp_states:
    cnt_ = collections.Counter(state[nd.name] for nd in order if nd.is_leaf() and sp.get(nd.name, "") == spn)
    maj_state[spn] = max(STATES, key=lambda x: (cnt_.get(x, 0), -STATES.index(x)))
tipfollow = np.full(nn, -1)
n_agree = 0
for nd in order:
    if nd.is_leaf():
        tipfollow[nd.nid] = si[maj_state[sp.get(nd.name, "")]]
        n_agree += int(tipfollow[nd.nid] == tipstate[nd.nid])
follow_changes, _ = fitch_score(tipfollow)


def hartigan(ts):
    """独立实现(Hartigan 规则, 多分叉时 cost += k - 最大出现次数)—— 与 fitch_score 的『逐个并入』规则不同, 结果必须一致"""
    st, cost = {}, 0
    for i in range(nn):
        if is_leaf[i]:
            st[i] = {int(ts[i])}
        else:
            cnt = collections.Counter(x for c in child[i] for x in st[c])
            m = max(cnt.values())
            st[i] = {x for x, v in cnt.items() if v == m}
            cost += len(child[i]) - m
    return cost


assert hartigan(tipstate) == obs and hartigan(tipsp) == sp_changes and hartigan(tipfollow) == follow_changes, "两种多分叉规则的最小改变数不一致"
# 每种状态的最小改变数: 把该状态当二值性状(是/否)单独做 Fitch
per_state = {}
for k, sname in enumerate(STATES):
    ts = np.where(tipstate >= 0, (tipstate == k).astype(int), -1)
    sc, _ = fitch_score(ts)
    nsw = int((tipstate[lf_ids] == k).sum())
    nb = np.empty(999, dtype=int)
    r2 = np.random.default_rng(SEED + 1 + k)
    bin_base = (tipstate[lf_ids] == k).astype(int)
    for b in range(999):
        ts2 = np.full(nn, -1)
        ts2[lf_ids] = r2.permutation(bin_base)
        nb[b] = fitch_score(ts2)[0]
    per_state[sname] = dict(n_tips=nsw, min_changes=int(sc), null_mean=float(nb.mean()), null_lo=int(np.percentile(nb, 2.5)), null_hi=int(np.percentile(nb, 97.5)))
# 写表
tip_rows = [(a, sp.get(a, ""), state.get(a, "untyped")) for a in sorted(leaves)]
with open(OUT + "/tip_states.tsv", "w") as fh:
    fh.write("accession\tspecies\tstate\n")
    for r in tip_rows:
        fh.write("%s\t%s\t%s\n" % r)
trans = collections.Counter()
with open(OUT + "/asr_changes.tsv", "w") as fh:
    fh.write("node\tn_tips_below\tfrom\tto\tspecies_below\ttip_a\ttip_b\n")
    for i, a, b in changes:
        nd = order[i]
        spp = collections.Counter(sp.get(x, "") for x in nd.get_leaf_names())
        lv = nd.get_leaves()
        fh.write("%d\t%d\t%s\t%s\t%s\t%s\t%s\n" % (i, n_tips_below[i], STATES[a], STATES[b], ";".join("%s:%d" % kv for kv in spp.most_common(3)), lv[0].name, lv[-1].name))
        trans[(STATES[a], STATES[b])] += 1
# 单系块: 每种状态下, 全部 tip 同状态的最大子树个数(= 该状态在树上成块的数目)
blocks = collections.defaultdict(list)
for i in range(nn):
    nd = order[i]
    if nd.is_leaf() or True:
        sts = {int(tipstate[x.nid]) for x in nd.iter_leaves()}
        if len(sts) == 1:
            par = nd.up
            ps = {int(tipstate[x.nid]) for x in par.iter_leaves()} if par is not None else set()
            if par is None or len(ps) > 1:
                blocks[STATES[list(sts)[0]]].append(n_tips_below[nd.nid])
summ = dict(tree=os.path.relpath(TREE, V), n_tips=len(leaves), n_typed=len(typed), n_untyped=len(untyped), observed_changes=int(obs), reconstruction_changes=len(changes),
            species_min_changes=int(sp_changes), n_species_typed=n_species_typed, species_following_changes=int(follow_changes), species_following_agree=int(n_agree), null_mean=float(null.mean()), null_lo=int(np.percentile(null, 2.5)), null_hi=int(np.percentile(null, 97.5)), null_min=int(null.min()), perm_p=float(p), nperm=NPERM,
            state_counts=dict(collections.Counter(state[a] for a in typed)), per_state=per_state, transitions={"%s>%s" % k: v for k, v in sorted(trans.items(), key=lambda kv: -kv[1])},
            blocks={k: sorted(v, reverse=True) for k, v in blocks.items()}, seed=SEED)
json.dump(summ, open(OUT + "/asr_summary.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps({k: v for k, v in summ.items() if k not in ("blocks",)}, ensure_ascii=False)[:2500])
for k, v in summ["blocks"].items():
    print(k, "blocks:", len(v), v[:12])
