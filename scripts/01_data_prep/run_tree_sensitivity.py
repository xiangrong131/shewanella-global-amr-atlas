#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
树推断的稳健性分析(**一次性长任务, 不进 run_all_v12.sh**; 产物 03_results/f3robust/tree_sensitivity.json 视为输入, 台账 K1/K2 读它):
VeryFastTree 多线程不保证逐字节可复现(缓存的 OXA / gshB 基因树与重建树相差 32 / 60 个二分), 所以问: 结论对『树怎么推的』敏感吗?
  ① 全队列树: VeryFastTree 同参数重建 REPS 次 + IQ-TREE2 --fast(另一种方法, run_phylo_cohort.sh 已跑)→ 祖先状态重建的最少改变数(prep_cohort_asr.py, 置换数降到 199)
  ② 基因树: 7 个座位基因各从缓存比对重建 REPS 次, 与同一次重建的队列树算 patristic Spearman ρ(与 prep_locus_cophylo.py 同一套)→ OXA 的 ρ 与排名是否稳定
INPUT : 03_results/phylo_cohort/{cohort_msa.faa, cohort.treefile, cohort_iqtree_fast.treefile} · 03_results/f3cophylo/genes/*.aln · tangle_tips.tsv(767 个共同窗口)
OUTPUT: 03_results/f3robust/{tree_sensitivity.json, cohort_vft_rebuild*.treefile, asr_*/}
用法: nohup python run_tree_sensitivity.py > ../03_results/f3robust/run.log 2>&1 &    (figplot 环境; 约 20 分钟)
"""
import csv, json, os, subprocess, sys
import numpy as np
from scipy.stats import spearmanr
from ete3 import Tree

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = V + "/03_results/f3robust"
PY = "${CONDA_PREFIX:-/opt/conda}/envs/figplot/bin/python"
VFT = "${CONDA_PREFIX:-/opt/conda}/envs/gubbins/bin/VeryFastTree"
MSA = V + "/03_results/phylo_cohort/cohort_msa.faa"
GENES = ["gshB", "rsmE", "endA", "sprT", "pcp", "OXA", "regulator"]
REPS = 3
os.makedirs(OUT, exist_ok=True)


def clean(n):
    for suf in (".fna.gz", ".fna", ".gz"):
        if n.endswith(suf):
            n = n[:-len(suf)]
    return n[3:] if n.startswith("u__") else n


def patristic(tree, names):
    idx = {n: i for i, n in enumerate(names)}
    depth = {}
    for nd in tree.traverse("preorder"):
        depth[nd] = 0.0 if nd.up is None else depth[nd.up] + nd.dist
    n = len(names)
    D = np.zeros((n, n))
    below = {}
    for nd in tree.traverse("postorder"):
        if nd.is_leaf():
            below[nd] = [idx[nd.name]]
        else:
            kids = [below[c] for c in nd.children]
            for i in range(len(kids)):
                for j in range(i + 1, len(kids)):
                    ai, bj = np.array(kids[i]), np.array(kids[j])
                    D[np.ix_(ai, bj)] = depth[nd]
                    D[np.ix_(bj, ai)] = depth[nd]
            below[nd] = [x for k in kids for x in k]
    dep = np.array([depth[tree & nm] for nm in names])
    return dep[:, None] + dep[None, :] - 2 * D


common = [r["accession"] for r in csv.DictReader(open(V + "/03_results/f3cophylo/tangle_tips.tsv"), delimiter="\t")]
assert len(common) == 767
res = dict(reps=REPS, asr=[], rho={g: dict(cached=None, rebuilds=[]) for g in GENES}, cohort_rf=[], oxa_rank=[])
# ── ① 队列树 ──
host_trees = []
for k in range(REPS):
    tf = "%s/cohort_vft_rebuild%d.treefile" % (OUT, k)
    if not os.path.exists(tf):
        with open(tf, "w") as fo:
            subprocess.run(["nice", "-n", "10", VFT, "-lg", "-gamma", "-threads", "24", "-spr", "4", "-mlacc", "2", "-slownni", MSA], stdout=fo, stderr=subprocess.DEVNULL, check=True)
    host_trees.append(tf)
cached = V + "/03_results/phylo_cohort/cohort.treefile"
iq = V + "/03_results/phylo_cohort/cohort_iqtree_fast.treefile"


def asr_of(name, tf):
    d = "%s/asr_%s" % (OUT, name)
    env = dict(os.environ, ASR_TREE=tf, ASR_OUT=d, ASR_NPERM="199")
    subprocess.run([PY, V + "/05_scripts/prep_cohort_asr.py"], env=env, check=True, stdout=subprocess.DEVNULL)
    a = json.load(open(d + "/asr_summary.json"))
    return dict(tree=name, observed_changes=a["observed_changes"], species_following_changes=a["species_following_changes"], species_min_changes=a["species_min_changes"],
                null_lo=a["null_lo"], null_hi=a["null_hi"], n_typed=a["n_typed"])


res["asr"].append(asr_of("VeryFastTree (archived, used in F3)", cached))
for k, tf in enumerate(host_trees):
    res["asr"].append(asr_of("VeryFastTree rebuild %d" % (k + 1), tf))
res["asr"].append(asr_of("IQ-TREE2 --fast (LG+G4)", iq))
t0 = Tree(cached, format=1)
for lf in t0:
    lf.name = clean(lf.name)
for tf in host_trees:
    t1 = Tree(tf, format=1)
    for lf in t1:
        lf.name = clean(lf.name)
    keep = sorted(set(t0.get_leaf_names()) & set(t1.get_leaf_names()))
    a, b = t0.copy(), t1.copy()
    a.prune(keep, preserve_branch_length=True)
    b.prune(keep, preserve_branch_length=True)
    res["cohort_rf"].append(dict(rf=int(a.robinson_foulds(b, unrooted_trees=True)[0]), max_rf=int(a.robinson_foulds(b, unrooted_trees=True)[1])))
print("① 完成", json.dumps(res["asr"], ensure_ascii=False))
# ── ② 基因树 ──
host_cache = [t0] + [None] * REPS
for k in range(REPS):
    t1 = Tree(host_trees[k], format=1)
    for lf in t1:
        lf.name = clean(lf.name)
    host_cache[k + 1] = t1
Hd = []
for ht in host_cache:                                          # [0] = 缓存宿主树, [1..REPS] = 重建的宿主树
    hp = ht.copy()
    hp.prune(common, preserve_branch_length=True)
    Hd.append(patristic(hp, common))
iu = np.triu_indices(len(common), 1)
rho_rep = [dict() for _ in range(REPS + 1)]
for g in GENES:
    aln = "%s/f3cophylo/genes/%s.aln" % (V + "/03_results", g)
    cg = Tree("%s/f3cophylo/genes/%s.tree" % (V + "/03_results", g), format=1)
    cg.prune(common, preserve_branch_length=True)
    rho_rep[0][g] = float(spearmanr(Hd[0][iu], patristic(cg, common)[iu])[0])
    for k in range(REPS):
        tf = "%s/%s_rebuild%d.tree" % (OUT, g, k)
        if not os.path.exists(tf):
            with open(tf, "w") as fo:
                subprocess.run(["nice", "-n", "10", VFT, "-nt", "-gtr", "-gamma", "-threads", "16", aln], stdout=fo, stderr=subprocess.DEVNULL, check=True)
        gt = Tree(tf, format=1)
        gt.prune(common, preserve_branch_length=True)
        rho_rep[k + 1][g] = float(spearmanr(Hd[k + 1][iu], patristic(gt, common)[iu])[0])
for g in GENES:
    res["rho"][g]["cached"] = rho_rep[0][g]
    res["rho"][g]["rebuilds"] = [rho_rep[k + 1][g] for k in range(REPS)]
for k in range(REPS + 1):
    order = sorted(GENES, key=lambda g: -rho_rep[k][g])
    res["oxa_rank"].append(order.index("OXA") + 1)
json.dump(res, open(OUT + "/tree_sensitivity.json", "w"), ensure_ascii=False, indent=1)
print("② 完成; OXA ρ 排名(缓存宿主+缓存基因树, 然后三次全重建):", res["oxa_rank"])
print("DONE")
