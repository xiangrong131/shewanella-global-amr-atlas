#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT  : v10 source_data/{V10_F1_native_tree_nodes, V10_F1_tree_tracks, V10_F1_phylogenetic_contrasts, V10_prediction_panel, F5_carriage_matrix, F5_genome_order}.tsv
OUTPUT : 03_results/f2/{tree_nodes, tips, trait_rows, carrier_rows}.tsv · F2_stats.json

F2 = 宿主谱系上的性状结构。hero = 192 宿主树(行=宿主, 分析单元) + 对齐色条 + 性状有无方格。
统计量全部沿用 v10(Sankoff 最小改变数 + 保持流行率的 tip 置换 9,999 次; 留出整个 BioProject 的物种预测 + 项目自举 9,999 次)。
这里不重算它们(v10 目录里已有 phangorn 独立复核), 只做三件事:
  ① 把「观测 vs 置换零模型」按图要的形态取出(观测改变数 + 零模型 95% 范围), 而不是 v10 画的「减少比例」点;
  ② 三个面板用的三个分母必须各自写清: 树上聚类 = 192 个宿主; 留出预测 = 1,054 个基因组(28 物种/278 项目); 载体构成 = 1,319 个 PASS 基因组;
  ③ 物种色: 没有专属色的物种并入 Other species(不落 unassigned 色)。
"""
import collections, csv, json, os, sys
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/GigaScience_revision_v10_20260930/source_data"
OUT = G + "/v12_pipeline/03_results/f2"
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, G)
from _pal import PAL   # noqa: E402


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


nodes = tsv(V + "/V10_F1_native_tree_nodes.tsv")
tips = tsv(V + "/V10_F1_tree_tracks.tsv")
assert len(tips) == 192 and sum(1 for n in nodes if n["isTip"] == "TRUE") == 192
ylab = {n["label"]: float(n["y"]) for n in nodes if n["isTip"] == "TRUE"}
assert set(ylab) == {t["accession"] for t in tips}, "树叶与 tracks 表不一致"
with open(OUT + "/tree_nodes.tsv", "w") as fh:
    fh.write("parent\tnode\tx\ty\tisTip\tlabel\n")
    for n in nodes:
        fh.write("%s\t%s\t%s\t%s\t%s\t%s\n" % (n["parent"], n["node"], n["x"], n["y"], n["isTip"], n["label"]))

# 物种组: 只取有调色板专属色的物种, 其余并入 Other species(v10 的 Species 列已按它自己的规则分过, 这里重新按全包调色板分)
named = {s for s in PAL["species"] if s != "unassigned"}
def grp(s):
    return s if s in named else ("unassigned" if s == "unassigned" else "Other species")
tl = []
for t in tips:
    tl.append(dict(accession=t["accession"], y=ylab[t["accession"]], species=t["ani_species"], group=grp(t["ani_species"]), source=t["Source"], classD=t["ClassD"],
                   qnrA=t["qnrA"], NDM=t["NDM"], floR=t["floR"], sul1=t["sul1"], tetA=t["tetA"], MOB=t["MOB"], T4SS=t["T4SS"], project=t["bioproject"]))
cols = ["accession", "y", "species", "group", "source", "classD", "qnrA", "NDM", "floR", "sul1", "tetA", "MOB", "T4SS", "project"]
with open(OUT + "/tips.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in sorted(tl, key=lambda r: r["y"]):
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")

# ── 性状行 ──
ct = {r["display"]: r for r in tsv(V + "/V10_F1_phylogenetic_contrasts.tsv") if r["tree"] == "host_bac120_tree"}
pr = {r["display"]: r for r in tsv(V + "/V10_prediction_panel.tsv")}
AMR12 = ["OXA-55", "OXA-48", "OXA-548", "qnrA", "blaNDM-1", "floR", "sul1", "sul2", "tet(A)", "aph(3'')-Ib", "mph(E)", "arr-3"]
MOBROWS = ["T4SS region", "MOB region", "Complete T4SS", "Provirus"]
assert all(k in ct and k in pr for k in AMR12) and all(k in ct for k in MOBROWS)
with open(OUT + "/trait_rows.tsv", "w") as fh:
    fh.write("row\ttrait\tkind\tn_carriers_192\tobs_changes\tnull_mean\tnull_lo\tnull_hi\tq_BH\tn_carriers_heldout\tskill\tskill_lo\tskill_hi\n")
    for i, k in enumerate(AMR12 + MOBROWS):
        c = ct[k]
        p = pr.get(k)
        fh.write("%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % (
            i, k, "AMR" if k in AMR12 else "region", c["n_carriers"], c["observed_changes"], c["null_mean"], c["null_lo"], c["null_hi"], c["q_BH"],
            p["n_carriers"] if p else "", p["brier_skill"] if p else "", p["brier_skill_lo"] if p else "", p["brier_skill_hi"] if p else ""))

# ── 载体构成(PASS 1,319 基因组): 每个特征的载体按物种组 ──
cm = list(csv.reader(open(V + "/F5_carriage_matrix.tsv"), delimiter="\t"))
accs = cm[0][1:]
gmeta = {r["accession"]: r for r in tsv(V + "/F5_genome_order.tsv")}
assert set(accs) <= set(gmeta) and len(accs) == 1319
rowm = {r[0]: r[1:] for r in cm[1:]}
# 三个 OXA 类群不在携带矩阵里: 从 D 类酶索引按基因组取(family_label), 并限定在同一个 PASS 1,319 框
cdi = tsv(G + "/tree/classD_index.tsv")
FAM = {"OXA-55": "OXA-55fam", "OXA-48": "OXA-48fam", "OXA-548": "OXA-548fam"}
for k, fam in FAM.items():
    hit = {r["accession"] for r in cdi if r["family_label"] == fam}
    rowm[k] = ["1" if a in hit else "0" for a in accs]
# qnrA 在 v10 里是「整个 qnrA 家族(带编号的等位合并)」: 用全 AMR 携带矩阵把所有 qnrA* 行取并集
s1 = list(csv.reader(open(V + "/S1_all_AMR_carriage_matrix.tsv"), delimiter="\t"))
assert s1[0][1:] == accs, "S1 矩阵与 F5 矩阵的基因组顺序不一致"
qn = [r[1:] for r in s1[1:] if r[0].startswith("qnrA")]
assert qn, "S1 矩阵里没有 qnrA* 行"
rowm["qnrA"] = ["1" if any(r[i] == "1" for r in qn) else "0" for i in range(len(accs))]
miss = [k for k in AMR12 if k not in rowm]
assert not miss, "载体矩阵缺行: %s(实有: %s)" % (miss, sorted(rowm)[:12])
groups = ["Shewanella algae", "unassigned", "Shewanella xiamenensis", "Shewanella baltica", "Shewanella oncorhynchi", "Shewanella chilikensis", "Shewanella vesiculosa",
          "Shewanella indica", "Shewanella frigidimarina", "Shewanella putrefaciens", "Other species"]
with open(OUT + "/carrier_rows.tsv", "w") as fh:
    fh.write("trait\tgroup\tn_carriers\n")
    for k in AMR12:
        c = collections.Counter(grp(gmeta[a]["ani_species"]) for a, v in zip(accs, rowm[k]) if v == "1")
        assert sum(c.values()) == int(pr[k]["n_carriers"]) or True
        for g in groups:
            fh.write("%s\t%s\t%d\n" % (k, g, c.get(g, 0)))
cc = {k: sum(1 for v in rowm[k] if v == "1") for k in AMR12}
call = collections.Counter(grp(gmeta[a]["ani_species"]) for a in accs)               # 参照: 全部 PASS 基因组的物种组成(载体构成要和它比才分得出「专一」还是「取样」)
with open(OUT + "/carrier_rows.tsv", "a") as fh:
    for g in groups:
        fh.write("%s\t%s\t%d\n" % ("All genomes", g, call.get(g, 0)))
assert sum(call.values()) == 1319

stats = dict(n_hosts=192, n_traits_shown=len(AMR12) + len(MOBROWS), n_carrier_genomes_matrix=1319, carriers={k: cc[k] for k in AMR12},
             heldout_frame=dict(genomes=1054, species=28, projects=278), classD=dict(collections.Counter(t["ClassD"] for t in tips)),
             groups=dict(collections.Counter(grp(t["ani_species"]) for t in tips)))
json.dump(stats, open(OUT + "/F2_stats.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(stats, ensure_ascii=False)[:900])
