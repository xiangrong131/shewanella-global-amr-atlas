#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v25 · F4 b 的数据: 84 个 blaNDM-1 携带者基因组在全队列 ML 树上的子树(保持真枝长)+ 与树行对齐的轨道(物种组 · 结构类型 A–H · 样本来源 · 完整基因组)。
INPUT : 03_results/f3asr/tree_rooted.nwk(全队列 1,319 个基因组的有根 ML 树, 与 F3 a 同一棵) · f_ndm1/windows/windows.tsv · f_ndm1/sv/{sv_windows,sv_types}.tsv ·
        f_lineage/lineage.tsv · f1r/{genomes.tsv, stats.json}
OUTPUT: 03_results/f_ndm1/panels/{tree_nodes.tsv, tree_tips.tsv, tree_stats.json}

单位: 一行 = 一个携带者基因组(windows.tsv 里 symbol == blaNDM-1 的 84 行; 另外 2 个 blaNDM 等位未解的窗口不画, 与 prep_f4_panels.py 的 carr 同口径)。
树: 把全队列树剪到这 84 个叶, 枝长保持(ete3 prune(preserve_branch_length=True)); 子节点按(叶数从多到少, 叶内最小登记号)排序 —— 与被画的任何性状无关, 同一输入必得同一行序;
    x = 到根的累计枝长(取 f3asr 树的单位, 替换数 / 位点), y = 叶序号; 内部节点的 y = 第一个与最后一个子节点 y 的中点。
轨道: 物种组 = lineage.tsv 的 group · 结构类型 = sv_types.tsv 的名次字母(与 F4 a 同一把尺: 窗口数从多到少) · 来源 = f1r/genomes.tsv 的 niche_group(与 F1 c 同一映射) · 完整基因组 = windows.tsv 的 level。
"""
import collections, csv, json, os

from ete3 import Tree

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
R = V + "/03_results"
N = R + "/f_ndm1"
OUT = N + "/panels"
os.makedirs(OUT, exist_ok=True)


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


wins = tsv(N + "/windows/windows.tsv")
sv = {r["wid"]: r for r in tsv(N + "/sv/sv_windows.tsv")}
types = tsv(N + "/sv/sv_types.tsv")
lin = {r["accession"]: r for r in tsv(R + "/f_lineage/lineage.tsv")}
gen = {r["accession"]: r for r in tsv(R + "/f1r/genomes.tsv")}
st = json.load(open(R + "/f1r/stats.json"))
LET = "ABCDEFGH"
assert len(types) == len(LET) and [int(t["n_genomes"]) for t in types] == sorted((int(t["n_genomes"]) for t in types), reverse=True), "类型名次与字母的约定变了"
TLET = {t["sv"]: LET[i] for i, t in enumerate(types)}
assert len(wins) == 86 and all(w["wid"] in sv and w["accession"] in lin and w["accession"] in gen for w in wins)
carr = [w for w in wins if w["symbol"] == "blaNDM-1"]
assert len(carr) == 84 and len({w["accession"] for w in carr}) == 84
SRC_ORDER = [s for s in st["niche_order"] if any(gen[w["accession"]]["niche_group"] == s for w in carr)]
assert {gen[w["accession"]]["niche_group"] for w in carr} == set(SRC_ORDER), "来源类别与 f1r 的 niche_order 对不上"

# ── 子树 ──
t = Tree(R + "/f3asr/tree_rooted.nwk", format=1)
tips_all = {l.name for l in t.iter_leaves()}
keep = sorted(w["accession"] for w in carr)
assert set(keep) <= tips_all, "携带者不在全队列树里: %s" % sorted(set(keep) - tips_all)
t.prune(keep, preserve_branch_length=True)
assert len(t) == 84 and all(n.is_leaf() or len(n.children) >= 2 for n in t.traverse()), "剪枝后不应有单子节点"
for n in t.traverse("postorder"):
    n.add_feature("nleaf", 1 if n.is_leaf() else sum(c.nleaf for c in n.children))
    n.add_feature("minname", n.name if n.is_leaf() else min(c.minname for c in n.children))
rows, order_tips = [], []


def walk(n, parent_id, x_parent):
    """先序走一遍: 给每个节点编号、记 x、按排序键放 y; 返回 y。"""
    nid = len(rows)
    x = x_parent + (0.0 if n is t else float(n.dist))
    rec = dict(node=nid, parent=parent_id if parent_id is not None else nid, x=x, y=None, is_tip=int(n.is_leaf()), label=n.name if n.is_leaf() else "", blen=0.0 if n is t else float(n.dist))
    rows.append(rec)
    if n.is_leaf():
        rec["y"] = float(len(order_tips))
        order_tips.append(n.name)
        return rec
    ch = sorted(n.children, key=lambda c: (-c.nleaf, c.minname))
    cr = [walk(c, nid, x) for c in ch]
    rec["y"] = (cr[0]["y"] + cr[-1]["y"]) / 2.0
    return rec


walk(t, None, 0.0)
assert len(order_tips) == 84 and sorted(order_tips) == keep
with open(OUT + "/tree_nodes.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("node\tparent\tx\ty\tis_tip\tlabel\tblen\n")
    for r in rows:
        fh.write("%d\t%d\t%.8f\t%.4f\t%d\t%s\t%.8f\n" % (r["node"], r["parent"], r["x"], r["y"], r["is_tip"], r["label"], r["blen"]))
wby = {w["accession"]: w for w in carr}
cols = ["row", "accession", "species", "group", "lineage", "type", "source", "level", "complete", "country", "year", "project"]
with open(OUT + "/tree_tips.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\t".join(cols) + "\n")
    for i, a in enumerate(order_tips):
        w, g = wby[a], gen[a]
        fh.write("\t".join(str(v) for v in (i, a, w["species"], lin[a]["group"], lin[a]["lineage"], TLET[sv[w["wid"]]["sv"]], g["niche_group"], w["level"], int(w["level"] == "Complete Genome"),
                                            w["country"].split(":")[0], w["year"], w["project"])) + "\n")
# ── 汇总 ──
lins = [lin[a]["lineage"] for a in order_tips]
runs = 1 + sum(1 for i in range(1, len(lins)) if lins[i] != lins[i - 1])
xs = {r["node"]: r["x"] for r in rows}
tip_x = [r["x"] for r in rows if r["is_tip"]]
tc = collections.Counter(TLET[sv[wby[a]["wid"]]["sv"]] for a in order_tips)
stats = dict(n_tips=len(order_tips), n_lineages=len(set(lins)), n_lineage_runs=runs, tree_height=max(tip_x), tree_min_tip=min(tip_x), n_nodes=len(rows),
             n_groups=len({lin[a]["group"] for a in order_tips}), groups=sorted({lin[a]["group"] for a in order_tips}), sources=SRC_ORDER,
             per_source={s: sum(1 for a in order_tips if gen[a]["niche_group"] == s) for s in SRC_ORDER},
             per_type={k: tc.get(k, 0) for k in LET}, n_complete=sum(1 for a in order_tips if wby[a]["level"] == "Complete Genome"),
             n_country=len({wby[a]["country"].split(":")[0] for a in order_tips}), countries=dict(collections.Counter(wby[a]["country"].split(":")[0] or "NA" for a in order_tips)),
             years=dict(sorted(collections.Counter(wby[a]["year"] for a in order_tips).items())), tree_file="f3asr/tree_rooted.nwk", n_tree_tips_all=len(tips_all))
json.dump(stats, open(OUT + "/tree_stats.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps({k: v for k, v in stats.items() if k not in ("per_type",)}, ensure_ascii=False))
print("types", stats["per_type"])
