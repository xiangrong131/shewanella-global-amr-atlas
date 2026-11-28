#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
F5d 数据准备 —— 两个最大连通分量(A1 染色体 / A3 质粒)的代表区域: 基因箭头 + 相邻行同源带, 箭头深浅 = 该 CDS 的同源物在整个分量里出现的区域数占比
INPUT  : v10 source_data/V10_F4_representative_{seqs,genes,links}.tsv(每个分量每个物种取一个代表区域; v10 选的)
         v10 source_data/V10_F4_component_selection.tsv
OUTPUT : 03_results/f5/{synteny_rows,synteny_genes,synteny_links,synteny_labels}.tsv · synteny_stats.json

口径:
  · 行 = v10 代表区域(14 条: A1 染色体 10 个物种 + A3 质粒 4 个物种)。行内相邻行之间有同源带(蛋白 DIAMOND ≥80% 一致, 与 F5a 的 Dice 同一套一对一匹配)。
  · 行方向: v10 表里的行是各自基因组方向; 为了让相邻行的同源带尽量不交叉, 我**只做显示翻转**(贪心: 以第一行为准, 逐行选使与上一行
    同源带多数同向的方向); 翻转不改任何统计量, 翻转后同向带占比写进 synteny_stats.json。
  · 箭头着色 = 占有率(occupancy / 该分量的区域数): v10 的同源群(hg)在**整个分量**(A1 共 16 个区域, A3 共 9 个)里有同源物的区域数, 与 F5a 的
    Dice 是同一套一对一蛋白匹配(≥80% 一致, ≥70% 覆盖)。深 = 分量内共有, 浅 = 该区域私有。
    ⚠️ 我先试过按 COG 功能组着色: tra/trb 接合基因在 eggNOG 里大多落在 S/无类别, 会被画成 Unknown(A1 的 766 个 CDS 里 360 个 Unknown),
    把接合装置显示成"未知功能"是误导, 所以改用占有率; 基因名取 Bakta 的 gene 符号(标准注释, 不是我的关键词)。
  · 基因名只标每块第一行、Bakta 符号 ≤6 字符的最长几个(间距 ≥7 kb 才标), 其余不标。
"""
import collections, json, os, sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vstyle as vs

G = vs.G
V11 = vs.W
S10 = G + "/GigaScience_revision_v10_20260930/source_data"
OUT = V11 + "/03_results/f5"
stats = {}

seqs = pd.read_csv(S10 + "/V10_F4_representative_seqs.tsv", sep="\t")
genes = pd.read_csv(S10 + "/V10_F4_representative_genes.tsv", sep="\t")
links = pd.read_csv(S10 + "/V10_F4_representative_links.tsv", sep="\t")
comp = pd.read_csv(S10 + "/V10_F4_component_selection.tsv", sep="\t")
assert len(seqs) == 14 and len(genes) == 1061 and len(links) == 538
assert set(genes.seq_id) == set(seqs.seq_id) and (links.seq_id.isin(seqs.seq_id) & links.seq_id2.isin(seqs.seq_id)).all()
seqs = seqs.sort_values("order").reset_index(drop=True)
order = {s: i for i, s in enumerate(seqs.seq_id)}
cl = dict(zip(seqs.seq_id, seqs.cluster))
bad = [(a, b) for a, b in zip(links.seq_id, links.seq_id2) if abs(order[a] - order[b]) != 1 or cl[a] != cl[b]]
assert not bad, "同源带不在同分量的相邻行之间: %s" % bad[:3]

# ── 占有率 ──
ncomp = dict(zip(comp.cluster, comp.n_regions))
genes["n_regions_in_component"] = genes.cluster.map(ncomp)
assert (genes.occupancy >= 1).all() and (genes.occupancy <= genes.n_regions_in_component).all(), "occupancy 超过分量区域数"
genes["occ_frac"] = genes.occupancy / genes.n_regions_in_component
genes["sym"] = genes.gene.map(lambda v: "" if (not isinstance(v, str) or v in ("-",)) else v)

# ── 显示翻转(贪心) ──
o = {seqs.seq_id[0]: 1}
L = dict(zip(seqs.seq_id, seqs.length))
for k in range(1, len(seqs)):
    a, b = seqs.seq_id[k - 1], seqs.seq_id[k]
    if cl[a] != cl[b]:
        o[b] = 1
        continue
    sub = links[((links.seq_id == a) & (links.seq_id2 == b)) | ((links.seq_id == b) & (links.seq_id2 == a))]
    s = sum((1 if x == "+" else -1) * o[a] for x in sub.strand)
    o[b] = 1 if s >= 0 else -1


def flip(start, end, length):
    return length - end + 1, length - start + 1


g = genes.copy()
g["x0"], g["x1"], g["st"] = g.start, g.end, g.strand
for sid, oo in o.items():
    if oo == -1:
        m = g.seq_id == sid
        s2, e2 = flip(g.loc[m, "start"], g.loc[m, "end"], L[sid])
        g.loc[m, "x0"], g.loc[m, "x1"] = s2, e2
        g.loc[m, "st"] = g.loc[m, "strand"].map({"+": "-", "-": "+"})
lk = links.copy()
lk["a0"], lk["a1"], lk["b0"], lk["b1"] = lk.start, lk.end, lk.start2, lk.end2
for sid, oo in o.items():
    if oo == -1:
        m = lk.seq_id == sid
        lk.loc[m, "a0"], lk.loc[m, "a1"] = flip(lk.loc[m, "start"], lk.loc[m, "end"], L[sid])
        m2 = lk.seq_id2 == sid
        lk.loc[m2, "b0"], lk.loc[m2, "b1"] = flip(lk.loc[m2, "start2"], lk.loc[m2, "end2"], L[sid])
lk["strand_disp"] = [("+" if ((x == "+") == (o[a] * o[b] == 1)) else "-") for x, a, b in zip(lk.strand, lk.seq_id, lk.seq_id2)]
stats["orientation"] = dict(flipped_rows=[s for s, v in o.items() if v == -1],
                            frac_plus_links_before=float((links.strand == "+").mean()), frac_plus_links_after=float((lk.strand_disp == "+").mean()))
# 复核: 翻转后基因坐标仍落在 [1, length]
assert (g.x0 >= 1).all() and (g.x1 <= g.seq_id.map(L)).all()

# ── 基因名标签: 每块第一行 ──
lab_rows = []
for cluster, grp in seqs.groupby("cluster"):
    first = grp.sort_values("order").seq_id.iloc[0]
    gg = g[(g.seq_id == first)].copy()
    gg["len"] = gg.x1 - gg.x0 + 1
    gg = gg[(gg.sym != "") & (gg.sym.str.len() <= 6)].drop_duplicates("sym").sort_values("len", ascending=False)
    picked = []
    for r in gg.itertuples():
        xm = (r.x0 + r.x1) / 2.0
        if all(abs(xm - p) >= 7000 for p in picked):
            picked.append(xm)
            lab_rows.append(dict(cluster=cluster, seq_id=first, text=r.sym, x_mid=xm, strand=r.st, occ_frac=r.occ_frac))
        if len(picked) >= 10:
            break
labs = pd.DataFrame(lab_rows)
rows = seqs.copy()
rows["short"] = rows.species.str.replace("Shewanella ", "S. ")
rows["flipped"] = rows.seq_id.map(lambda s: int(o[s] == -1))
rows.to_csv(OUT + "/synteny_rows.tsv", sep="\t", index=False)
g.to_csv(OUT + "/synteny_genes.tsv", sep="\t", index=False)
lk.to_csv(OUT + "/synteny_links.tsv", sep="\t", index=False)
labs.to_csv(OUT + "/synteny_labels.tsv", sep="\t", index=False)

stats["blocks"] = {}
for cluster, grp in seqs.groupby("cluster"):
    sel = comp[comp.cluster == cluster].iloc[0]
    gg = g[g.cluster == cluster]
    stats["blocks"][cluster] = dict(location=str(grp.location.iloc[0]), n_rows=int(len(grp)), n_regions_in_component=int(sel.n_regions), n_species_in_component=int(sel.n_species),
                                    n_projects_in_component=int(sel.n_projects), n_cds=int(len(gg)),
                                    occ_frac_median=float(gg.occ_frac.median()), n_cds_in_all_component_regions=int((gg.occupancy == gg.n_regions_in_component).sum()),
                                    n_cds_private=int((gg.occupancy == 1).sum()), n_cds_tra_trb_vir=int(gg.sym.str.match(r"^(tra|trb|vir)").sum()),
                                    mean_occ_frac_tra=float(gg[gg.sym.str.match(r"^(tra|trb|vir)")].occ_frac.mean()) if gg.sym.str.match(r"^(tra|trb|vir)").any() else None,
                                    n_links=int(((lk.seq_id.map(cl) == cluster)).sum()),
                                    identity=dict(min=float(lk[lk.seq_id.map(cl) == cluster].identity.min()), median=float(lk[lk.seq_id.map(cl) == cluster].identity.median()),
                                                  max=float(lk[lk.seq_id.map(cl) == cluster].identity.max())),
                                    length_kb=dict(min=float(grp.length.min() / 1000), max=float(grp.length.max() / 1000)))
stats["totals"] = dict(n_cds=int(len(g)), n_labels=int(len(labs)))
json.dump(stats, open(OUT + "/synteny_stats.json", "w"), indent=1, ensure_ascii=False)
print(json.dumps(stats, indent=1, ensure_ascii=False))
print(labs.to_string())
