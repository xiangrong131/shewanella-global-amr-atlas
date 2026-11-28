#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
F3 数据准备 —— 参考锚定的 D 类酶树 + 谱系归属 + 最近参考 + 两两一致性 + 逐列保守度 + 精确已收录等位
INPUT  : 03_results/classd_refs/{refs.treefile, refs.mldist, aln.faa, trim.faa, rep_set.tsv, ref_set.tsv}
         v10 source_data/F2_unique_membership.tsv (AMRFinderPlus 对每条蛋白报告的 closest reference accession)
         AMRFinderPlus 2026-05-15.1 AMRProt.fa(给队列做注释的库版本; 取全部 blaOXA 条目 1,407 条作"已收录等位"池)
OUTPUT : 03_results/f3/{tips.tsv, tree_nodes.tsv, tree_rooted.nwk, lineage_check.tsv, nearest_ref.tsv, catalogue_match.tsv,
         pair_identity_hist.tsv, conservation.tsv, motifs.tsv, ref_labels.tsv, F3_stats.json}
环境变量 F3_REFS / F3_OUT 只给改版面时拿旧树试跑用(默认走正式目录)。

口径(写在这里, 图注与台账引用):
  · 树 = IQ-TREE2 的 ML 树(refs.treefile, 1000 UFBoot + 1000 SH-aLRT); 展示用 midpoint 生根 —— **展示选择, 不是推断**
    (没有非 D 类外群); 生根在全树上做、不剪枝不折叠; 支持值按**分裂(bipartition)**重挂, 不按节点名
    (重新生根会让沿根路径的节点名错位)。
  · 谱系(lineage) = AMRFinderPlus 的家族标签(OXA-48 / OXA-55 / OXA-548); 标签为泛类 blaOXA 的 19 个代表按 AMRFinderPlus 报告的
    **最近已收录等位**再分: 最近等位是 OXA-900 者 = "OXA-900-like"(12 个); 最近等位属 OXA-1/-2/-9/-10 家族者 = "Acquired-type"(7 个)。
    参考序列同理(见 REF_LINEAGE)。**这个细分只用于 F3**; F2 仍用 AMRFinderPlus 的 4 类(OXA-48/55/548/Other class D)。
  · "精确已收录" = 该代表的氨基酸序列与 AMRProt 池里某条完全相同(逐字符); 不用 AMRFinderPlus 的 pct_identity, 因为后者
    受报告阈值截断(只报告过阈值的命中), 并且不含覆盖度。
  · 一致性 = 比对中两条序列**同时非空位**的列上相同残基比例(要求 ≥100 个共同列); 覆盖 = 共同列/较短序列长度。
  · 逐列保守度 = 谱系内多数残基占非空位序列的比例; 谱系内空位 >50% 的列遮蔽。以唯一序列为单位, 不按拷贝数加权。
"""
import collections, json, os, re, sys
import numpy as np
import pandas as pd
from ete3 import Tree

G = "${SHEWANELLA_DATA_DIR:-./data}"
V11 = G + "/v12_pipeline"
W = os.environ.get("F3_REFS", V11 + "/03_results/classd_refs")
OUT = os.environ.get("F3_OUT", V11 + "/03_results/f3")
V10 = G + "/GigaScience_revision_v10_20260930/source_data"
DBVER = "2026-05-15.1"
AMR = "${CONDA_PREFIX:-/opt/conda}/envs/amrfinder/share/amrfinderplus/data/%s/AMRProt.fa" % DBVER
os.makedirs(OUT, exist_ok=True)

LINEAGES = ["OXA-48-like", "OXA-55-like", "OXA-548-like", "OXA-900-like", "Acquired-type"]
OTHER_REF = "Other reference"
FAM_LIN = {"blaOXA-48_fam": "OXA-48-like", "blaOXA-55_fam": "OXA-55-like", "blaOXA-548_fam": "OXA-548-like"}
FAM_ACQ = {"blaOXA-1_fam", "blaOXA-2_fam", "blaOXA-9_fam", "blaOXA-10_fam"}
GROUP_LIN = {"OXA-48": "OXA-48-like", "OXA-55": "OXA-55-like", "OXA-548": "OXA-548-like"}
stats = {"amrfinder_db": DBVER}


def fasta(p):
    d, h = collections.OrderedDict(), None
    for ln in open(p):
        ln = ln.rstrip("\n")
        if ln.startswith(">"):
            h = ln[1:].split()[0]
            d[h] = []
        elif h:
            d[h].append(ln.strip())
    return collections.OrderedDict((a, "".join(b)) for a, b in d.items())


# ---------------------------------------------------------------- 1 输入与断言
rep = pd.read_csv(W + "/rep_set.tsv", sep="\t")
ref = pd.read_csv(W + "/ref_set.tsv", sep="\t")
assert len(rep) == 248 and rep.seq_id.is_unique and ref.acc.is_unique
t0 = Tree(W + "/refs.treefile", format=1)
leaves0 = [l.name for l in t0]
assert len(leaves0) == len(set(leaves0)) == len(rep) + len(ref)
s_tips = {"S|" + s: s for s in rep.seq_id}
assert set(s_tips) == {l for l in leaves0 if l.startswith("S|")}, "S 叶与 rep_set 不一致"
assert {l.split("|")[1] for l in leaves0 if l.startswith("REF|")} == set(ref.acc), "REF 叶与 ref_set 不一致"
stats["n_tips"] = dict(total=len(leaves0), shewanella_unique=len(rep), reference=len(ref))

# AMRProt 池(全部 blaOXA 条目) —— 与注释同一版本
pool = {}
for h, s in fasta(AMR).items():
    f = h.split("|")
    if f[3].startswith("blaOXA"):
        pool[f[0]] = dict(symbol=f[3], family=f[4], seq=s.replace("*", ""))
seq2alleles = collections.defaultdict(list)
for a, r in pool.items():
    seq2alleles[r["seq"]].append(r["symbol"])
stats["pool"] = dict(n_alleles=len(pool), n_distinct_sequences=len(seq2alleles))

# 每个代表的 AMRFinderPlus 最近已收录等位(representative 自己那一行)
mem = pd.read_csv(V10 + "/F2_unique_membership.tsv", sep="\t")
rp = mem[mem.representative == mem.seq_id].drop_duplicates("representative").set_index("representative")
assert len(rp) == 248 and set(rp.index) == set(rep.seq_id)
assert set(rp.closest_ref) <= set(pool), "closest_ref 不在 %s 的 AMRProt" % DBVER
spread = mem.groupby("representative").pct_identity.agg(lambda x: x.max() - x.min())
assert (spread <= 1e-9).all(), "同一代表的成员 pct_identity 不一致"


def rep_lineage(sid):
    g = rep.set_index("seq_id").group[sid]
    if g in GROUP_LIN:
        return GROUP_LIN[g]
    a = pool[rp.closest_ref[sid]]
    if a["family"] in FAM_ACQ:
        return "Acquired-type"
    if a["symbol"] == "blaOXA-900":
        return "OXA-900-like"
    raise AssertionError("泛类代表无法归入细分谱系: %s -> %s" % (sid, a))


def ref_lineage(acc):
    r = ref.set_index("acc").loc[acc]
    if r.family in FAM_LIN:
        return FAM_LIN[r.family]
    if r.symbol == "blaOXA-900":
        return "OXA-900-like"
    if r.family in FAM_ACQ:
        return "Acquired-type"
    return OTHER_REF


def tip_lineage(name):
    return rep_lineage(name[2:]) if name.startswith("S|") else ref_lineage(name.split("|")[1])


lin_of = {n: tip_lineage(n) for n in leaves0}
stats["lineage_sizes"] = {l: dict(unique_proteins=int(sum(1 for n in leaves0 if n.startswith("S|") and lin_of[n] == l)),
                                  references=int(sum(1 for n in leaves0 if n.startswith("REF|") and lin_of[n] == l)))
                          for l in LINEAGES + [OTHER_REF]}
rep_idx = rep.set_index("seq_id")
stats["lineage_sizes_seq"] = {l: dict(sequences=int(sum(int(rep_idx.n_sequences[n[2:]]) for n in leaves0 if n.startswith("S|") and lin_of[n] == l)),
                                      species=int(len({s for n in leaves0 if n.startswith("S|") and lin_of[n] == l for s in str(rep_idx.species[n[2:]]).split(";")})))
                              for l in LINEAGES}

# ---------------------------------------------------------------- 2 支持值(按分裂重挂)后 midpoint 生根
ALL = frozenset(leaves0)
lab = {}
for n in t0.traverse():
    if n.is_leaf() or n.is_root():
        continue
    cl = frozenset(x.name for x in n)
    if not n.name:                       # IQ-TREE 把完全相同(修剪后比对)的序列去重建树、最后加回时新建的内部节点没有支持值
        continue
    m = re.fullmatch(r"([\d.]+)/([\d.]+)", n.name)
    assert m, "支持值格式异常: %r" % n.name
    lab[cl] = (float(m.group(1)), float(m.group(2)))
    lab[ALL - cl] = lab[cl]
t = t0.copy()
t.set_outgroup(t.get_midpoint_outgroup())
t.ladderize()
assert sorted(l.name for l in t) == sorted(leaves0)
stats["midpoint_root"] = dict(child_sizes=[len(c) for c in t.children],
                              child_lineages=[dict(collections.Counter(lin_of[l.name] for l in c)) for c in t.children])
for i, n in enumerate(t.traverse("preorder")):
    n.add_feature("nid", i)
nodes = []
for n in t.traverse("preorder"):
    lv = [l.name for l in n]
    ls = {lin_of[x] for x in lv}
    cl = frozenset(lv)
    a, u = lab.get(cl, (np.nan, np.nan)) if (not n.is_leaf() and not n.is_root()) else (np.nan, np.nan)
    nodes.append(dict(nid=n.nid, parent=(n.up.nid if n.up else -1), name=(n.name if n.is_leaf() else ""), dist=n.dist,
                      depth=t.get_distance(n) if not n.is_root() else 0.0, n_leaves=len(lv), is_leaf=int(n.is_leaf()),
                      aLRT=a, UFBoot=u, lineage=(next(iter(ls)) if len(ls) == 1 else "mixed"),
                      has_S=int(any(x.startswith("S|") for x in lv)), has_REF=int(any(x.startswith("REF|") for x in lv))))
nodes = pd.DataFrame(nodes)
inner = nodes[(nodes.is_leaf == 0) & (nodes.parent != -1)]
# 没有支持值的内部节点必须是「加回的完全相同序列」: 其全部后代叶在修剪后比对(trim.faa, IQ-TREE 的输入)里序列逐字符相同
_trim = fasta(W + "/trim.faa")
_nid_clade = {n.nid: [x.name for x in n] for n in t.traverse("preorder")}
_unsup = inner[inner.UFBoot.isna()]
_bad = [int(r.nid) for r in _unsup.itertuples() if len({_trim[x] for x in _nid_clade[int(r.nid)]}) != 1]
assert not _bad, "有内部节点没挂上支持值, 且其后代在修剪比对里并不相同: %s" % _bad[:5]
stats["unsupported_internal_nodes_identical_trimmed_seq"] = int(len(_unsup))
nodes.to_csv(OUT + "/tree_nodes.tsv", sep="\t", index=False)
open(OUT + "/tree_rooted.nwk", "w").write(t.write(format=1) + "\n")
order = [l.name for l in t.iter_leaves()]
pos = {nm: i for i, nm in enumerate(order)}
tn = {l.name: l for l in t}

# ---------------------------------------------------------------- 3 比对 → 一致性 / 最近参考
aln = fasta(W + "/aln.faa")
assert set(aln) == set(leaves0)
names = list(aln)
A = np.array([[ord(c) for c in aln[n]] for n in names], dtype=np.uint8)
GAP = ord("-")
Lq = np.array([int((A[i] != GAP).sum()) for i in range(len(names))])
idx = {n: i for i, n in enumerate(names)}
nonconst = A != GAP
N = len(names)
IDN = np.full((N, N), np.nan)
COV = np.zeros((N, N))
for i in range(N):
    both = nonconst[i][None, :] & nonconst
    same = (A[i][None, :] == A) & both
    nb = both.sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        IDN[i] = np.where(nb >= 100, same.sum(1) / nb, np.nan)
    COV[i] = nb / np.minimum(Lq[i], Lq)
assert np.allclose(np.nan_to_num(IDN), np.nan_to_num(IDN.T)), "一致性矩阵不对称"
unal = {n: aln[n].replace("-", "") for n in names}
s_names = [n for n in names if n.startswith("S|")]
r_names = [n for n in names if n.startswith("REF|")]

with open(W + "/refs.mldist") as fh:
    n_m = int(fh.readline())
    md_names, md = [], []
    for ln in fh:
        f = ln.split()
        md_names.append(f[0])
        md.append([float(x) for x in f[1:]])
md = np.array(md)
# IQ-TREE 先把修剪后比对里完全相同的序列去重再算 ML 距离, 所以 .mldist 只含唯一序列; 被去掉的叶用其(修剪后序列相同的)孪生叶的行代替, 距离 0
assert n_m == len(md_names) == md.shape[0] == md.shape[1] and set(md_names) <= set(leaves0)
_tseq = {n: _trim[n] for n in leaves0}
_by_seq = {}
for n_ in md_names:
    _by_seq.setdefault(_tseq[n_], n_)
mpos = {n: i for i, n in enumerate(md_names)}
for n_ in leaves0:
    if n_ not in mpos:
        assert _tseq[n_] in _by_seq, "叶 %s 不在 .mldist 里, 也没有序列相同的孪生叶" % n_
        mpos[n_] = mpos[_by_seq[_tseq[n_]]]
stats["mldist"] = dict(n_rows=n_m, n_tips=N, n_tips_mapped_via_identical_twin=int(N - n_m))

rows = []
for sn in s_names:
    i = idx[sn]
    cand = [(IDN[i, idx[rn]], rn) for rn in r_names if COV[i, idx[rn]] >= 0.8 and not np.isnan(IDN[i, idx[rn]])]
    best = max(cand)
    ties = [rn for v, rn in cand if abs(v - best[0]) < 1e-12]
    rn = best[1]
    dmin = min(r_names, key=lambda x: md[mpos[sn], mpos[x]])
    f = rn.split("|")
    rows.append(dict(tip=sn, seq_id=sn[2:], lineage=lin_of[sn], nearest_ref=f[1], ref_symbol=f[2], ref_family=f[3], ref_lineage=lin_of[rn],
                     identity=best[0], coverage=COV[i, idx[rn]], n_ties=len(ties), ml_nearest_ref=dmin.split("|")[1],
                     ml_nearest_family=dmin.split("|")[3], ml_dist=md[mpos[sn], mpos[dmin]],
                     identical_to_ref=int(any(unal[x] == unal[sn] for x in r_names))))
nr = pd.DataFrame(rows)
nr.to_csv(OUT + "/nearest_ref.tsv", sep="\t", index=False)
stats["nearest_ref_lineage_by_lineage"] = {l: {k: int(v) for k, v in nr[nr.lineage == l].ref_lineage.value_counts().items()} for l in LINEAGES}

# ---------------------------------------------------------------- 4 精确已收录等位(与 AMRProt 池逐字符比)
cm = []
for sn in s_names:
    sid = sn[2:]
    al = seq2alleles.get(unal[sn], [])
    r = rp.loc[sid]
    cm.append(dict(seq_id=sid, lineage=lin_of[sn], exact_catalogued=int(len(al) > 0), catalogued_alleles=";".join(sorted(al)),
                   amrfinder_symbol=r.symbol, amrfinder_closest_ref=r.closest_ref, amrfinder_closest_symbol=pool[r.closest_ref]["symbol"],
                   amrfinder_pct_identity=r.pct_identity))
cm = pd.DataFrame(cm)
cm.to_csv(OUT + "/catalogue_match.tsv", sep="\t", index=False)
named = cm.amrfinder_symbol != "blaOXA"
stats["catalogue_match"] = dict(
    n_exact=int(cm.exact_catalogued.sum()), n_reps=len(cm),
    exact_by_lineage={l: dict(n=int((cm.lineage == l).sum()), exact=int(cm[cm.lineage == l].exact_catalogued.sum())) for l in LINEAGES},
    amrfinder_named_symbol=int(named.sum()),
    named_not_exact=int((named & (cm.exact_catalogued == 0)).sum()), exact_not_named=int(((~named) & (cm.exact_catalogued == 1)).sum()),
    amrfinder_pct100=int((cm.amrfinder_pct_identity >= 100).sum()),
    pct100_not_exact=int(((cm.amrfinder_pct_identity >= 100) & (cm.exact_catalogued == 0)).sum()),
    exact_not_pct100=int(((cm.amrfinder_pct_identity < 100) & (cm.exact_catalogued == 1)).sum()))

# ---------------------------------------------------------------- 5 S–S 两两一致性按层
sl = np.array([lin_of[n] for n in s_names])
SI = np.array([idx[n] for n in s_names])
M = IDN[np.ix_(SI, SI)]
iu = np.triu_indices(len(s_names), 1)
vals = M[iu]
a_l, b_l = sl[iu[0]], sl[iu[1]]
assert not np.isnan(vals).any()
COH = ["OXA-48-like", "OXA-55-like", "OXA-548-like", "OXA-900-like"]       # 内部同质的 4 个谱系(Acquired-type 来自 4 个不同家族, 不算谱系)
inCoh = np.isin(a_l, COH) & np.isin(b_l, COH)
layer = np.where(inCoh & (a_l == b_l), "Same lineage", np.where(inCoh, "Different lineages", "With acquired-type"))
bins = np.arange(0, 100.5, 1.0)
hist = []
for k in ("Same lineage", "Different lineages", "With acquired-type"):
    h, _ = np.histogram(vals[layer == k] * 100, bins=bins)
    for b0, c in zip(bins[:-1], h):
        hist.append(dict(layer=k, bin_lo=b0, bin_hi=b0 + 1, n_pairs=int(c)))
pd.DataFrame(hist).to_csv(OUT + "/pair_identity_hist.tsv", sep="\t", index=False)
lay = {}
for k in ("Same lineage", "Different lineages", "With acquired-type"):
    v = vals[layer == k]
    lay[k] = dict(n_pairs=int(len(v)), min=float(v.min()), q25=float(np.quantile(v, .25)), median=float(np.median(v)), q75=float(np.quantile(v, .75)), max=float(v.max()))
per_l = {}
for l in COH:
    m_ = (a_l == l) & (b_l == l)
    per_l[l] = dict(n_pairs=int(m_.sum()), min=float(vals[m_].min()), median=float(np.median(vals[m_])))
dif = {}
for i_, la in enumerate(COH):
    for lb in COH[i_ + 1:]:
        m_ = ((a_l == la) & (b_l == lb)) | ((a_l == lb) & (b_l == la))
        dif["%s|%s" % (la, lb)] = dict(n_pairs=int(m_.sum()), max=float(vals[m_].max()), median=float(np.median(vals[m_])))
sameminv = lay["Same lineage"]["min"]
stats["pairwise_identity_shewanella"] = dict(n_pairs=int(len(vals)), layers=lay, same_lineage_by_lineage=per_l, different_lineage_pairs=dif,
                                              n_different_pairs_at_or_above_same_min=int((vals[layer == "Different lineages"] >= sameminv).sum()))

# ---------------------------------------------------------------- 6 谱系单系性(生根树上; 含参考)
lin_rows = []
for l in COH:
    tips_l = [n for n in tn if lin_of[n] == l]
    s_l = [n for n in tips_l if n.startswith("S|")]
    m = t.get_common_ancestor([tn[x] for x in tips_l])
    under = [x.name for x in m]
    intr = [x for x in under if lin_of[x] != l]
    mnode = nodes.set_index("nid").loc[m.nid]
    lin_rows.append(dict(lineage=l, n_shewanella=len(s_l), n_reference=len(tips_l) - len(s_l), n_under_mrca=len(under), n_intruders=len(intr),
                         intruders=";".join(sorted(x.split("|")[2] if x.startswith("REF") else x for x in intr)),
                         mrca_aLRT=mnode.aLRT, mrca_UFBoot=mnode.UFBoot, mrca_nid=int(m.nid), mrca_depth=float(mnode.depth)))
lin = pd.DataFrame(lin_rows)
lin.to_csv(OUT + "/lineage_check.tsv", sep="\t", index=False)
stats["lineage_check"] = lin.to_dict(orient="records")
# Acquired-type: 每个代表是否落在其最近参考家族的子树里(含该代表与 ≥1 条参考的最小子树中所有参考同家族)
acq = []
for sn in [n for n in s_names if lin_of[n] == "Acquired-type"]:
    node = tn[sn]
    while node.up is not None and not any(x.name.startswith("REF|") for x in node):
        node = node.up
    refs_in = [x.name for x in node if x.name.startswith("REF|")]
    fams = sorted({x.split("|")[3] for x in refs_in})
    acq.append(dict(seq_id=sn[2:], closest_family=pool[rp.closest_ref[sn[2:]]]["family"], smallest_ref_clade_families=";".join(fams),
                    ok=int(fams == [pool[rp.closest_ref[sn[2:]]]["family"]]), clade_ufboot=float(nodes.set_index("nid").loc[node.nid].UFBoot) if node.up is not None else np.nan))
acq = pd.DataFrame(acq)
acq.to_csv(OUT + "/acquired_placement.tsv", sep="\t", index=False)
stats["acquired_placement"] = dict(n=len(acq), n_ok=int(acq.ok.sum()))

# ---------------------------------------------------------------- 7 叶表
trows = []
for nm in order:
    if nm.startswith("S|"):
        sid = nm[2:]
        r = rep_idx.loc[sid]
        trows.append(dict(order=pos[nm], tip=nm, kind="S", id=sid, lineage=lin_of[nm], symbol=r.symbols, species=r.species,
                          n_sequences=int(r.n_sequences), n_species=int(r.n_species), n_projects=int(r.n_projects), group_v10=r.group))
    else:
        f = nm.split("|")
        trows.append(dict(order=pos[nm], tip=nm, kind="REF", id=f[1], lineage=lin_of[nm], symbol=f[2], species="", n_sequences=0,
                          n_species=0, n_projects=0, group_v10=""))
tips = pd.DataFrame(trows)
tips = tips.merge(cm[["seq_id", "exact_catalogued", "catalogued_alleles"]].rename(columns={"seq_id": "id"}), on="id", how="left")
tips = tips.merge(nr[["seq_id", "nearest_ref", "ref_symbol", "identity", "identical_to_ref"]].rename(columns={"seq_id": "id"}), on="id", how="left")
tips.to_csv(OUT + "/tips.tsv", sep="\t", index=False)
stats["identical_to_reference_n"] = int(nr.identical_to_ref.sum())

# 图上直标的参考: 各家族锚点(缺一个就报错, 不静默少标)
LABEL_SYMBOLS = ["blaOXA-48", "blaOXA-54", "blaOXA-55", "blaOXA-548", "blaOXA-900", "blaOXA-1", "blaOXA-2", "blaOXA-9", "blaOXA-10",
                 "blaOXA-23", "blaOXA-24", "blaOXA-51", "blaOXA-58"]
lab_rows = []
for sy in LABEL_SYMBOLS:
    hit = [n for n in leaves0 if n.startswith("REF|") and n.split("|")[2] == sy]
    assert len(hit) == 1, "参考 %s 在树上找到 %d 条" % (sy, len(hit))
    lab_rows.append(dict(tip=hit[0], text=sy.replace("bla", ""), order=pos[hit[0]], lineage=lin_of[hit[0]]))
pd.DataFrame(lab_rows).to_csv(OUT + "/ref_labels.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- 8 逐列保守度(唯一序列为单位)
ncol = A.shape[1]
cons_rows = {"col": np.arange(1, ncol + 1)}
groups_idx = {l: [idx[n] for n in s_names if lin_of[n] == l] for l in COH}
groups_idx["References"] = [idx[n] for n in r_names]
for g, ii in groups_idx.items():
    sub = A[ii]
    gapf = (sub == GAP).mean(0)
    maj = np.full(ncol, np.nan)
    res = []
    for j in range(ncol):
        col = sub[:, j][sub[:, j] != GAP]
        if len(col) == 0:
            res.append("-")
            continue
        v_, c_ = np.unique(col, return_counts=True)
        maj[j] = c_.max() / len(col)
        res.append(chr(v_[c_.argmax()]))
    cons_rows["maj_" + g] = maj
    cons_rows["gap_" + g] = gapf
    cons_rows["res_" + g] = res
    cons_rows["n_" + g] = len(ii)
cons = pd.DataFrame(cons_rows)
cons.to_csv(OUT + "/conservation.tsv", sep="\t", index=False)

oxa48 = [n for n in r_names if n.split("|")[2] == "blaOXA-48"]
assert len(oxa48) == 1
o = oxa48[0]
oseq = unal[o]
col_of, k = {}, 0
for j, ch in enumerate(aln[o]):
    if ch != "-":
        col_of[k] = j
        k += 1
MOTIFS = [("STFK", r"S.FK", 0.25, "active-site Ser / Lys (S-x-F-K)"), ("YGN", r"[YF]GN", 0.45, "Tyr/Phe-Gly-Asn loop"), ("KTG", r"K[TS]G", 0.72, "Lys-Thr/Ser-Gly strand")]
mrows = []
for nm, rx, frac, desc in MOTIFS:
    hits_ = [m.start() for m in re.finditer(rx, oseq)]
    assert len(hits_) >= 1, "OXA-48 上找不到基序 " + nm
    st = hits_[0] if len(hits_) == 1 else min(hits_, key=lambda h: abs(h - len(oseq) * frac))
    cols = [col_of[st + q] for q in range(len(nm))]
    seg = {n: "".join(chr(A[idx[n], c]) for c in cols) for n in names}
    for scope, nn in (("Shewanella", s_names), ("reference", r_names)):
        cnt = collections.Counter(seg[n] for n in nn)
        top, topn = cnt.most_common(1)[0]
        mrows.append(dict(motif=nm, description=desc, oxa48_pos_1based=st + 1, aln_col_first=cols[0] + 1, aln_col_last=cols[-1] + 1,
                          n_hits_in_oxa48=len(hits_), scope=scope, n=len(nn), top_segment=top, n_top=topn, n_other=len(nn) - topn,
                          segments=";".join("%s:%d" % kv for kv in cnt.most_common(6))))
motif = pd.DataFrame(mrows)
motif.to_csv(OUT + "/motifs.tsv", sep="\t", index=False)
stats["motifs"] = motif.to_dict(orient="records")
tr = fasta(W + "/trim.faa")
stats["alignment"] = dict(n_columns=int(ncol), trimmed_columns=len(next(iter(tr.values()))),
                          lengths=dict(min=int(Lq.min()), median=float(np.median(Lq)), max=int(Lq.max())))
_iq = open(W + "/refs.iqtree").read()
_m = re.search(r"Best-fit model according to BIC: (\S+)", _iq)
_ll = re.search(r"Log-likelihood of the tree: (\S+)", _iq)
stats["tree"] = dict(model=_m.group(1) if _m else None, logL=float(_ll.group(1)) if _ll else None, ufboot_replicates=1000, alrt_replicates=1000,
                     height_midpoint_rooted=float(nodes.depth.max()),
                     tip_depth_S=dict(min=float(nodes[(nodes.is_leaf == 1) & (nodes.name.str.startswith("S|"))].depth.min()),
                                      median=float(nodes[(nodes.is_leaf == 1) & (nodes.name.str.startswith("S|"))].depth.median()),
                                      max=float(nodes[(nodes.is_leaf == 1) & (nodes.name.str.startswith("S|"))].depth.max())))
json.dump(stats, open(OUT + "/F3_stats.json", "w"), indent=1, ensure_ascii=False, default=lambda x: None if (isinstance(x, float) and np.isnan(x)) else str(x))
show = ("n_tips", "lineage_sizes", "midpoint_root", "lineage_check", "acquired_placement", "nearest_ref_lineage_by_lineage", "catalogue_match",
        "pairwise_identity_shewanella", "alignment", "tree")
print(json.dumps({k: stats[k] for k in show}, indent=1, ensure_ascii=False, default=str))
print(motif[["motif", "scope", "n", "top_segment", "n_top", "n_other", "segments"]].to_string())
