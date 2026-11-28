#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT  : fig/data_resistome.tsv · amr/oxa_carriage.tsv · backbone/cohort_qc.tsv   (根目录冻结底料; 口径 = sZN_f7prep.py 的定义 C)
OUTPUT : 03_results/f6/{matrix_rows, matrix_cols, matrix_cells, species_rows, level_rows, combo_rows}.tsv · F6_stats.json

F6 = 全队列耐药特征携带。口径(与 sZN_f7prep.py 完全一致, 并同样硬断言零获得性 == 1182):
  · 只取 type=="AMR" 的命中;
  · 「获得性」= 去掉泛标签 blaOXA、本属真固有 OXA 等位(oxa_carriage 里的 oxa48_like / oxa55_family 取值)与 qnrA 全族之后剩下的 AMR 命中。
  ⚠️ 审计(F7-03)指出: 这 32 个排除符号**不等于逐个基因判定获得性**, 本图把它叫 residual markers, 图注要写明。

和旧 Fig 7 的差别(都是审计查出的):
  · 物种颜色: 没有专属色的物种一律并入 Other species, **绝不**落到 unassigned 色(旧图 353 个基因组因此被错着色);
  · 行只取前 K 个特征, 被省略的特征数与命中数写进统计, 由图注现算(不是砍了不报);
  · 物种级携带率的区间用 **BioProject 聚类自举**, 不用 Wilson(基因组按项目成簇, 非独立, Wilson 会偏窄)。
"""
import collections, csv, json, math, os, sys
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
OUT = G + "/v12_pipeline/03_results/f6"
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, G + "/v12_pipeline/05_scripts")
sys.path.insert(0, G)
from vstyle import drug_group, DRUG_ORDER   # noqa: E402
from _pal import PAL            # noqa: E402

K_ROWS, NBOOT, SEED, MIN_SP = 28, 4999, 20261001, 30


def T(p):
    return list(csv.DictReader(open(G + "/" + p), delimiter="\t"))


rz, qc, oxa = T("fig/data_resistome.tsv"), T("backbone/cohort_qc.tsv"), {r["accession"]: r for r in T("amr/oxa_carriage.tsv")}
ACC = [r["accession"] for r in qc]
N = len(ACC)
meta = {r["accession"]: r for r in qc}
AMR = [r for r in rz if r["type"] == "AMR"]
intr = set()
for r in oxa.values():
    for c in ("oxa48_like", "oxa55_family"):
        if r[c]:
            intr.add(r[c])
intr = {x for x in intr if x != "blaOXA(家族级)"} | {"blaOXA"}
intr |= {g for g in {r["symbol"] for r in AMR} if g.startswith("qnrA")}
intr &= {r["symbol"] for r in AMR}
acq_hits = [r for r in AMR if r["symbol"] not in intr]
has = collections.defaultdict(set)
for r in acq_hits:
    has[r["accession"]].add(r["symbol"])
nacq = {a: len(has.get(a, ())) for a in ACC}
assert sum(1 for a in ACC if nacq[a] == 0) == 1182, "⛔ 口径漂了: 零获得性不是 1182"
assert len(AMR) == 3175, len(AMR)

# ── 行: 获得性特征, 按药物类别成块, 块内按流行率降序; 只取前 K 个 ──
prev = collections.Counter()
cls_of = {}
for r in acq_hits:
    cls_of.setdefault(r["symbol"], drug_group(r["cls"]))
for a, ss in has.items():
    for s in ss:
        prev[s] += 1
top = [s for s, _ in prev.most_common(K_ROWS)]
blk_total = collections.Counter()
for s in top:
    blk_total[cls_of[s]] += prev[s]
blocks = sorted(blk_total, key=lambda c: -blk_total[c])
rows = sorted(top, key=lambda s: (blocks.index(cls_of[s]), -prev[s], s))
omit = [s for s in prev if s not in set(top)]
omit_hits = sum(1 for r in acq_hits if r["symbol"] in set(omit))

# ── 列: 物种组(只取有调色板专属色的物种, 其余并入 Other species), 组内按特征数降序 ──
spc = collections.Counter(meta[a]["ani_species"] for a in ACC)
named = [s for s, _ in spc.most_common() if s in PAL["species"] and s != "unassigned"]
groups = named + (["unassigned"] if spc["unassigned"] else []) + ["Other species"]
grp = lambda a: meta[a]["ani_species"] if meta[a]["ani_species"] in named else ("unassigned" if meta[a]["ani_species"] == "unassigned" else "Other species")
gsize = collections.Counter(grp(a) for a in ACC)
groups = sorted([g for g in groups if g != "Other species"], key=lambda g: -gsize[g]) + ["Other species"]
cols = sorted(ACC, key=lambda a: (groups.index(grp(a)), -nacq[a], a))
cidx = {a: i for i, a in enumerate(cols)}
with open(OUT + "/matrix_rows.tsv", "w") as fh:
    fh.write("row\tsymbol\tdrug\tprevalence_n\tprevalence_frac\tcls_raw\n")
    for i, s in enumerate(rows):
        fh.write("%d\t%s\t%s\t%d\t%.6f\t%s\n" % (i, s, cls_of[s], prev[s], prev[s] / N, next(r["cls"] for r in acq_hits if r["symbol"] == s)))
with open(OUT + "/matrix_cols.tsv", "w") as fh:
    fh.write("col\taccession\tgroup\tspecies\tassembly_level\tproject\tn_acquired\tqc_status\n")
    for a in cols:
        m = meta[a]
        fh.write("%d\t%s\t%s\t%s\t%s\t%s\t%d\t%s\n" % (cidx[a], a, grp(a), m["ani_species"], m["assembly_level"], m["bioproject"], nacq[a], m["qc_status"]))
ridx = {s: i for i, s in enumerate(rows)}
with open(OUT + "/matrix_cells.tsv", "w") as fh:
    fh.write("row\tcol\tdrug\n")
    n_cells = 0
    for a, ss in has.items():
        for s in sorted(ss):                      # has[a] 是 set: 不排序则行序随 PYTHONHASHSEED 变(内容不变, 但逐字节不可复现)
            if s in ridx:
                fh.write("%d\t%d\t%s\n" % (ridx[s], cidx[a], cls_of[s]))
                n_cells += 1

# ── b: 物种组携带率(>=1 个获得性特征) + BioProject 聚类自举区间 ──
rng = np.random.default_rng(SEED)
sp_rows = []
for g in groups:
    ac = [a for a in ACC if grp(a) == g]
    if len(ac) < MIN_SP:
        continue
    pj = collections.defaultdict(list)
    for a in ac:
        pj[meta[a]["bioproject"] or "NA_" + a].append(1 if nacq[a] > 0 else 0)
    P = list(pj)
    sums = np.array([sum(pj[p]) for p in P], float)
    ns = np.array([len(pj[p]) for p in P], float)
    est = sums.sum() / ns.sum()
    bs = np.empty(NBOOT)
    for b in range(NBOOT):
        ii = rng.integers(0, len(P), len(P))
        bs[b] = sums[ii].sum() / ns[ii].sum()
    lo, hi = np.percentile(bs, [2.5, 97.5])
    sp_rows.append((g, len(ac), len(P), int(sums.sum()), est, lo, hi))
with open(OUT + "/species_rows.tsv", "w") as fh:
    fh.write("group\tn_genomes\tn_projects\tn_carriers\testimate\tlo\thi\n")
    for r in sp_rows:
        fh.write("%s\t%d\t%d\t%d\t%.6f\t%.6f\t%.6f\n" % r)

# ── c: 装配等级 × (0 / 1-2 / >=3 个获得性特征) ──
LV = ["Complete Genome", "Chromosome", "Scaffold", "Contig"]
with open(OUT + "/level_rows.tsv", "w") as fh:
    fh.write("level\tn\tzero\tone_two\tthree_plus\n")
    for l in LV:
        gs = [a for a in ACC if meta[a]["assembly_level"] == l]
        fh.write("%s\t%d\t%d\t%d\t%d\n" % (l, len(gs), sum(nacq[a] == 0 for a in gs), sum(1 <= nacq[a] <= 2 for a in gs), sum(nacq[a] >= 3 for a in gs)))

# ── d: 载体基因组里的**药物类别**组合(UpSet: 恰好该组合) ──
# 第一版按单个特征做组合, 最多的组合带十几个特征, 点阵 26 行撑破版面; 单元换成药物类别(8 行)才是 UpSet 的合理尺度。
cls_has = {a: frozenset(cls_of[s] for s in has[a]) for a in ACC if nacq[a] > 0}
combo = collections.Counter(cls_has.values())
topc = combo.most_common(12)
feat_in = collections.Counter()
for c, k in combo.items():
    for s in c:
        feat_in[s] += k
cf = [c for c in DRUG_ORDER if c in feat_in]
with open(OUT + "/combo_rows.tsv", "w") as fh:
    fh.write("rank\tn_genomes\tn_features\tfeatures\n")
    for i, (c, k) in enumerate(topc):
        fh.write("%d\t%d\t%d\t%s\n" % (i, k, len(c), ";".join(sorted(c, key=lambda s: cf.index(s)))))
with open(OUT + "/combo_features.tsv", "w") as fh:
    fh.write("symbol\tcarriers\tdrug\n")
    for s in cf:
        fh.write("%s\t%d\t%s\n" % (s, feat_in[s], s))

stats = dict(N=N, zero=sum(1 for a in ACC if nacq[a] == 0), n_carriers=sum(1 for a in ACC if nacq[a] > 0), n_amr_hits=len(AMR), n_intrinsic_symbols=len(intr),
             n_acquired_hits=len(acq_hits), n_acquired_symbols=len(prev), rows_shown=len(rows), omitted_symbols=len(omit), omitted_hits=omit_hits, cells_drawn=n_cells,
             hits_in_rows=len(acq_hits) - omit_hits, groups=groups, group_sizes={g: gsize[g] for g in groups}, blocks=blocks, n_combos=len(combo),
             top_combo_share=sum(k for _, k in topc), n_carriers_with_class_combo=len(cls_has), dist=dict(collections.Counter(min(nacq[a], 3) for a in ACC)), seed=SEED, nboot=NBOOT, min_species=MIN_SP)
json.dump(stats, open(OUT + "/F6_stats.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(stats, ensure_ascii=False)[:1800])
print("行:", [(s, prev[s]) for s in rows])
print("species rows:", [(r[0], r[1], r[2], round(r[4], 3), round(r[5], 3), round(r[6], 3)) for r in sp_rows])
