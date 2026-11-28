#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
F3d 数据准备 —— 焦点 D 类酶 ±5 kb 邻域: 11 个「谱系×物种」示例行 + 侧翼保守度剖面(712 条) + 侧翼 CDS 的 COG
INPUT  : v10 source_data/{F2_neighbourhood_seqs,F2_neighbourhood_genes,F2_neighbourhood_links}.tsv
         v10 evidence/classD/{classD_hits.tsv, nucleotide_flank_metadata.tsv, nucleotide_flanks.m8, nucleotide_reference_selection.tsv}
         v10 source_data/V10_F2_nucleotide_profiles.tsv (只用来核对, 不当输入)
         03_results/f3sv/sv.emapper.annotations (eggNOG-mapper 2.1.13, 与区域 CDS 同参数, run_emapper.sh)
OUTPUT : 03_results/f3sv/{rows,genes,links,profile,profile_summary,cog_flank}.tsv · sv_stats.json

口径:
  · 行 = v10 的 11 个邻域示例(每个「谱系×物种」一条, 取该组的第一个有原生注释的命中)。它们**不是**「唯一 SV 类型」:
    我按「侧翼 5+5 个基因的产物名与相对链向」重新分了一遍, 119 个有注释命中里有 63 种(被 hypothetical protein 与同一蛋白的
    不同命名劈碎), 不是稳健的 SV 定义, 所以不拿它当计数, 只当示例; 稳健的是下面的核苷酸剖面(712 条命中)。
  · n = 该「谱系×物种」在 119 个有原生注释的命中里的命中数(重算, 与 v10 represented_hits 比对)。
  · 剖面 = 对每个谱系的参考侧翼(v10 选的参考: 见 nucleotide_reference_selection.tsv), 全长 5 kb 两侧都在的 PASS 命中中,
    每个 100-bp 窗被 BLASTN(≥80% 一致, 片段 ≥100 bp)覆盖的比例; 先在基因组内平均, 再在 BioProject 内平均, 最后跨 BioProject
    自举 4,999 次取 2.5/97.5 分位(**项目是重抽样单位**)。我重新实现了 v10 的算法, 点估计应与 v10 完全一致, 区间只差自举抽样误差。
    ⚠️ 剖面是**相对谱系参考**的, 不是全属通用的邻域保守度(v10 NUCLEOTIDE_RESULTS.json: reference_specific_not_genus_universal)。
  · COG 分组 = 与 F4 完全一致的 cog_group(下面的自检用 AST 取 prep_f4.py 里的同名函数逐字母比对)。
"""
import collections, csv, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd

G = "${SHEWANELLA_DATA_DIR:-./data}"
V11 = G + "/v12_pipeline"
V10 = G + "/GigaScience_revision_v10_20260930"
S10 = V10 + "/source_data"
E10 = V10 + "/evidence/classD"
OUT = V11 + "/03_results/f3sv"
SEED, NBOOT = 20261001, 4999
stats = {}

# ───────────────────────── 1 行 / 基因 / 链接 ─────────────────────────
rows = pd.read_csv(S10 + "/F2_neighbourhood_seqs.tsv", sep="\t")
genes = pd.read_csv(S10 + "/F2_neighbourhood_genes.tsv", sep="\t")
links = pd.read_csv(S10 + "/F2_neighbourhood_links.tsv", sep="\t")
hits = pd.read_csv(E10 + "/classD_hits.tsv", sep="\t")
assert len(rows) == 11 and len(genes) == 94 and len(links) == 74 and len(hits) == 119
assert set(genes.seq_id) == set(rows.seq_id)
assert set(links.seq_id) | set(links.seq_id2) <= set(rows.seq_id)
# 每行恰一个焦点基因且在 + 链(v10 已把行转到焦点基因朝 +)
foc = genes[genes.focal == 1]
assert len(foc) == 11 and foc.seq_id.is_unique and set(foc.strand) == {"+"}, "焦点基因链向不统一"
rows = rows.merge(foc[["seq_id", "start", "end", "symbol", "product"]].rename(columns={"start": "foc_start", "end": "foc_end", "symbol": "foc_symbol", "product": "foc_product"}), on="seq_id")
assert (rows.foc_end - rows.foc_start + 1).between(780, 900).all(), "焦点基因长度异常"
# 链接只在相邻行之间(含跨谱系的相邻对: 不同谱系的侧翼基因同源 = 同一染色体位点上换了不同的 D 类酶基因, 这是结果不是错误)
ordr = rows.set_index("seq_id").order
fam = rows.set_index("seq_id").group
bad = [(a, b) for a, b in zip(links.seq_id, links.seq_id2) if abs(int(ordr[a]) - int(ordr[b])) != 1]
assert not bad, "有链接跨非相邻行: %s" % bad[:3]
links["cross_family"] = [int(fam[a] != fam[b]) for a, b in zip(links.seq_id, links.seq_id2)]
pair_counts = collections.Counter((a, b) for a, b in zip(links.seq_id, links.seq_id2))
stats["links"] = dict(n=len(links), n_cross_family=int(links.cross_family.sum()),
                      per_adjacent_pair={"%s|%s" % k: int(v) for k, v in pair_counts.items()},
                      identity=dict(min=float(links.identity.min()), median=float(links.identity.median()), max=float(links.identity.max())))

# n 重算: 该「谱系×物种」在 119 个有注释命中里的命中数与 BioProject 数
fam_lbl = {"OXA-55fam": "OXA-55fam", "OXA-48fam": "OXA-48fam", "OXA-548fam": "OXA-548fam"}
cnt = hits.groupby(["family", "species"]).agg(n_hits=("accession", "size"), n_projects=("project", "nunique"), n_genomes=("accession", "nunique")).reset_index()
rows = rows.merge(cnt, left_on=["group", "species"], right_on=["family", "species"], how="left")
assert rows.n_hits.notna().all()
rows["n_hits"] = rows.n_hits.astype(int)
rows["legacy_represented_hits"] = rows.represented_hits
rows["n_matches_legacy"] = (rows.n_hits == rows.represented_hits).astype(int)
stats["rows"] = dict(n=len(rows), n_hits_sum=int(rows.n_hits.sum()), legacy_sum=int(rows.represented_hits.sum()),
                     n_rows_count_differs_from_legacy=int((rows.n_matches_legacy == 0).sum()),
                     annotated_hits_total=int(len(hits)), by_family_hits={k: int(v) for k, v in hits.family.value_counts().items()},
                     location_counts={k: int(v) for k, v in hits.location.value_counts().items()},
                     family_hits_location={f"{a}|{b}": int(c) for (a, b), c in hits.groupby(["family", "location"]).size().items()})

# ───────────────────────── 2 COG (与 F4 同口径: vstyle.cog_group, 并强制与 prep_f4.py 的同名函数逐字母核对) ─────────────────────────
import vstyle as vs
from vstyle import cog_group

GROUPS = vs.COG_ORDER
letters_seen = set()
for fn in (V11 + "/03_results/cog/cog12k.emapper.annotations", OUT + "/sv.emapper.annotations"):
    for l in open(fn):
        if not l.startswith("#"):
            letters_seen.add(l.split("\t")[6])
stats["cog_group_selftest_letter_sets"] = vs.assert_cog_group_equals_f4(letters_seen)

ann = {}
hdr = None
for l in open(OUT + "/sv.emapper.annotations"):
    if l.startswith("##"):
        continue
    f = l.rstrip("\n").split("\t")
    if l.startswith("#query"):
        hdr = f
        continue
    ann[f[0]] = dict(zip(hdr, f))
genes["cog_letters"] = genes.feat_id.map(lambda x: ann.get(x, {}).get("COG_category", None))
genes["cog_group"] = genes.cog_letters.map(cog_group)
genes["eggnog_desc"] = genes.feat_id.map(lambda x: ann.get(x, {}).get("Description", ""))
genes["pref_name"] = genes.feat_id.map(lambda x: (lambda v: "" if v in ("-", None) else v)(ann.get(x, {}).get("Preferred_name")))
genes["annotated"] = genes.feat_id.map(lambda x: int(x in ann))
fl = genes[genes.focal == 0]
stats["flank_cog"] = dict(n_flank_cds=int(len(fl)), n_with_eggnog_hit=int(fl.annotated.sum()),
                          by_group={g: int((fl.cog_group == g).sum()) for g in GROUPS})
assert len(fl) == 83

# 绘图坐标: 以焦点基因起点为 0(行已把焦点基因转到 + 链)
genes = genes.merge(rows[["seq_id", "foc_start", "length"]], on="seq_id")
genes["x0"] = genes.start - genes.foc_start
genes["x1"] = genes.end - genes.foc_start + 1
rows["x_left"] = 1 - rows.foc_start
rows["x_right"] = rows.length - rows.foc_start + 1
links = links.merge(rows[["seq_id", "foc_start"]].rename(columns={"foc_start": "fs1"}), on="seq_id").merge(
    rows[["seq_id", "foc_start"]].rename(columns={"seq_id": "seq_id2", "foc_start": "fs2"}), on="seq_id2")
for c1, c2, fs in (("start", "end", "fs1"), ("start2", "end2", "fs2")):
    links[c1 + "_x"] = links[c1] - links[fs]
    links[c2 + "_x"] = links[c2] - links[fs] + 1
rows.to_csv(OUT + "/rows.tsv", sep="\t", index=False)
genes.to_csv(OUT + "/genes.tsv", sep="\t", index=False)
links.to_csv(OUT + "/links.tsv", sep="\t", index=False)
genes[genes.focal == 0][["seq_id", "feat_id", "product", "cog_letters", "cog_group", "eggnog_desc", "pref_name", "annotated"]].to_csv(OUT + "/cog_flank.tsv", sep="\t", index=False)

# ───────────────────────── 3 剖面: 重新实现 v10 的算法 ─────────────────────────
meta = pd.read_csv(E10 + "/nucleotide_flank_metadata.tsv", sep="\t")
refsel = pd.read_csv(E10 + "/nucleotide_reference_selection.tsv", sep="\t")
refs = dict(zip(refsel.family, refsel.seq_id))
assert set(refs) == {"OXA-55fam", "OXA-48fam", "OXA-548fam"}
elig = meta[meta.family.isin(refs) & (meta.qc_status == "PASS") & (meta.upstream_bp == 5000) & (meta.downstream_bp == 5000)]
assert len(elig) == 712
valid = set(elig.seq_id)
fam_of = dict(zip(meta.seq_id, meta.family))
cov = {h: np.zeros(10000, dtype=np.float32) for h in valid}
for ln in open(E10 + "/nucleotide_flanks.m8"):
    q, s, pid, length, qs, qe, ss, se = ln.split()[:8]
    qid, side = q.rsplit("|", 1)
    sid, sside = s.rsplit("|", 1)
    if qid not in valid or side != sside or sid != refs[fam_of[qid]]:
        continue
    pid, length, ss, se = float(pid), int(length), int(ss), int(se)
    if pid < 80 or length < 100 or se < ss:
        continue
    pos = 0 if side == "UP" else 5000
    cov[qid][pos + ss - 1:pos + se] = np.maximum(cov[qid][pos + ss - 1:pos + se], pid)
rng = np.random.default_rng(SEED)
prof, summ = [], []
v10p = pd.read_csv(S10 + "/V10_F2_nucleotide_profiles.tsv", sep="\t")
for family in ("OXA-55fam", "OXA-48fam", "OXA-548fam"):
    z = elig[elig.family == family]
    byhost = {a: g for a, g in z.groupby("accession")}
    perproj = collections.defaultdict(list)
    for a, g in byhost.items():
        vec = np.mean([np.mean((cov[s] >= 80).reshape(100, 100), axis=1) for s in g.seq_id], axis=0)
        perproj[g.project.iloc[0]].append(vec)
    mat = np.array([np.mean(v, axis=0) for p, v in sorted(perproj.items())])
    est = mat.mean(axis=0)
    boot = mat[rng.integers(0, len(mat), (NBOOT, len(mat)))].mean(axis=1)
    lo, hi = np.quantile(boot, [.025, .975], axis=0)
    for j in range(100):
        x = (-5000 + j * 100 + 50) if j < 50 else ((j - 50) * 100 + 50)
        prof.append(dict(family=family, bin=j, position_bp=x, side="Upstream" if j < 50 else "Downstream", est=float(est[j]), lo=float(lo[j]), hi=float(hi[j]),
                         n_hits=len(z), n_genomes=len(byhost), n_projects=len(perproj)))
    for label, ii in (("Both 5 kb flanks", np.arange(100)), ("Proximal 1 kb flanks", np.r_[40:60]), ("Distal 1-5 kb flanks", np.r_[0:40, 60:100])):
        b = boot[:, ii].mean(axis=1)
        summ.append(dict(family=family, span=label, est=float(est[ii].mean()), lo=float(np.quantile(b, .025)), hi=float(np.quantile(b, .975)),
                         n_hits=len(z), n_genomes=len(byhost), n_projects=len(perproj)))
P = pd.DataFrame(prof)
P.to_csv(OUT + "/profile.tsv", sep="\t", index=False)
SS = pd.DataFrame(summ)
SS.to_csv(OUT + "/profile_summary.tsv", sep="\t", index=False)
# 与 v10 比对: 点估计应一致(同一算法同一输入), 区间只差自举
m = P.merge(v10p[["family", "position_bp", "project_balanced_fraction", "lo", "hi"]], on=["family", "position_bp"], suffixes=("", "_v10"))
assert len(m) == 300
d_est = float((m.est - m.project_balanced_fraction).abs().max())
d_ci = float(max((m.lo - m.lo_v10).abs().max(), (m.hi - m.hi_v10).abs().max()))
assert d_est < 1e-6, "点估计与 v10 不一致: %g" % d_est
stats["profile"] = dict(n_eligible=len(elig), max_abs_diff_estimate_vs_v10=d_est, max_abs_diff_interval_vs_v10=d_ci,
                        summary=SS.to_dict(orient="records"), references=refs,
                        families={f: dict(n_hits=int((elig.family == f).sum()), n_projects=int(elig[elig.family == f].project.nunique()),
                                          n_genomes=int(elig[elig.family == f].accession.nunique())) for f in refs})
# 每个谱系: 侧翼中最低的 100-bp 窗(诚实报告剖面的谷)
stats["profile"]["min_window"] = {f: dict(est=float(P[P.family == f].est.min()), position_bp=int(P[P.family == f].sort_values("est").position_bp.iloc[0])) for f in refs}
json.dump(stats, open(OUT + "/sv_stats.json", "w"), indent=1, ensure_ascii=False, default=str)
print(json.dumps(stats, indent=1, ensure_ascii=False, default=str)[:4000])
print(rows[["seq_id", "name", "group", "n_hits", "legacy_represented_hits", "n_projects", "foc_start", "x_left", "x_right"]].to_string())
