#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT  : backbone/cohort_qc.tsv · ~/database/naturalearth/ne_50m_admin_0_countries.geojson
OUTPUT : 03_results/f1/{country_counts, country_species, country_projects, year_bars, accumulation, country_richness}.tsv · F1_stats.json
         (country_richness.tsv 是 v17 新增: 每国的命名物种数与「从全队列随机抽同数基因组」的 2.5–97.5% 带, 供 F1 b 的第三条边际轨道; 其余表与旧版逐字节相同)

F1 = 队列概览(取样框)。本属公共装配的地理、物种构成、项目集中度、采集年、取样充分性。
和旧 Fig 1 的差别(都是 09-28 审计查出的):
  · 「13 个国家 ≥50% 来自单一项目」才是对的(严格 >50% 是 11 个), 旧图写成了 >50%;
  · 采集年: 旧图轴从 1996 起, 且 s98_fig7.py:276 静默丢掉 <1990 的 27 条; 本版把「无年份 130」「<1990 27」单列成两格, 不静默丢弃;
  · 地图与条带用同一把尺: **China 含 Hong Kong**(旧图地图 421、条带 417, 同一个量两个数);
  · v23(2026-10-10 用户『taiwan 数据全部纳入 china』): **China 含 Hong Kong 与 Taiwan**(40 条 geo_loc_name = Taiwan 并入 China, 地图、行表、各处计数同一口径); 国家行改为 >= 20 条的(MIN_ROWS 5 → 20), 其余并入『Other』;
    新增 source_species.tsv / genome_source.tsv(样本来源 × 物种组, 与补充图 S14 同一套来源映射, F1 c 读它);
  · 新增取样充分性: 命名物种数随基因组数的累积曲线, 以及「每个 BioProject 只取一条」的对照曲线(基因组按项目成簇, 非独立)。
"""
import collections, csv, json, os, re, sys
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
OUT = G + "/v12_pipeline/03_results/f1"
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, G)
from _pal import PAL   # noqa: E402

NULLS = {"", "not collected", "not available", "not applicable", "missing", "n/a", "na", "not provided", "not determined", "unknown", "null", "none", "-", "not specified"}
NONLAND = {"Pacific Ocean", "Atlantic Ocean", "Antarctica", "Arctic Ocean", "Indian Ocean", "Southern Ocean", "Baltic Sea", "South China Sea", "Mediterranean Sea"}
FIXNAME = {"USA": "United States of America", "Viet Nam": "Vietnam", "Hong Kong": "China", "Taiwan": "China", "Svalbard": "Norway", "Christmas Island": "Australia"}
MIN_ROWS, NPERM, SEED = 20, 200, 20261001                            # v23: 国家行 >= 20 条(v22 是 >= 5: 21 行拉得太高)

qc = list(csv.DictReader(open(G + "/backbone/cohort_qc.tsv"), delimiter="\t"))
N = len(qc)
assert N == 1431


def ctry(r):
    v = (r.get("geo_loc_name") or "").split(":")[0].strip()
    if v.lower() in NULLS:
        return ""
    if v.startswith("The Mariana Trench"):
        return "Pacific Ocean"
    return v


def unify(c):
    """地图与条带共用的国家口径: Hong Kong 与 Taiwan 并入 China 等(FIXNAME), 其余原样。"""
    return {"Hong Kong": "China", "Taiwan": "China", "Svalbard": "Norway", "Christmas Island": "Australia"}.get(c, c)


geo = {r["accession"]: ctry(r) for r in qc}
n_missing = sum(1 for c in geo.values() if not c)
n_nonland = sum(1 for c in geo.values() if c in NONLAND)
land = {a: unify(c) for a, c in geo.items() if c and c not in NONLAND}
assert n_missing + n_nonland + len(land) == N
byc = collections.defaultdict(list)
meta = {r["accession"]: r for r in qc}
for a, c in land.items():
    byc[c].append(a)

# 物种组: 有调色板专属色的物种 + unassigned + Other species
named = {s for s in PAL["species"] if s != "unassigned"}
grp = lambda s: s if s in named else ("unassigned" if s == "unassigned" else "Other species")
spc = collections.Counter(grp(meta[a]["ani_species"]) for a in meta)
gorder = sorted([g for g in spc if g != "Other species"], key=lambda g: -spc[g]) + ["Other species"]

rows = sorted([c for c, v in byc.items() if len(v) >= MIN_ROWS], key=lambda c: -len(byc[c]))
rest = [c for c in byc if c not in rows]
with open(OUT + "/country_counts.tsv", "w") as fh:
    fh.write("country\tn\tn_projects\ttop_project_n\ttop_project_share\tshown_as_row\n")
    for c in sorted(byc, key=lambda c: -len(byc[c])):
        pj = collections.Counter(meta[a]["bioproject"] or "NA" for a in byc[c])
        top = pj.most_common(1)[0][1]
        fh.write("%s\t%d\t%d\t%d\t%.6f\t%d\n" % (c, len(byc[c]), len(pj), top, top / len(byc[c]), 1 if c in rows else 0))
with open(OUT + "/country_species.tsv", "w") as fh:
    fh.write("row\tgroup\tn\n")
    for c in rows + ["__OTHER__"]:
        aa = byc[c] if c != "__OTHER__" else [a for k in rest for a in byc[k]]
        cnt = collections.Counter(grp(meta[a]["ani_species"]) for a in aa)
        for g in gorder:
            fh.write("%s\t%s\t%d\n" % (c, g, cnt.get(g, 0)))
dom_ge = sum(1 for c in rows if max(collections.Counter(meta[a]["bioproject"] or "NA" for a in byc[c]).values()) * 2 >= len(byc[c]))
dom_gt = sum(1 for c in rows if max(collections.Counter(meta[a]["bioproject"] or "NA" for a in byc[c]).values()) * 2 > len(byc[c]))

# ── 样本来源 × 物种组(v23: F1 c; 来源映射与 prep_resistome_landscape.py 逐字相同, 台账核 PASS 基因组与 f1r/genomes.tsv 的 niche_group 逐个相等) ──
NICHE_EN = {"临床": "Clinical", "医院污水": "Hospital", "医院环境": "Hospital", "水生动植物": "Aquatic biota",
            "食品": "Food", "水体": "Water", "沉积物": "Sediment/soil", "土壤": "Sediment/soil",
            "污水": "Wastewater", "工业": "Wastewater", "畜禽": "Unknown", "昆虫": "Unknown", "": "Unknown"}
NICHE_ORDER = ["Clinical", "Hospital", "Aquatic biota", "Food", "Water", "Sediment/soil", "Wastewater", "Unknown"]
OVERRIDE = {
    ("临床", "host", "Apostichopus japonicus"): "Aquatic biota",
    ("临床", "env_medium", "blood clam-associated microbiota"): "Aquatic biota",
    ("临床", "isolation_source", "Cleopatra sp. freshwater snail feces"): "Aquatic biota",
    ("临床", "isolation_source", "Ciliate: Metopus sp. strain NARRIV"): "Unknown",
    ("临床", "env_medium", "feces"): "Unknown",
    ("水体", "host", "seagrass"): "Aquatic biota",
    ("水体", "host", "sea squirt"): "Aquatic biota",
}
OVERRIDE_F1 = {("水体", "host", "water deer"): "Unknown"}              # 只出现在 QC 未通过的 1 条里(host = water deer 是哺乳动物, 关键词『水』误判为水体); PASS 基因组里没有这个键
okeys = collections.Counter((r["niche"], r["niche_field"], r["niche_value"]) for r in qc)
assert all(k in okeys for k in OVERRIDE) and all(k in okeys for k in OVERRIDE_F1), "改判表的键必须在数据里真实出现"
assert {k[0] for k in okeys} <= set(NICHE_EN), {k[0] for k in okeys} - set(NICHE_EN)
src_of = {}
for r in qc:
    k = (r["niche"], r["niche_field"], r["niche_value"])
    src_of[r["accession"]] = OVERRIDE.get(k) or OVERRIDE_F1.get(k) or NICHE_EN[r["niche"]]
assert set(src_of.values()) <= set(NICHE_ORDER)
with open(OUT + "/genome_source.tsv", "w") as fh:
    fh.write("accession\tsource\tgroup\tqc_status\n")
    for r in qc:
        fh.write("%s\t%s\t%s\t%s\n" % (r["accession"], src_of[r["accession"]], grp(meta[r["accession"]]["ani_species"]), r["qc_status"]))
with open(OUT + "/source_species.tsv", "w") as fh:
    fh.write("source\tgroup\tn\n")
    for sname in NICHE_ORDER:
        for g in gorder:
            fh.write("%s\t%s\t%d\n" % (sname, g, sum(1 for a in meta if src_of[a] == sname and grp(meta[a]["ani_species"]) == g)))

# ── 年 ──
LV = ["Complete Genome", "Chromosome", "Scaffold", "Contig"]
ybar = collections.defaultdict(lambda: collections.Counter())
for r in qc:
    m = re.match(r"\d{4}", r["collection_date"] or "")
    if not m:
        key = "NA"
    else:
        y = int(m.group(0))
        key = "<1990" if y < 1990 else (str(y) if y <= 2026 else "NA")
    ybar[key][r["assembly_level"]] += 1
assert set(l for k in ybar for l in ybar[k]) <= set(LV)
years = ["NA", "<1990"] + [str(y) for y in range(1990, 2027)]
with open(OUT + "/year_bars.tsv", "w") as fh:
    fh.write("year\t" + "\t".join(LV) + "\ttotal\n")
    for y in years:
        fh.write("%s\t%s\t%d\n" % (y, "\t".join(str(ybar[y].get(l, 0)) for l in LV), sum(ybar[y].values())))
assert sum(sum(c.values()) for c in ybar.values()) == N

# ── 取样充分性: 命名物种累积曲线(基因组随机排序)+ 每个 BioProject 只取一条的对照 ──
rng = np.random.default_rng(SEED)
sp_of = {a: meta[a]["ani_species"] for a in meta}
accs = [a for a in meta]
named_of = {a: (sp_of[a] if sp_of[a] != "unassigned" else None) for a in accs}


def curve(order):
    seen, out = set(), []
    for a in order:
        s = named_of[a]
        if s is not None:
            seen.add(s)
        out.append(len(seen))
    return out


allc = np.array([curve(list(rng.permutation(accs))) for _ in range(NPERM)])
pj = collections.defaultdict(list)
for a in accs:
    pj[meta[a]["bioproject"] or "NA_" + a].append(a)
projs = list(pj)
onec = []
for _ in range(NPERM):
    order = [pj[projs[i]][rng.integers(0, len(pj[projs[i]]))] for i in rng.permutation(len(projs))]
    onec.append(curve(order))
onec = np.array(onec)
with open(OUT + "/accumulation.tsv", "w") as fh:
    fh.write("series\tn\tmean\tlo\thi\n")
    for name, M in (("all", allc), ("one_per_project", onec)):
        for k in range(M.shape[1]):
            fh.write("%s\t%d\t%.4f\t%.4f\t%.4f\n" % (name, k + 1, M[:, k].mean(), np.percentile(M[:, k], 2.5), np.percentile(M[:, k], 97.5)))

# ── 国家的命名物种数 vs 随机抽样(v17): b 的第三条边际轨道 ──
#    对照 = 从全队列(1,431)随机抽 n 个基因组所得的命名物种数(上面 'all' 曲线在同一个 n 的 2.5–97.5%); 观测 = 该国全部基因组的命名物种数。
#    国家的物种数落在带下 = 该国的基因组只覆盖了随机抽样会覆盖的一部分物种(地理分布与项目集中两者都会造成, 不分开)。
crich = []
for c_ in rows:
    aa_ = byc[c_]
    n_c = len(aa_)
    obs_c = len({named_of[a_] for a_ in aa_ if named_of[a_] is not None})
    lo_, hi_ = float(np.percentile(allc[:, n_c - 1], 2.5)), float(np.percentile(allc[:, n_c - 1], 97.5))
    crich.append((c_, n_c, obs_c, float(allc[:, n_c - 1].mean()), lo_, hi_, len({meta[a_]["bioproject"] or "NA_" + a_ for a_ in aa_}),
                  "below" if obs_c < lo_ else ("above" if obs_c > hi_ else "within")))
with open(OUT + "/country_richness.tsv", "w") as fh:
    fh.write("country\tn\tspecies_observed\texpected_mean\texpected_lo\texpected_hi\tn_projects\tposition\n")
    for c_, n_c, obs_c, em, elo, ehi, npj, pos in crich:
        fh.write("%s\t%d\t%d\t%.4f\t%.4f\t%.4f\t%d\t%s\n" % (c_, n_c, obs_c, em, elo, ehi, npj, pos))

n_empty_loc = sum(1 for r in qc if not (r.get("geo_loc_name") or "").strip())      # 原字段为空
n_missing_text = n_missing - n_empty_loc                                           # 非空但冒号前是 missing 等(实测 1 条 "missing: lab stock")
stats = dict(N=N, n_missing_empty=n_empty_loc, n_missing_text=n_missing_text, n_missing_location=n_missing, n_nonland=n_nonland, n_land=len(land), n_countries=len(byc), rows_shown=len(rows), n_rest_countries=len(rest),
             n_rest_genomes=sum(len(byc[c]) for c in rest), dominant_ge50=dom_ge, dominant_gt50=dom_gt, n_projects=len(projs), n_species_named=len({s for s in named_of.values() if s}),
             species_all_end=float(allc[:, -1].mean()), species_oneper_end=float(onec[:, -1].mean()), n_year_na=sum(ybar["NA"].values()), n_year_lt1990=sum(ybar["<1990"].values()),
             china=len(byc["China"]), taiwan_in_china=sum(1 for c in geo.values() if c == "Taiwan"), hongkong_in_china=sum(1 for c in geo.values() if c == "Hong Kong"),
             min_rows=MIN_ROWS, source_order=NICHE_ORDER, n_source_unknown=sum(1 for v in src_of.values() if v == "Unknown"), nperm=NPERM, seed=SEED, gorder=gorder)
json.dump(stats, open(OUT + "/F1_stats.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(stats, ensure_ascii=False))
