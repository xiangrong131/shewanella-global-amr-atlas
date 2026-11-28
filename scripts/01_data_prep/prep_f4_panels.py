#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v24 · F4 b / c 的数据: ① 携带者谱系 × 结构类型(b: 按携带者数排序的谱系条 + 结构类型点阵) ② 完整基因组里 blaNDM-1 所在的复制子(c)。
INPUT : 03_results/f_ndm1/windows/windows.tsv · f_ndm1/sv/{sv_windows.tsv, sv_types.tsv} · f_lineage/lineage.tsv · f1r/{genomes.tsv, presence.tsv, stats.json} · f4ctx/arg_context.tsv
OUTPUT: 03_results/f_ndm1/panels/{lineage_types.tsv, replicon.tsv, panels_stats.json}

单位: b 的列 = ANI >= 99.5% 单连接谱系(lineage.tsv 的 lineage 列), 只含有 blaNDM-1 携带者的谱系(84 个携带者 → 46 个谱系); 格 = 该谱系里属于某结构类型的携带者窗口数。
      类型字母 = sv_types.tsv 的名次(窗口数从多到少, 并列按名字): A–H, 与 F4 a 同一把尺。c 的行 = 完整基因组里 blaNDM-1 所在的复制子(f4ctx/arg_context.tsv 的 location 列)。
去掉最大 BioProject 的稳健性数(`wo_top`)只进图注 / 台账, 不进图面。
"""
import collections, csv, json, os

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
sv = {r["accession"]: r for r in tsv(N + "/sv/sv_windows.tsv")}
types = tsv(N + "/sv/sv_types.tsv")
lin = {r["accession"]: r for r in tsv(R + "/f_lineage/lineage.tsv")}
gen = {r["accession"]: r for r in tsv(R + "/f1r/genomes.tsv")}
pres = {r["accession"]: r for r in tsv(R + "/f1r/presence.tsv")}
groups = json.load(open(R + "/f1r/stats.json"))["groups"]
GRANK = {g: i for i, g in enumerate(groups)}
LET = "ABCDEFGH"
assert len(types) == len(LET) and [int(t["n_genomes"]) for t in types] == sorted((int(t["n_genomes"]) for t in types), reverse=True), "类型名次与字母的约定变了"
TLET = {t["sv"]: LET[i] for i, t in enumerate(types)}
assert len(wins) == len(sv) == 86 and all(w["accession"] in sv and w["accession"] in lin for w in wins)
carr = [w for w in wins if w["symbol"] == "blaNDM-1"]
assert len(carr) == 84 and {w["accession"] for w in carr} == {a for a, r in pres.items() if int(r["blaNDM-1"])}, "携带者集合与 f1r/presence.tsv 对不上"
lsize = collections.Counter(r["lineage"] for r in lin.values())
# ── ① 携带者谱系 × 结构类型 ──
by_lin = collections.defaultdict(list)
for w in carr:
    by_lin[lin[w["accession"]]["lineage"]].append(w)
rows = []
for l, ws in by_lin.items():
    grp = collections.Counter(gen[w["accession"]]["group"] for w in ws)
    assert len(grp) == 1, (l, grp)                                   # 谱系不跨物种组
    tc = collections.Counter(TLET[sv[w["accession"]]["sv"]] for w in ws)
    rows.append(dict(lineage=l, group=next(iter(grp)), n_carriers=len(ws), n_genomes=lsize[l], n_projects=len({w["project"] for w in ws}), **{k: tc.get(k, 0) for k in LET}))
rows.sort(key=lambda r: (-r["n_carriers"], GRANK.get(r["group"], 99), r["lineage"]))
cols = ["lineage", "group", "n_carriers", "n_genomes", "n_projects"] + list(LET)
with open(OUT + "/lineage_types.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")
assert sum(r["n_carriers"] for r in rows) == 84 and all(sum(r[k] for k in LET) == r["n_carriers"] for r in rows)
# ── 去掉最大 BioProject 的稳健性(只进图注 / 台账)──
pj = collections.Counter(w["project"] for w in wins)
top_pj, top_n = pj.most_common(1)[0]
wo = {}
for k in LET:
    ws = [w for w in carr if TLET[sv[w["accession"]]["sv"]] == k]
    ws2 = [w for w in ws if w["project"] != top_pj]
    wo[k] = dict(n_all=len(ws), n_lineages_all=len({lin[w["accession"]]["lineage"] for w in ws}), n_projects_all=len({w["project"] for w in ws}), n_wo_top=len(ws2),
                 n_lineages_wo_top=len({lin[w["accession"]]["lineage"] for w in ws2}), n_projects_wo_top=len({w["project"] for w in ws2}), n_species_wo_top=len({gen[w["accession"]]["group"] for w in ws2}))
# ── ② 完整基因组里 blaNDM-1 所在的复制子 ──
comp = {w["accession"]: w for w in wins if w["level"] == "Complete Genome"}
ac = [r for r in tsv(R + "/f4ctx/arg_context.tsv") if r["symbol"] == "blaNDM-1" and r["accession"] in comp]
assert len(ac) == len(comp) == 10, (len(ac), len(comp))
assert all(int(r["replicon_bp"]) == int(comp[r["accession"]]["contig_len"]) and r["contig"] == comp[r["accession"]]["contig"] for r in ac), "arg_context 与 windows.tsv 的复制子对不上"
ac.sort(key=lambda r: (int(r["replicon_bp"]), r["accession"]))
with open(OUT + "/replicon.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("accession\tgroup\tcontig\tlocation\treplicon_bp\n")
    for r in ac:
        fh.write("%s\t%s\t%s\t%s\t%s\n" % (r["accession"], gen[r["accession"]]["group"], r["contig"], r["location"], r["replicon_bp"]))
stats = dict(n_carriers=len(carr), n_windows=len(wins), n_lineages=len(rows), n_groups=len({r["group"] for r in rows}),
             carriers_per_lineage=dict(sorted(collections.Counter(r["n_carriers"] for r in rows).items())),
             n_single_genome_lineages=sum(1 for r in rows if r["n_genomes"] == 1), n_partial_lineages=sum(1 for r in rows if r["n_carriers"] < r["n_genomes"]),
             carriers_in_partial_lineages=sum(r["n_carriers"] for r in rows if r["n_carriers"] < r["n_genomes"]), max_carriers=rows[0]["n_carriers"],
             n_lineages_ge7=sum(1 for r in rows if r["n_carriers"] >= 7), carriers_in_ge7=sum(r["n_carriers"] for r in rows if r["n_carriers"] >= 7),
             n_multi_type_lineages=sum(1 for r in rows if sum(1 for k in LET if r[k]) > 1),
             per_type={k: dict(n_lineages=sum(1 for r in rows if r[k]), n_groups=len({r["group"] for r in rows if r[k]}), n_carriers=sum(r[k] for r in rows)) for k in LET},
             top_project=top_pj, top_project_windows=top_n, top_project_years=sorted({w["year"] for w in wins if w["project"] == top_pj}), wo_top=wo,
             replicon=dict(n=len(ac), n_plasmid=sum(1 for r in ac if r["location"] == "plasmid"), n_chromosome=sum(1 for r in ac if r["location"] == "chromosome"),
                           plasmid_kb_min=min(int(r["replicon_bp"]) for r in ac if r["location"] == "plasmid") / 1000.0, plasmid_kb_max=max(int(r["replicon_bp"]) for r in ac if r["location"] == "plasmid") / 1000.0,
                           chromosome_kb=[int(r["replicon_bp"]) / 1000.0 for r in ac if r["location"] == "chromosome"]),
             n_untruncated=sum(1 for w in wins if w["left_trunc"] == "0" and w["right_trunc"] == "0"), n_end_type_windows=sum(int(t["n_genomes"]) for t in types if "end" in (t["U"], t["D"])),
             n_complete=len(comp))
json.dump(stats, open(OUT + "/panels_stats.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps({k: v for k, v in stats.items() if k not in ("wo_top", "per_type")}, ensure_ascii=False))
for k in LET:
    print(k, stats["per_type"][k], wo[k])
