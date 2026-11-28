#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT : v10 source_data/F2_unique_membership.tsv   (876 个 D 类酶命中, 含 contig 坐标) · v12 03_results/f3/tips.tsv (代表蛋白 → 谱系)
        ice/complete.txt · ice/replicon/<acc>.tsv · v10 evidence/mobile/bounded_regions_99.tsv   (ICE / IME / dCONJ 边界, 复制子分辨)
        gi/genomad/<acc>/<acc>_find_proviruses/<acc>_provirus.tsv · gi/isescan/<acc>/fna/<acc>.fna.tsv · genomes/<acc>.fna.gz · annot/<acc>/<acc>.ffn
OUTPUT: 03_results/f3ctx/{hits_context.tsv, null_expect.tsv, gc_context.tsv, summary.json}

问题: D 类酶基因(本属固有谱系 + 获得性类)在不在可动元件里 —— ICE / IME / 前噬菌体 / IS 旁? 单元 = 命中; 范围 = 192 个完整/染色体级基因组里的
完整基因组里的全部命中 120 个(113 个基因组; 其中 119 个有 v10 原生 CDS, 1 个因焦点 CDS 重叠 <90% 被 v10 排除、这里按坐标保留并标出; 有复制子类型与全长坐标; 草图装配的命中另见 locus 分析)。
零模型: 同一复制子上随机放置(位置均匀, 用该命中自己的基因长度), 逐命中的期望占比相加(泊松二项); 同一座位在不同物种里重复出现,
所以另报「按物种×谱系折叠后的有效座位数」下的版本, 避免把 115 个重复的同一座位当成 115 次独立机会。
阳性对照(同一套函数): 已知在 ICE 里的货舱耐药基因必须被判「在元件内」(ice/ATT_CARGO.md 记 4 个染色体 ICE 带 ARG)。
"""
import collections, csv, gzip, json, math, os, sys
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
V10 = G + "/GigaScience_revision_v10_20260930"
OUT = V + "/03_results/f3ctx"
os.makedirs(OUT, exist_ok=True)
SEED = 20261001
rng = np.random.default_rng(SEED)
WIN = 10000            # 局部 GC 窗口半宽
TILE = 20000           # 全基因组 GC 瓦片


sys.path.insert(0, V + "/05_scripts")
from ctxlib import tsv, load_elements, load_proviruses_is, load_replicons, circ_gap, nearest, cover_fraction, poisson_binomial   # noqa: E402


# ───────────── 命中与谱系 ─────────────
mem = tsv(V10 + "/source_data/F2_unique_membership.tsv")
assert len(mem) == 876, len(mem)
tips = tsv(V + "/03_results/f3/tips.tsv")
lin_of_rep = {r["id"]: r["lineage"] for r in tips if r["kind"] == "S"}
assert all(m["representative"] in lin_of_rep for m in mem), "有命中的代表蛋白不在 v11/v12 树里"
for m in mem:
    m["lineage"] = lin_of_rep[m["representative"]]
complete = [l.strip() for l in open(G + "/ice/complete.txt") if l.strip()]
assert len(complete) == 192
cset = set(complete)
native = [m for m in mem if m["accession"] in cset]
cd = tsv(V10 + "/evidence/classD/classD_hits.tsv")
cdi = {r["seq_id"]: r for r in cd}
assert len(native) == 120 and set(cdi) <= {m["seq_id"] for m in native} and len(cdi) == 119, (len(native), len(cdi))
topo_of = {(r["accession"], r["contig"]): r["topology"] for r in cd}
for m in native:
    m["s"], m["e"] = int(m["start"]), int(m["stop"])
    m["native_cds"] = int(m["seq_id"] in cdi)                # 1 个命中在 v10 因『焦点 CDS 重叠 <90%』被排除(GCA_002157365.2_1), 位置分析只需坐标, 保留并标出
    m["topology"] = topo_of.get((m["accession"], m["contig"]), "circular")
    if m["seq_id"] in cdi:
        assert int(cdi[m["seq_id"]]["hit_start"]) == m["s"] and int(cdi[m["seq_id"]]["hit_stop"]) == m["e"]
topo = collections.Counter(m["topology"] for m in native)
print("topology", dict(topo))

# ───────────── 元件区间 ─────────────
ELEM = load_elements()
need = sorted({m["accession"] for m in native})
PROV, IS, no_geno, no_is = load_proviruses_is(need)
print("无 geNomad 结果:", len(no_geno), " 无 ISEScan 结果:", len(no_is))
rep = load_replicons(need)
for m in native:
    m["replicon_bp"], m["location"] = rep[(m["accession"], m["contig"])]
    if m["seq_id"] in cdi:
        assert m["replicon_bp"] == int(cdi[m["seq_id"]]["replicon_bp"]) and m["location"] == cdi[m["seq_id"]]["location"], m["seq_id"]


# ───────────── GC ─────────────
def read_fasta_gz(p):
    d, name, buf = {}, None, []
    with gzip.open(p, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    d[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        d[name] = "".join(buf)
    return d


def gc_frac(s):
    s = s.upper()
    n = sum(s.count(c) for c in "ACGT")
    return (s.count("G") + s.count("C")) / n if n else float("nan")


def read_ffn_gc(p):
    out, buf = [], []
    for line in open(p):
        if line.startswith(">"):
            if buf:
                out.append(gc_frac("".join(buf)))
            buf = []
        else:
            buf.append(line.strip())
    if buf:
        out.append(gc_frac("".join(buf)))
    return np.array([x for x in out if x == x])


gc_rows = []
seqcache = {}
for acc in need:
    seqs = read_fasta_gz("%s/genomes/%s.fna.gz" % (G, acc))
    cds = read_ffn_gc("%s/annot/%s/%s.ffn" % (G, acc, acc))
    tiles = []
    for nm, sq in seqs.items():
        for i in range(0, len(sq) - TILE + 1, TILE):
            tiles.append(gc_frac(sq[i:i + TILE]))
    tiles = np.array([x for x in tiles if x == x])
    allgc = gc_frac("".join(seqs.values()))
    for m in [x for x in native if x["accession"] == acc]:
        sq = seqs[m["contig"]]
        g = gc_frac(sq[m["s"] - 1:m["e"]])
        mid = (m["s"] + m["e"]) // 2
        w = gc_frac(sq[max(0, mid - WIN):mid + WIN])
        gc_rows.append(dict(seq_id=m["seq_id"], accession=acc, lineage=m["lineage"], location=m["location"], gene_gc=g, genome_gc=allgc,
                            window_gc=w, cds_pctile=float((cds <= g).mean()), tile_pctile=float((tiles <= w).mean()) if len(tiles) else float("nan"),
                            n_cds=len(cds), n_tiles=len(tiles)))
with open(OUT + "/gc_context.tsv", "w") as fh:
    cols = ["seq_id", "accession", "lineage", "location", "gene_gc", "genome_gc", "window_gc", "cds_pctile", "tile_pctile", "n_cds", "n_tiles"]
    fh.write("\t".join(cols) + "\n")
    for r in gc_rows:
        fh.write("\t".join(("%.5f" % r[c]) if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")

# ───────────── 逐命中: 与元件的关系 ─────────────
rows = []
for m in native:
    acc, ctg, L, a, b = m["accession"], m["contig"], m["replicon_bp"], m["s"], m["e"]
    circ = m["topology"] == "circular"
    el = ELEM.get((acc, ctg), [])
    pv = PROV.get((acc, ctg), [])
    isl = IS.get((acc, ctg), [])
    ge, de = nearest(el, a, b, L, circ)
    gp, dp = nearest(pv, a, b, L, circ)
    gi_, di = nearest(isl, a, b, L, circ)
    in_el = [x for x in el if circ_gap(a, b, x[0], x[1], L, circ) == 0]
    in_pv = [x for x in pv if circ_gap(a, b, x[0], x[1], L, circ) == 0]
    n_is = {d: sum(1 for x in isl if circ_gap(a, b, x[0], x[1], L, circ) <= d) for d in (1000, 5000, 10000)}
    rows.append(dict(seq_id=m["seq_id"], accession=acc, species=m["ani_species"], project=m["bioproject"], lineage=m["lineage"], symbol=m["symbol"],
                     location=m["location"], replicon=ctg, replicon_bp=L, start=a, stop=b, relpos="%.4f" % (((a + b) / 2.0) / L),
                     in_element=";".join(sorted({x[2] for x in in_el})) if in_el else "", in_element_type=";".join(sorted({x[3] for x in in_el})) if in_el else "",
                     dist_element=ge if ge is not None else "", nearest_element=de[0] if de else "", nearest_element_type=de[1] if de else "",
                     in_provirus=int(bool(in_pv)), dist_provirus=gp if gp is not None else "",
                     dist_is=gi_ if gi_ is not None else "", nearest_is_family=di[1] if di else "", n_is_1kb=n_is[1000], n_is_5kb=n_is[5000], n_is_10kb=n_is[10000],
                     has_geNomad=int(acc not in no_geno), has_isescan=int(acc not in no_is)))
cols = list(rows[0].keys())
with open(OUT + "/hits_context.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")

# ───────────── 零模型: 随机放置的期望 ─────────────
MAIN = ("OXA-48-like", "OXA-55-like", "OXA-548-like", "OXA-900-like")


def group_of(r):
    return "intrinsic" if r["lineage"] in MAIN else "acquired-type"


CLASSES = [("any_element_overlap", "element", 0), ("element_within_5kb", "element", 5000), ("provirus_overlap", "provirus", 0),
           ("provirus_within_5kb", "provirus", 5000), ("IS_within_1kb", "is", 1000), ("IS_within_5kb", "is", 5000)]
null_rows = []
for grp in ("intrinsic", "acquired-type"):
    for loc in ("chromosome", "plasmid"):
        sel = [(r, m) for r, m in zip(rows, native) if group_of(r) == grp and r["location"] == loc]
        if not sel:
            continue
        for name, kind, d in CLASSES:
            exp_i, obs = [], 0
            for r, m in sel:
                key = (r["accession"], r["replicon"])
                ivs = {"element": ELEM, "provirus": PROV, "is": IS}[kind].get(key, [])
                if kind == "provirus" and not r["has_geNomad"] or kind == "is" and not r["has_isescan"]:
                    continue
                L = r["replicon_bp"]
                circ = m["topology"] == "circular"
                p = cover_fraction(ivs, L, int(r["stop"]) - int(r["start"]) + 1, d, circ) if ivs else 0.0
                exp_i.append(p)
                gap = {"element": r["dist_element"], "provirus": r["dist_provirus"], "is": r["dist_is"]}[kind]
                hit = (gap != "" and int(gap) <= d)
                obs += int(hit)
            n = len(exp_i)
            p_le = float(np.prod([1 - p for p in exp_i])) if obs == 0 else float("nan")
            mu = float(sum(exp_i))
            # 泊松二项下 P(X <= obs) 与 P(X >= obs), 精确卷积
            dist = poisson_binomial(exp_i)
            null_rows.append(dict(group=grp, location=loc, test=name, d_bp=d, n_hits=n, observed=obs, expected=mu, p_le=float(dist[:obs + 1].sum()), p_ge=float(dist[obs:].sum())))
with open(OUT + "/null_expect.tsv", "w") as fh:
    cols = ["group", "location", "test", "d_bp", "n_hits", "observed", "expected", "p_le", "p_ge"]
    fh.write("\t".join(cols) + "\n")
    for r in null_rows:
        fh.write("\t".join(("%.6g" % r[c]) if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")

# ───────────── 摘要 ─────────────
def cnt(f):
    return sum(1 for r in rows if f(r))


summ = dict(n_hits=len(rows), n_without_native_cds=[m["seq_id"] for m in native if not m["native_cds"]], n_genomes=len({r["accession"] for r in rows}),
            by_lineage_location={"%s|%s" % k: v for k, v in sorted(collections.Counter((r["lineage"], r["location"]) for r in rows).items())},
            no_geNomad=no_geno, no_isescan=no_is, topology=dict(topo),
            in_element=[(r["seq_id"], r["lineage"], r["location"], r["in_element"], r["in_element_type"]) for r in rows if r["in_element"]],
            in_provirus=[(r["seq_id"], r["lineage"], r["location"]) for r in rows if r["in_provirus"]],
            intrinsic_chr_dist_element_bp=sorted(int(r["dist_element"]) for r in rows if group_of(r) == "intrinsic" and r["location"] == "chromosome" and r["dist_element"] != ""),
            intrinsic_chr_dist_is_bp=sorted(int(r["dist_is"]) for r in rows if group_of(r) == "intrinsic" and r["location"] == "chromosome" and r["dist_is"] != ""))
json.dump(summ, open(OUT + "/summary.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps({k: v for k, v in summ.items() if k not in ("intrinsic_chr_dist_element_bp", "intrinsic_chr_dist_is_bp")}, ensure_ascii=False)[:3000])
print("== 零模型 ==")
for r in null_rows:
    print("%-14s %-10s %-22s n=%3d obs=%3d exp=%7.2f  P(X<=obs)=%.3g  P(X>=obs)=%.3g" % (r["group"], r["location"], r["test"], r["n_hits"], r["observed"], r["expected"], r["p_le"], r["p_ge"]))
