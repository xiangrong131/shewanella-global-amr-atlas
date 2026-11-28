#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v20 · 谱系 / ST 层: 「什么重要的 ST 型」—— 官方 MLST 只覆盖 S. algae 支系, 所以并排给两把尺子:
  ① PubMLST Shewanella 方案(mlst 2.32.2, 库 2025-12-29, 8 位点: 16S_rRNA adk atpB guaA gyrB mdh recA rpoS; 92 个 ST)的整队列分型率与 ST 分布;
  ② 全基因组 ANI 单连接聚类(skani --medium --no-learned-ani; 阈值用 ST 同源基因对校准) —— 对所有物种都有定义的「基因组谱系」。
INPUT : 03_results/f_lineage/{ani_sparse.tsv, mlst_raw.tsv} · mlst 库的 shewanella.txt(ST 档案表) · backbone/cohort_qc.tsv · 03_results/f1r/{presence.tsv, genomes.tsv, bubble_rows.tsv}
OUTPUT: 03_results/f_lineage/{lineage.tsv, st_summary.tsv, calib.tsv, ndm1_lineage.tsv, ndm1_rank_null.tsv, lineage_matrix.tsv, lineage_stats.json}
        v24 新增 ndm1_rank_null.tsv: 同一批置换(T* 的 9,999 次, 不新增随机数调用)里『第 k 大谱系含几个携带者』的分布 —— F4 b 的零模型带

不自建等位编号冒充 ST: 官方 ST = mlst 在 8 个位点上都精确命中(无 ~ ? - 标记)时给的号; 「st7」= 16S 位点缺失 / 不精确时, 其余 7 个看家位点都精确且与档案表中**唯一一个** ST 的 7 位点一致 —— 标成近似, 单独报个数。
"""
import collections, csv, json, os, re, sys
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
L = V + "/03_results/f_lineage"
PROFILE = "${CONDA_PREFIX:-/opt/conda}/envs/mlst32/db/pubmlst/shewanella/shewanella.txt"
THRESH = [99.0, 99.5, 99.9, 99.99]
MIN_AF = 50.0
NPERM, SEED = 9999, 20261009


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


qc = {r["accession"]: r for r in tsv(G + "/backbone/cohort_qc.tsv")}
PASS = [l.strip() for l in open(V + "/03_results/phylo_cohort/pass_accessions.txt") if l.strip()]
assert len(PASS) == 1319
idx = {a: i for i, a in enumerate(PASS)}
gen = {r["accession"]: r for r in tsv(V + "/03_results/f1r/genomes.tsv")}
pres = {r["accession"]: r for r in tsv(V + "/03_results/f1r/presence.tsv")}
brow = {r["key"]: r for r in tsv(V + "/03_results/f1r/bubble_rows.tsv")}


def acc_of(path):
    return os.path.basename(path).replace(".fna.gz", "")


# ── ANI 边 ──
edges = []
with open(L + "/ani_sparse.tsv") as fh:
    next(fh)
    for line in fh:
        f = line.rstrip("\n").split("\t")
        a, b = acc_of(f[0]), acc_of(f[1])
        ani, afr, afq = float(f[2]), float(f[3]), float(f[4])
        if a == b or min(afr, afq) < MIN_AF:
            continue
        edges.append((idx[a], idx[b], ani, min(afr, afq)))
print("ANI 边 %d (AF>=%g)" % (len(edges), MIN_AF))


def clusters_at(T):
    par = list(range(len(PASS)))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, j, ani, af in edges:
        if ani >= T:
            ri, rj = find(i), find(j)
            if ri != rj:
                par[max(ri, rj)] = min(ri, rj)
    roots = [find(i) for i in range(len(PASS))]
    sizes = collections.Counter(roots)
    # 编号: 大小降序, 并列按最小登记号
    first = {}
    for i, r in enumerate(roots):
        first.setdefault(r, PASS[i])
    order = sorted(sizes, key=lambda r: (-sizes[r], first[r]))
    lab = {r: "L%03d" % (k + 1) for k, r in enumerate(order)}
    return [lab[r] for r in roots]


clu = {T: clusters_at(T) for T in THRESH}

# ── MLST ──
prof = [r for r in tsv(PROFILE)]
LOCI = [k for k in prof[0].keys() if k != "ST"]
HK = [k for k in LOCI if k != "16S_rRNA"]
assert len(prof) == 92 and LOCI == ["16S_rRNA", "adk", "atpB", "guaA", "gyrB", "mdh", "recA", "rpoS"], (len(prof), LOCI)
by7 = collections.defaultdict(set)
for r in prof:
    by7[tuple(r[k] for k in HK)].add(r["ST"])
mlst = {}
with open(L + "/mlst_raw.tsv") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        a = acc_of(f[0])
        calls = {}
        for x in f[3:]:
            m = re.match(r"([^()]+)\((.*)\)$", x)
            calls[m.group(1)] = m.group(2)
        mlst[a] = dict(st=f[2], calls=calls)
assert set(mlst) == set(PASS), (len(mlst), len(set(PASS) - set(mlst)))


def exact(v):
    return bool(re.fullmatch(r"\d+", v))


st_off, st7, n7, pat = {}, {}, {}, {}
for a in PASS:
    m = mlst[a]
    st_off[a] = m["st"] if exact(m["st"]) else ""
    e7 = [m["calls"].get(k, "-") for k in HK]
    n7[a] = sum(1 for v in e7 if exact(v))
    s7 = ""
    if n7[a] == 7:
        c = by7.get(tuple(e7), set())
        if len(c) == 1:
            s7 = next(iter(c))
    st7[a] = s7
    pat[a] = "".join("E" if exact(m["calls"].get(k, "-")) else ("N" if "~" in m["calls"].get(k, "") else ("P" if "?" in m["calls"].get(k, "") else ("M" if "," in m["calls"].get(k, "") else "-"))) for k in LOCI)
# 官方 ST 必须与 7 位点推断一致(自检)
for a in PASS:
    if st_off[a] and n7[a] == 7:
        assert st7[a] in ("", st_off[a]) or st_off[a] in by7[tuple(mlst[a]["calls"][k] for k in HK)], a
st_any = {a: st_off[a] or st7[a] for a in PASS}

# ── 物种组 / 支系 ──
CLADE = {"Shewanella algae", "Shewanella chilikensis", "Shewanella indica", "Shewanella carassii"}
sp = {a: qc[a]["ani_species"] for a in PASS}
in_clade = {a: sp[a] in CLADE for a in PASS}
n_clade = sum(in_clade.values())
rows = []
for sname, sel in (("all", PASS), ("S. algae clade", [a for a in PASS if in_clade[a]]), ("other species", [a for a in PASS if not in_clade[a]])):
    n = len(sel)
    rows.append(dict(set=sname, n=n, official_st=sum(1 for a in sel if st_off[a]), st7_extra=sum(1 for a in sel if not st_off[a] and st7[a]), any_st=sum(1 for a in sel if st_any[a]),
                     n7_exact=sum(1 for a in sel if n7[a] == 7), n_distinct_st=len({st_any[a] for a in sel if st_any[a]}), s16_not_exact_but_7_exact=sum(1 for a in sel if n7[a] == 7 and not st_off[a])))
with open(L + "/st_summary.tsv", "w") as fh:
    cols = ["set", "n", "official_st", "st7_extra", "any_st", "n7_exact", "s16_not_exact_but_7_exact", "n_distinct_st"]
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")
print("\n".join(str(r) for r in rows))

# ── 阈值校准: 同 ST 的基因组对是否被聚到同一簇 ──
typed = [a for a in PASS if st_any[a]]
ti = [idx[a] for a in typed]
calib = []
for T in THRESH:
    cl = clu[T]
    same_st = same_cl = both = 0
    for x in range(len(typed)):
        for y in range(x + 1, len(typed)):
            s = st_any[typed[x]] == st_any[typed[y]]
            c = cl[ti[x]] == cl[ti[y]]
            same_st += s
            same_cl += c
            both += s and c
    rec = both / same_st if same_st else float("nan")
    prec = both / same_cl if same_cl else float("nan")
    f1 = 2 * rec * prec / (rec + prec) if rec == rec and prec == prec and rec + prec > 0 else float("nan")
    calib.append(dict(threshold=T, n_typed=len(typed), same_st_pairs=same_st, same_cluster_pairs=same_cl, both=both, recall=rec, precision=prec, f1=f1,
                      n_clusters=len(set(cl)), n_singletons=sum(1 for v in collections.Counter(cl).values() if v == 1), largest=max(collections.Counter(cl).values())))
with open(L + "/calib.tsv", "w") as fh:
    cols = ["threshold", "n_typed", "same_st_pairs", "same_cluster_pairs", "both", "recall", "precision", "f1", "n_clusters", "n_singletons", "largest"]
    fh.write("\t".join(cols) + "\n")
    for r in calib:
        fh.write("\t".join(("%.4f" % r[c]) if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
for r in calib:
    print("T=%.2f recall=%.3f precision=%.3f f1=%.3f clusters=%d singletons=%d largest=%d" % (r["threshold"], r["recall"], r["precision"], r["f1"], r["n_clusters"], r["n_singletons"], r["largest"]))
best = max(calib, key=lambda r: (r["f1"] if r["f1"] == r["f1"] else -1, r["threshold"]))
TSTAR = best["threshold"]

# ── 逐基因组表 ──
with open(L + "/lineage.tsv", "w") as fh:
    cols = ["accession", "species", "group", "bioproject", "unit", "level", "st_official", "st7", "mlst_pattern"] + ["lin_%g" % T for T in THRESH] + ["lineage"]
    fh.write("\t".join(cols) + "\n")
    for a in PASS:
        i = idx[a]
        fh.write("\t".join([a, sp[a], gen[a]["group"], gen[a]["bioproject"], qc[a]["bioproject"] + "|" + sp[a], gen[a]["assembly_level"], st_off[a], st7[a], pat[a]] + [clu[T][i] for T in THRESH] + [clu[TSTAR][i]]) + "\n")

# ── NDM-1 携带者: 成片(克隆)还是散在? 谱系簇数 vs 同物种随机放置 ──
rng = np.random.default_rng(SEED)
car = [a for a in PASS if int(pres[a]["blaNDM-1"])]
assert len(car) == int(brow["blaNDM-1"]["n_genomes"]) == 84
grp_of = {a: gen[a]["group"] for a in PASS}
by_grp = collections.defaultdict(list)
for a in PASS:
    by_grp[grp_of[a]].append(a)
kg = collections.Counter(grp_of[a] for a in car)
res = []
for T in THRESH:
    cl = clu[T]
    ci = [idx[a] for a in car]
    cc = collections.Counter(cl[i] for i in ci)
    obs_n, obs_big = len(cc), cc.most_common(1)[0][1]
    obs_multi = sum(v for v in cc.values() if v >= 2)
    nper = NPERM if T == TSTAR else 2000
    nulls, nulls_big, nulls_rank = [], [], []
    for _ in range(nper):                                   # 零模型: 同样多的携带者, 在各物种组内按各组携带者个数随机放置(保持物种组成)
        pick = []
        for g, k in kg.items():
            js = rng.choice(len(by_grp[g]), size=k, replace=False)
            pick += [by_grp[g][j] for j in js]
        pc = collections.Counter(cl[idx[a]] for a in pick)
        nulls.append(len(pc))
        nulls_big.append(pc.most_common(1)[0][1])
        if T == TSTAR:
            nulls_rank.append(sorted(pc.values(), reverse=True))                                  # v24: 只记录, 不动随机数流
    nulls = np.array(nulls)
    if T == TSTAR:                                                                              # v24: 排名-携带者数的零分布(第 k 大谱系含几个携带者; 不足 k 个谱系记 0)
        RK = 90
        M = np.zeros((len(nulls_rank), RK), dtype=int)
        for i_, v_ in enumerate(nulls_rank):
            M[i_, :min(RK, len(v_))] = v_[:RK]
        obs_sorted = sorted(cc.values(), reverse=True)
        rank_rows = []
        for k_ in range(RK):
            col_ = M[:, k_]
            rank_rows.append(dict(rank=k_ + 1, obs=obs_sorted[k_] if k_ < len(obs_sorted) else 0, null_mean=float(col_.mean()), null_lo=int(np.percentile(col_, 2.5)), null_med=int(np.percentile(col_, 50)),
                                  null_hi=int(np.percentile(col_, 97.5)), p_ge=(1 + int((col_ >= (obs_sorted[k_] if k_ < len(obs_sorted) else 0)).sum())) / (len(col_) + 1)))
        assert sum(obs_sorted) == len(car) and all(int(M[i_].sum() + sum(v_[RK:])) == len(car) for i_, v_ in enumerate(nulls_rank[:200])), "排名分布与携带者总数对不上"
        with open(L + "/ndm1_rank_null.tsv", "w") as fh:
            rcols_ = ["rank", "obs", "null_mean", "null_lo", "null_med", "null_hi", "p_ge"]
            fh.write("\t".join(rcols_) + "\n")
            for r_ in rank_rows:
                fh.write("\t".join(("%.4f" % r_[c]) if isinstance(r_[c], float) else str(r_[c]) for c in rcols_) + "\n")
    res.append(dict(threshold="%g%s" % (T, "*" if T == TSTAR else ""), n_carriers=len(car), n_lineages=obs_n, null_mean=float(nulls.mean()), null_lo=int(np.percentile(nulls, 2.5)), null_hi=int(np.percentile(nulls, 97.5)),
                    p_le=(1 + int((nulls <= obs_n).sum())) / (len(nulls) + 1), largest_cluster_carriers=obs_big, null_largest_mean=float(np.mean(nulls_big)),
                    carriers_in_multi_carrier_lineages=obs_multi, n_perm=len(nulls)))
with open(L + "/ndm1_lineage.tsv", "w") as fh:
    cols = ["threshold", "n_carriers", "n_lineages", "null_mean", "null_lo", "null_hi", "p_le", "largest_cluster_carriers", "null_largest_mean", "carriers_in_multi_carrier_lineages", "n_perm"]
    fh.write("\t".join(cols) + "\n")
    for r in res:
        fh.write("\t".join(("%.4f" % r[c]) if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
for r in res:
    print(r)

# ── 谱系 × 决定子 的携带(只含有 >= MIN_LIN 个基因组且所在物种有 NDM-1 携带者的谱系) ──
MIN_LIN = 5
KEYS = ["blaNDM-1", "sul1", "floR", "sul2", "tet(A)", "tet(X4/X5)", "mcr-4/-4.3", "aph(3'')-Ib", "ble"]
ndm_sp = {sp[a] for a in car}
cl = clu[TSTAR]
bylin = collections.defaultdict(list)
for a in PASS:
    bylin[cl[idx[a]]].append(a)
mat = []
for lin, ms in bylin.items():
    if len(ms) < MIN_LIN or not ({sp[a] for a in ms} & ndm_sp):
        continue
    spc = collections.Counter(sp[a] for a in ms)
    sts = collections.Counter(st_any[a] for a in ms if st_any[a])
    row = dict(lineage=lin, species=spc.most_common(1)[0][0], n_species=len(spc), n_genomes=len(ms), n_projects=len({qc[a]["bioproject"] for a in ms}), st=";".join("%s:%d" % kv for kv in sts.most_common(3)))
    for k in KEYS:
        row[k] = sum(int(pres[a][k]) for a in ms)
    mat.append(row)
mat.sort(key=lambda r: (-r["n_genomes"], r["lineage"]))
mcols = ["lineage", "species", "n_species", "n_genomes", "n_projects", "st"] + KEYS
with open(L + "/lineage_matrix.tsv", "w") as fh:
    fh.write("\t".join(mcols) + "\n")
    for r in mat:
        fh.write("\t".join(str(r[c]) for c in mcols) + "\n")
stats = dict(tstar=TSTAR, thresholds=THRESH, n_clade=n_clade, st_rows=rows, calib=calib, ndm1_lineage=res, n_lineages_in_matrix=len(mat),
             top_st_clade=dict(collections.Counter(st_any[a] for a in PASS if in_clade[a] and st_any[a]).most_common(10)))
json.dump(stats, open(L + "/lineage_stats.json", "w"), ensure_ascii=False, indent=1, default=str)
print("T* =", TSTAR, " lineages in matrix:", len(mat))
for r in mat[:25]:
    print(r["lineage"], r["species"], r["n_genomes"], r["n_projects"], r["st"], [r[k] for k in KEYS])
