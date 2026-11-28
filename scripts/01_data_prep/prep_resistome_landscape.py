#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v13 · 耐药组的分布: 谁带什么(物种 × 耐药决定子)、在哪种来源里(来源 × 物种, 逐基因组)、集中在几个 BioProject。
INPUT : backbone/cohort_qc.tsv · fig/data_resistome.tsv · amr/oxa_carriage.tsv · 03_results/f6/F6_stats.json(口径核对)
OUTPUT: 03_results/f1r/{genomes.tsv, niche_audit.tsv, bubble_rows.tsv, bubble_cells.tsv, presence.tsv(v20 新增), niche_cells.tsv, niche_tests.tsv, priority.tsv, concentration.json, stats.json}
        v17 新增: project_carriers.tsv(逐 BioProject 的基因组数 · 携带者数 · 按携带者排名 · 累计)· project_group_carriers.tsv(携带者按物种组拆开)—— F2 c 的数据

口径(与 prep_f6.py 逐字一致, 并断言同一批数):
  · 只取 type=="AMR" 的命中; 「获得性」= 去掉泛标签 blaOXA、本属固有 OXA 等位与 qnrA 全族之后剩下的命中; 全 1,431 个基因组里零获得性 == 1182。
  · 药物类别 = vstyle.drug_group(8 个显示组), 与 F6 a 的「0 / 1–2 / ≥3 个药物类别」同一把尺。
三个计数口径并列(公共基因组的携带率取决于数什么, 见记忆 feedback_prevalence_must_state_counting_unit):
  ① 基因组(每个装配一票) ② 独立采样单元 = BioProject × ANI 物种(单元里有一个携带就算携带) ③ 谱系 = 物种本身(行即谱系)。
来源标签: cohort_qc 的 niche 来自关键词映射, 有错配(「临床」里混着海参、蛤、蜗牛粪、纤毛虫)。这里按 (niche_field, niche_value) 原串逐条审过,
  7 个值显式改判, 全部写进 niche_audit.tsv; 改判表的键必须在数据里真实出现(双向断言), 防手敲静默变 0。
来源检验(预先设定, 不看结果再挑): 只检验「至少有 2 个来源组各 >= 20 个基因组且各 >= 3 个采样单元」的物种; 统计量 = 各来源组携带率的 χ² 型离散度,
  置换单位 = (BioProject × 来源组)采样单元, 在物种内整体换来源标签(保持每个单元的基因组数与携带数不变)。多重比较 Bonferroni(检验的物种数)。
"""
import collections, csv, itertools, json, os, sys
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
W = G + "/v12_pipeline"
OUT = W + "/03_results/f1r"
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, W + "/05_scripts")
sys.path.insert(0, G)
from vstyle import drug_group, DRUG_ORDER   # noqa: E402
from _pal import PAL                         # noqa: E402

SEED, NPERM, NBOOT = 20261002, 9999, 4999
MIN_N, MIN_UNITS = 20, 3


def T(p):
    return list(csv.DictReader(open(G + "/" + p, encoding="utf-8"), delimiter="\t"))


qc, rz, oxa = T("backbone/cohort_qc.tsv"), T("fig/data_resistome.tsv"), {r["accession"]: r for r in T("amr/oxa_carriage.tsv")}
ALL = [r["accession"] for r in qc]
meta = {r["accession"]: r for r in qc}
AMR = [r for r in rz if r["type"] == "AMR"]
assert len(AMR) == 3175, len(AMR)

# ── 获得性口径(与 prep_f6.py 同) ──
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
cls_of = {}
for r in acq_hits:
    cls_of.setdefault(r["symbol"], drug_group(r["cls"]))
f6 = json.load(open(W + "/03_results/f6/F6_stats.json"))
assert sum(1 for a in ALL if not has.get(a)) == f6["zero"] == 1182, "⛔ 口径漂了: 零获得性不是 1182"
assert len(acq_hits) == f6["n_acquired_hits"], (len(acq_hits), f6["n_acquired_hits"])

PASS = [a for a in ALL if meta[a]["qc_status"] == "PASS"]
assert len(PASS) == 1319
assert all(meta[a]["bioproject"] for a in PASS), "有 PASS 基因组没有 BioProject"

# ── 物种组(与 F6 同一规则: 只取有调色板专属色的物种, 其余并入 Other species) ──
spc = collections.Counter(meta[a]["ani_species"] for a in ALL)
named = [s for s, _ in spc.most_common() if s in PAL["species"] and s != "unassigned"]


def grp(a):
    s = meta[a]["ani_species"]
    return s if s in named else ("unassigned" if s == "unassigned" else "Other species")


gsize = collections.Counter(grp(a) for a in PASS)
groups = sorted([g for g in gsize if g != "Other species"], key=lambda g: (-gsize[g], g)) + ["Other species"]

# ── 来源组: 默认映射 + 7 个显式改判(键取数据原串, 双向断言) ──
NICHE_EN = {"临床": "Clinical", "医院污水": "Hospital", "医院环境": "Hospital", "水生动植物": "Aquatic biota",
            "食品": "Food", "水体": "Water", "沉积物": "Sediment/soil", "土壤": "Sediment/soil",
            "污水": "Wastewater", "工业": "Wastewater", "畜禽": "Unknown", "昆虫": "Unknown", "": "Unknown"}
NICHE_ORDER = ["Clinical", "Hospital", "Aquatic biota", "Food", "Water", "Sediment/soil", "Wastewater", "Unknown"]
OVERRIDE = {   # (niche, niche_field, niche_value) → 来源组; 原 niche 标签在这 7 个值上与原串不符(海参/蛤/蜗牛粪/纤毛虫/粪便宿主不明; 海草/海鞘被归进水体)
    ("临床", "host", "Apostichopus japonicus"): "Aquatic biota",
    ("临床", "env_medium", "blood clam-associated microbiota"): "Aquatic biota",
    ("临床", "isolation_source", "Cleopatra sp. freshwater snail feces"): "Aquatic biota",
    ("临床", "isolation_source", "Ciliate: Metopus sp. strain NARRIV"): "Unknown",
    ("临床", "env_medium", "feces"): "Unknown",
    ("水体", "host", "seagrass"): "Aquatic biota",
    ("水体", "host", "sea squirt"): "Aquatic biota",
}
seen_keys = collections.Counter()
for a in PASS:
    seen_keys[(meta[a]["niche"], meta[a]["niche_field"], meta[a]["niche_value"])] += 1
assert all(k in seen_keys for k in OVERRIDE), [k for k in OVERRIDE if k not in seen_keys]
assert {k[0] for k in seen_keys} <= set(NICHE_EN), {k[0] for k in seen_keys} - set(NICHE_EN)
niche_of = {}
for a in PASS:
    k = (meta[a]["niche"], meta[a]["niche_field"], meta[a]["niche_value"])
    niche_of[a] = OVERRIDE.get(k, NICHE_EN[meta[a]["niche"]])
assert set(niche_of.values()) <= set(NICHE_ORDER)
with open(OUT + "/niche_audit.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("niche_raw\tniche_field\tniche_value\tn_genomes\tgroup\toverride\n")
    for k in sorted(seen_keys):
        fh.write("%s\t%s\t%s\t%d\t%s\t%d\n" % (k[0], k[1], k[2], seen_keys[k], OVERRIDE.get(k, NICHE_EN[k[0]]), int(k in OVERRIDE)))
n_override = sum(seen_keys[k] for k in OVERRIDE)

# ── 逐基因组表 ──
nacq = {a: len(has.get(a, ())) for a in PASS}
cls_set = {a: sorted({cls_of[s] for s in has.get(a, ())}, key=lambda c: DRUG_ORDER.index(c)) for a in PASS}
ncls = {a: len(cls_set[a]) for a in PASS}
BIN = lambda k: "0" if k == 0 else ("1-2" if k <= 2 else "3+")
unit_of = {a: (meta[a]["bioproject"], meta[a]["ani_species"]) for a in PASS}
with open(OUT + "/genomes.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("accession\tgroup\tspecies\tbioproject\tniche_group\tassembly_level\tn_acquired\tn_classes\tbin\tclasses\n")
    for a in sorted(PASS, key=lambda a: (groups.index(grp(a)), NICHE_ORDER.index(niche_of[a]), meta[a]["bioproject"], a)):
        fh.write("%s\t%s\t%s\t%s\t%s\t%s\t%d\t%d\t%s\t%s\n" % (a, grp(a), meta[a]["ani_species"], meta[a]["bioproject"], niche_of[a], meta[a]["assembly_level"],
                                                          nacq[a], ncls[a], BIN(ncls[a]), ";".join(cls_set[a])))
carriers = [a for a in PASS if nacq[a] > 0]
assert len(carriers) == 241, len(carriers)

# ── F2 a 色条列的逐基因组性状(与 03_results/f2/tips.tsv 里 v10 来的五个旧性状逐位核对) ──
TRAIT_SYMS = [("qnrA", None), ("NDM", ("blaNDM-1",)), ("mcr", ("mcr-4", "mcr-4.3")), ("floR", ("floR",)), ("sul1", ("sul1",)), ("tetA", ("tet(A)",))]
qnr_set = set()
for r in AMR:
    if meta[r["accession"]]["qc_status"] == "PASS" and r["symbol"].startswith("qnrA"):
        qnr_set.add(r["accession"])
sym_pass = collections.defaultdict(set)
for r in acq_hits:
    if meta[r["accession"]]["qc_status"] == "PASS":
        sym_pass[r["symbol"]].add(r["accession"])
tflag = {}
for key, syms in TRAIT_SYMS:
    tflag[key] = qnr_set if syms is None else set().union(*[sym_pass.get(x, set()) for x in syms])
with open(OUT + "/traits.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("accession\t" + "\t".join(k for k, _ in TRAIT_SYMS) + "\tn_classes\tbin\n")
    for a_ in sorted(PASS):
        fh.write(a_ + "\t" + "\t".join(str(int(a_ in tflag[k])) for k, _ in TRAIT_SYMS) + "\t%d\t%s\n" % (ncls[a_], BIN(ncls[a_])))
tips_v10 = {r["accession"]: r for r in T("v12_pipeline/03_results/f2/tips.tsv")}
assert len(tips_v10) == 192
for a_, r in tips_v10.items():
    for k in ("qnrA", "NDM", "floR", "sul1", "tetA"):
        assert int(r[k]) == int(a_ in tflag[k]), ("⛔ F2 a 性状与 v10 不一致", a_, k, r[k], a_ in tflag[k])

# ═════════ 气泡矩阵: 决定子 × 物种组, 三个口径并列 ═════════
fam = collections.defaultdict(set)         # 固有: 行 → 携带基因组
for a in PASS:
    for f in (oxa[a]["all_oxa_families"] or "").split(";"):
        if f:
            fam[f.split(":")[0]].add(a)
qnr = set()
for r in AMR:
    if r["accession"] in meta and meta[r["accession"]]["qc_status"] == "PASS" and r["symbol"].startswith("qnrA"):
        qnr.add(r["accession"])
sym_has = collections.defaultdict(set)     # 符号 → 携带基因组(PASS)
for r in acq_hits:
    if meta[r["accession"]]["qc_status"] == "PASS":
        sym_has[r["symbol"]].add(r["accession"])


def anyof(*syms):
    out = set()
    for s in syms:
        out |= sym_has.get(s, set())
    return out


def prefix(*pfx):
    out = set()
    for s, v in sym_has.items():
        if s.startswith(pfx):
            out |= v
    return out


INTRINSIC = [  # (key, display, kind, drug group, carriers, priority)
    ("OXA-55", "OXA-55-like", "intrinsic", "BETA-LACTAM", fam["OXA-55"], 0),
    ("OXA-48", "OXA-48-like", "intrinsic", "BETA-LACTAM", fam["OXA-48"], 0),
    ("OXA-548", "OXA-548-like", "intrinsic", "BETA-LACTAM", fam["OXA-548"], 0),
    ("OXA-900", "OXA-900-like", "intrinsic", "BETA-LACTAM", fam["OXA-?"], 0),
    ("qnrA", "qnrA", "intrinsic", "QUINOLONE", qnr, 0),
]
assert [len(r[4]) for r in INTRINSIC] == [467, 181, 117, 31, 482], [len(r[4]) for r in INTRINSIC]
# 获得性行的入选规则(独立审阅 2026-10-02: 旧版手挑 22 行, 台账写的『每个至少 6 个基因组』并不是实际规则; 现在由数据定):
#   通过质控的基因组里携带 >= MIN_ROW_GENOMES 个的获得性决定子(同一基因的变体合并成一行), 外加两个指名的决定子(低于阈值也画: 与最后线药物 / 超广谱 β-内酰胺酶相关)。
MIN_ROW_GENOMES = 30
GROUPS = {   # 显示名 → 成员判定(同一基因的变体 / 指名的决定子组)
    "mcr-4/-4.3": lambda s_: s_ in ("mcr-4", "mcr-4.3"),
    "tet(X4/X5)": lambda s_: s_ in ("tet(X4)", "tet(X5)"),
    "PER/VEB/CTX-M": lambda s_: s_.startswith(("blaPER", "blaVEB", "blaCTX-M")),
}
NAMED = ("tet(X4/X5)", "PER/VEB/CTX-M")
PRIORITY_ROWS = ("blaNDM-1", "mcr-4/-4.3", "tet(X4/X5)", "PER/VEB/CTX-M")
acq_has, acq_cls = collections.OrderedDict(), {}
for s_ in sorted(sym_has):
    disp_ = next((g_ for g_, f_ in GROUPS.items() if f_(s_)), s_)
    acq_has.setdefault(disp_, set()).update(sym_has[s_])
    acq_cls.setdefault(disp_, cls_of[s_])
by_count = {d_: len(c_) for d_, c_ in acq_has.items()}
inc = [d_ for d_ in acq_has if by_count[d_] >= MIN_ROW_GENOMES or d_ in NAMED]
exc = [d_ for d_ in acq_has if d_ not in inc]
assert max(by_count[d_] for d_ in exc) < min(by_count[d_] for d_ in inc if d_ not in NAMED), "入选阈值的切口落在并列上"
assert all(d_ in acq_has for d_ in NAMED) and all(d_ in inc for d_ in PRIORITY_ROWS)
ACQ = sorted(inc, key=lambda d_: (DRUG_ORDER.index(acq_cls[d_]), -by_count[d_], d_))
ROWS = INTRINSIC + [(d_, d_, "acquired", acq_cls[d_], acq_has[d_], int(d_ in PRIORITY_ROWS)) for d_ in ACQ]
assert len({r[0] for r in ROWS}) == len(ROWS)
units_g = collections.defaultdict(set)
for a in PASS:
    units_g[grp(a)].add(unit_of[a])
with open(OUT + "/bubble_rows.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("row\tkey\tdisplay\tkind\tdrug\tpriority\tn_genomes\tn_units\tn_species_groups\trule\n")
    for i, (key, disp, kind, drug, cs, pri) in enumerate(ROWS):
        us = {unit_of[a] for a in cs}
        rule_ = "intrinsic" if kind == "intrinsic" else ("count" if len(cs) >= MIN_ROW_GENOMES else "named")
        fh.write("%d\t%s\t%s\t%s\t%s\t%d\t%d\t%d\t%d\t%s\n" % (i, key, disp, kind, drug, pri, len(cs), len(us), len({grp(a) for a in cs}), rule_))
with open(OUT + "/bubble_cells.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("row\tgroup\tn_genomes\tn_carriers\tgenome_prev\tn_units\tn_unit_carriers\tunit_prev\n")
    for i, (key, disp, kind, drug, cs, pri) in enumerate(ROWS):
        for g in groups:
            ng = gsize[g]
            kc = sum(1 for a in cs if grp(a) == g)
            ug = units_g[g]
            ku = len({unit_of[a] for a in cs if grp(a) == g})
            fh.write("%d\t%s\t%d\t%d\t%.6f\t%d\t%d\t%.6f\n" % (i, g, ng, kc, kc / ng, len(ug), ku, ku / len(ug)))

# v20 · 逐基因组 × 28 行的携带 0/1 —— 与上面 bubble_cells 用的是同一批集合(prep_gains.py 与 prep_lineage.py 读它, 不再另立一把尺子)
with open(OUT + "/presence.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("accession\t" + "\t".join(r[0] for r in ROWS) + "\n")
    for a_ in sorted(PASS):
        fh.write(a_ + "\t" + "\t".join(str(int(a_ in r[4])) for r in ROWS) + "\n")
for j_, r_ in enumerate(ROWS):
    assert sum(1 for a_ in PASS if a_ in r_[4]) == len(r_[4]), r_[0]

# ═════════ 来源 × 物种(逐基因组墙的底表) 与来源检验 ═════════
rng = np.random.default_rng(SEED)
cells = collections.defaultdict(list)
for a in PASS:
    cells[(niche_of[a], grp(a))].append(a)
with open(OUT + "/niche_cells.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("niche_group\tgroup\tn_genomes\tn_carriers\tn_class0\tn_class12\tn_class3p\tn_units\tn_unit_carriers\n")
    for nh in NICHE_ORDER:
        for g in groups:
            ac = cells.get((nh, g), [])
            if not ac:
                continue
            us = {unit_of[a] for a in ac}
            uc = {unit_of[a] for a in ac if nacq[a] > 0}
            fh.write("%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n" % (nh, g, len(ac), sum(nacq[a] > 0 for a in ac), sum(ncls[a] == 0 for a in ac),
                                                          sum(1 <= ncls[a] <= 2 for a in ac), sum(ncls[a] >= 3 for a in ac), len(us), len(uc)))

def exact_p(N_, K_, lab_):
    """两个来源组、单元数 <= 20: 枚举把两种标签分给单元的全部方式(保持两组的单元数), 返回精确置换 P(含观测本身)。统计量同上。"""
    n1 = int((lab_ == 0).sum())
    pb = K_.sum() / N_.sum()

    def T_(mask):
        Ng = np.array([N_[mask].sum(), N_[~mask].sum()])
        pg = np.array([K_[mask].sum(), K_[~mask].sum()]) / Ng
        return float((Ng * (pg - pb) ** 2).sum() / (pb * (1 - pb)))
    obs = T_(lab_ == 0)
    ge = tot = 0
    for cmb in itertools.combinations(range(len(N_)), n1):
        mask = np.zeros(len(N_), bool)
        mask[list(cmb)] = True
        ge += int(T_(mask) >= obs - 1e-12)
        tot += 1
    return ge / float(tot)


tests = []
for g in groups:
    if g in ("Other species", "unassigned"):
        continue
    ac = [a for a in PASS if grp(a) == g]
    by_n = collections.defaultdict(list)
    for a in ac:
        by_n[niche_of[a]].append(a)
    elig = [n for n in NICHE_ORDER if n != "Unknown" and len(by_n.get(n, [])) >= MIN_N and len({(meta[a]["bioproject"]) for a in by_n[n]}) >= MIN_UNITS]
    if len(elig) < 2:
        continue
    # 采样单元 = (BioProject, 来源组), 物种内
    units = collections.defaultdict(lambda: [0, 0])
    for n in elig:
        for a in by_n[n]:
            u = (meta[a]["bioproject"], n)
            units[u][0] += 1
            units[u][1] += int(nacq[a] > 0)
    ukeys = sorted(units)
    N_u = np.array([units[u][0] for u in ukeys], float)
    K_u = np.array([units[u][1] for u in ukeys], float)
    lab = np.array([elig.index(u[1]) for u in ukeys])
    pbar = K_u.sum() / N_u.sum()

    def stat(lab_):
        Ng = np.array([N_u[lab_ == i].sum() for i in range(len(elig))])
        Kg = np.array([K_u[lab_ == i].sum() for i in range(len(elig))])
        pg = Kg / Ng
        return float((Ng * (pg - pbar) ** 2).sum() / (pbar * (1 - pbar)))

    t_obs = stat(lab)
    tp = np.array([stat(rng.permutation(lab)) for _ in range(NPERM)])
    pval = (1 + int((tp >= t_obs - 1e-12).sum())) / (NPERM + 1)
    ex = {}
    if len(elig) == 2 and len(ukeys) <= 20:                # 两个来源组、单元不多: 精确枚举核对蒙特卡洛, 并做『去掉第一组里基因组最多的 BioProject』的敏感性(该项目在两组里的基因组都去掉)
        ex["p_exact"] = exact_p(N_u, K_u, lab)
        bp_n = collections.Counter(meta[a]["bioproject"] for a in by_n[elig[0]])
        drop_bp, drop_n = sorted(bp_n.items(), key=lambda kv: (-kv[1], kv[0]))[0]
        kp = np.array([i for i, u in enumerate(ukeys) if u[0] != drop_bp])
        assert len({int(x) for x in lab[kp]}) == 2, "去掉最大项目后某个来源组没有单元了"
        ex.update(drop_bp=drop_bp, drop_bp_n=int(drop_n), p_exact_drop=exact_p(N_u[kp], K_u[kp], lab[kp]))
    tests.append(dict(group=g, groups=elig, n_units=len(ukeys), t_obs=t_obs, p=pval, pbar=pbar, ex=ex))
    for i, n in enumerate(elig):
        sel = np.where(lab == i)[0]
        bs = np.empty(NBOOT)
        for b in range(NBOOT):
            ii = sel[rng.integers(0, len(sel), len(sel))]
            bs[b] = K_u[ii].sum() / N_u[ii].sum()
        lo, hi = np.percentile(bs, [2.5, 97.5])
        tests[-1].setdefault("rows", []).append(dict(niche=n, n_genomes=int(N_u[sel].sum()), n_units=len(sel), n_carriers=int(K_u[sel].sum()),
                                                      unit_carriers=int((K_u[sel] > 0).sum()), est=float(K_u[sel].sum() / N_u[sel].sum()), lo=float(lo), hi=float(hi)))
with open(OUT + "/niche_tests.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("group\tniche_group\tn_genomes\tn_units\tn_carriers\tunits_with_carrier\tcarriage\tlo\thi\tT_obs\tP_perm\tP_bonferroni\tn_tests\n")
    for t in tests:
        for r in t["rows"]:
            fh.write("%s\t%s\t%d\t%d\t%d\t%d\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%d\n" % (t["group"], r["niche"], r["n_genomes"], r["n_units"], r["n_carriers"], r["unit_carriers"],
                                                                                         r["est"], r["lo"], r["hi"], t["t_obs"], t["p"], min(1.0, t["p"] * len(tests)), len(tests)))

# ═════════ 优先决定子 与 BioProject 集中度 ═════════
PRI = [("blaNDM-1", anyof("blaNDM-1")), ("mcr-4/-4.3", anyof("mcr-4", "mcr-4.3")), ("tet(X4/X5)", anyof("tet(X4)", "tet(X5)")),
       ("blaPER/VEB/CTX-M", prefix("blaPER", "blaVEB", "blaCTX-M")), ("armA", anyof("armA")), ("blaVIM-2", anyof("blaVIM-2"))]
with open(OUT + "/priority.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("determinant\tn_genomes\tn_units\tn_species\tn_species_groups\tn_niche_groups\tn_bioprojects\ttop_bioproject_share\n")
    for name, cs in PRI:
        bp = collections.Counter(meta[a]["bioproject"] for a in cs)
        fh.write("%s\t%d\t%d\t%d\t%d\t%d\t%d\t%.4f\n" % (name, len(cs), len({unit_of[a] for a in cs}), len({meta[a]["ani_species"] for a in cs}), len({grp(a) for a in cs}),
                                                      len({niche_of[a] for a in cs}), len(bp), (max(bp.values()) / len(cs)) if cs else 0.0))
bp_all = collections.Counter(meta[a]["bioproject"] for a in PASS)
bp_car = collections.Counter(meta[a]["bioproject"] for a in carriers)
tot = sum(bp_car.values())
ranked = sorted(bp_car.items(), key=lambda kv: (-kv[1], kv[0]))
cum, top_share = 0, []
for i, (k, v) in enumerate(ranked[:20]):
    cum += v
    top_share.append(round(cum / tot, 4))
conc = dict(n_bioprojects=len(bp_all), n_bioprojects_with_carrier=len(bp_car), n_carriers=tot, top10_share=top_share[9], top5_share=top_share[4], top1_share=top_share[0],
            top_bioprojects=[[k, v, bp_all[k]] for k, v in ranked[:10]], n_units=len({unit_of[a] for a in PASS}), n_units_with_carrier=len({unit_of[a] for a in carriers}),
            n_bioprojects_carrier_all_genomes=sum(1 for k in bp_car if bp_car[k] == bp_all[k]))
json.dump(conc, open(OUT + "/concentration.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
# v17: 逐 BioProject 的基因组数与携带者数(F2 c 取携带者 >= 6 的项目: 第 10 名与第 11 名之间 6 → 4, 切口不落在并列上; 取舍在出图脚本里断言)
#      携带者按物种组拆开(堆叠条的颜色)。携带者 = 至少一个获得性决定子的 PASS 基因组(与上面 bp_car 同一集合)。
rank_of = {k: i + 1 for i, (k, v) in enumerate(ranked)}
car_set = set(carriers)
with open(OUT + "/project_carriers.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("bioproject\tn_genomes\tn_carriers\trank_by_carriers\tcum_carriers\tcum_genomes\n")
    cc_, cg_ = 0, 0
    for k, v in ranked:
        cc_ += v
        cg_ += bp_all[k]
        fh.write("%s\t%d\t%d\t%d\t%d\t%d\n" % (k, bp_all[k], v, rank_of[k], cc_, cg_))
with open(OUT + "/project_group_carriers.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("bioproject\tgroup\tn_carriers\tn_noncarriers\n")
    pg = collections.defaultdict(lambda: [0, 0])
    for a in PASS:
        pg[(meta[a]["bioproject"], grp(a))][0 if a in car_set else 1] += 1
    for (k, g_), (nc_, nn_) in sorted(pg.items()):
        if k in bp_car:
            fh.write("%s\t%s\t%d\t%d\n" % (k, g_, nc_, nn_))

stats = dict(n_pass=len(PASS), n_carriers=len(carriers), n_mdr3=sum(ncls[a] >= 3 for a in PASS), bins=dict(collections.Counter(BIN(ncls[a]) for a in PASS)),
             groups=groups, group_sizes={g: gsize[g] for g in groups}, niche_order=NICHE_ORDER, niche_sizes=dict(collections.Counter(niche_of.values())),
             n_override_genomes=n_override, n_override_values=len(OVERRIDE), n_rows=len(ROWS), min_row_genomes=MIN_ROW_GENOMES, n_acquired_symbols=len(acq_has), n_rows_excluded_ge20=sum(1 for d_ in exc if by_count[d_] >= 20), seed=SEED, nperm=NPERM, nboot=NBOOT, min_n=MIN_N, min_units=MIN_UNITS,
             tests=[dict(group=t["group"], groups=t["groups"], n_units=t["n_units"], T=round(t["t_obs"], 4), P=t["p"], P_bonf=min(1.0, t["p"] * len(tests)), **t["ex"]) for t in tests],
             n_tests=len(tests))
json.dump(stats, open(OUT + "/stats.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(json.dumps(stats, ensure_ascii=False, indent=1)[:2600])
for t in tests:
    print("TEST", t["group"], "T=%.3f P=%.4f" % (t["t_obs"], t["p"]))
    for r in t["rows"]:
        print("    %-26s n=%3d units=%2d carr=%3d unitcarr=%2d est=%.3f [%.3f, %.3f]" % (r["niche"], r["n_genomes"], r["n_units"], r["n_carriers"], r["unit_carriers"], r["est"], r["lo"], r["hi"]))
print(json.dumps(conc, ensure_ascii=False))
