#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT  : 03_results/cog/cog12k.emapper.annotations(eggNOG-mapper 2.1.13, diamond --sensitive --iterate, tax_scope=bacteria)· inputs.faa · background_sample.tsv
         v10 evidence/mobile/{all99/regions.tsv, all99/genes.tsv, native_gc_prfc_99.tsv, native_gc_summary.tsv, analysis_summary.json}
OUTPUT : 03_results/f4/{atlas_rows, atlas_cog, group_cog, enrichment, effects_length, effects_gc}.tsv · F4_stats.json

F4 = 可动系统相关区域的目录与构成。这里把审计(F6-02)与 v10(R06/R07 被拒的 Cury Fig 5/6)都指出的缺口补上:
  原来区域内「功能类别」靠 10 条产物关键词, 56.7% 落在未知/其它, 且被拿去做过一个后来撤回的结论;
  现在改用**标准注释**(eggNOG COG 类别), 并给每组配**同宿主、同复制子类型的背景基因集**。
COG 归组(多字母类别按优先级取一个, 并写进图注): X 移动组 > L 复制/重组/修复 > K 转录 > U 分泌 > V 防御 > 代谢(C E F G H I P Q) > 其它已知 > 未知(S、无类别、无命中)。
⚠️ 区域 CDS 与背景 CDS 用**同一次**注释(同库同参数); 背景 = 每个(宿主, 复制子类型)随机 100 个不在任何区域内的 CDS(种子固定)。
⚠️ 区域是围绕「接合/动员系统 + 附近整合酶」画的操作性区间, 不是实验证实的元件边界; 背景含该宿主别处的其它可动成分, 因此对比是保守的。
"""
import collections, csv, json, os, sys
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
W = G + "/v12_pipeline/03_results"
V = G + "/GigaScience_revision_v10_20260930/evidence/mobile"
OUT = W + "/f4"
os.makedirs(OUT, exist_ok=True)
SEED, NPERM, NBOOT = 20261001, 4999, 2999


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ── 注释 ──
rows = [l.rstrip("\n").split("\t") for l in open(W + "/cog/cog12k.emapper.annotations") if not l.startswith("##")]
hdr, data = rows[0], rows[1:]
hdr[0] = hdr[0].lstrip("#")
ci = hdr.index("COG_category")
ann = {r[0]: r[ci] for r in data}
GROUPS = ["Mobilome", "Replication/repair", "Transcription", "Secretion", "Defence", "Metabolism", "Other known", "Unknown"]
METAB, OTHERK = set("CEFGHIPQ"), set("DJMNOTWZABY")


def cog_group(letters):
    if letters in (None, "", "-"):
        return "Unknown"
    L = set(letters)
    for key, g in (("X", "Mobilome"), ("L", "Replication/repair"), ("K", "Transcription"), ("U", "Secretion"), ("V", "Defence")):
        if key in L:
            return g
    if L & METAB:
        return "Metabolism"
    if L & OTHERK:
        return "Other known"
    return "Unknown"           # S 或其它未归类


regs = tsv(V + "/all99/regions.tsv")
genes = tsv(V + "/all99/genes.tsv")
assert len(regs) == 99 and len(genes) == 5120
elem_of = {g["protein_id"]: g["element"] for g in genes}
reg_cds = collections.defaultdict(list)           # element -> [group]
for g in genes:
    reg_cds[g["element"]].append(cog_group(ann.get("R|" + g["protein_id"])))
assert sum(len(v) for v in reg_cds.values()) == 5120
n_ann_reg = sum(1 for g in genes if ("R|" + g["protein_id"]) in ann)

bgs = tsv(W + "/cog/background_sample.tsv")
bg_cds = []                                       # (accession, compartment, project, group)
proj_of = {r["accession"]: r["project"] for r in regs}
for b in bgs:
    q = "B|%s|%s|%s" % (b["accession"], b["compartment"], b["locus"])
    bg_cds.append((b["accession"], b["compartment"], proj_of[b["accession"]], cog_group(ann.get(q))))
assert len(bg_cds) == 7283
n_ann_bg = sum(1 for b in bgs if ("B|%s|%s|%s" % (b["accession"], b["compartment"], b["locus"])) in ann)

# ── 图谱行 ──
gc = {r["element"]: r for r in tsv(V + "/native_gc_prfc_99.tsv")}
SYS_ORDER = ["T4SS_typeF", "MOB", "T4SS_typeT", "dCONJ_typeT", "T4SS_typeG"]
atl = sorted(regs, key=lambda r: (SYS_ORDER.index(r["model"]), -int(r["bound_bp"])))
with open(OUT + "/atlas_rows.tsv", "w") as fh:
    fh.write("row\telement\tmodel\tlocation\tspecies\tproject\tbound_bp\tn_cds\tgc_delta_pp\tgc_flag\n")
    for i, r in enumerate(atl):
        g = gc[r["element"]]
        lo, hi, x = float(g["null_low_gc"]), float(g["null_high_gc"]), float(g["gc_region"])
        flag = "below" if x < lo else ("above" if x > hi else "within")
        fh.write("%d\t%s\t%s\t%s\t%s\t%s\t%s\t%d\t%.5f\t%s\n" % (i, r["element"], r["model"], r["location"], r["species"], r["project"], r["bound_bp"], len(reg_cds[r["element"]]), float(g["gc_delta_pp"]), flag))
with open(OUT + "/atlas_cog.tsv", "w") as fh:
    fh.write("row\telement\t" + "\t".join(GROUPS) + "\n")
    for i, r in enumerate(atl):
        c = collections.Counter(reg_cds[r["element"]])
        n = len(reg_cds[r["element"]])
        fh.write("%d\t%s\t%s\n" % (i, r["element"], "\t".join("%.5f" % (c.get(g, 0) / float(n)) for g in GROUPS)))

# ── 组级构成 + 背景 ──
def pool(keys):
    c = collections.Counter()
    n = 0
    for r in regs:
        if keys(r):
            c.update(reg_cds[r["element"]])
            n += len(reg_cds[r["element"]])
    return c, n


BARS = [("T4SS-F · Chr", lambda r: r["model"] == "T4SS_typeF" and r["location"] == "chromosome"),
        ("T4SS-F · Pl", lambda r: r["model"] == "T4SS_typeF" and r["location"] == "plasmid"),
        ("MOB only · Chr", lambda r: r["model"] == "MOB" and r["location"] == "chromosome"),
        ("T4SS-T", lambda r: r["model"] == "T4SS_typeT"),
        ("dCONJ-T + T4SS-G", lambda r: r["model"] in ("dCONJ_typeT", "T4SS_typeG"))]
comp = []
for lab, f in BARS:
    c, n = pool(f)
    nreg = sum(1 for r in regs if f(r))
    comp.append((lab, "region", nreg, n, c))
for compt, lab in (("chromosome", "Background · Chr"), ("plasmid", "Background · Pl")):
    c = collections.Counter(b[3] for b in bg_cds if b[1] == compt)
    comp.append((lab, "background", len({b[0] for b in bg_cds if b[1] == compt}), sum(c.values()), c))
with open(OUT + "/group_cog.tsv", "w") as fh:
    fh.write("bar\tkind\tn_units\tn_cds\t" + "\t".join(GROUPS) + "\n")
    for lab, kind, nu, n, c in comp:
        fh.write("%s\t%s\t%d\t%d\t%s\n" % (lab, kind, nu, n, "\t".join("%.5f" % (c.get(g, 0) / float(n)) for g in GROUPS)))

# ── 富集: 区域组 vs 同宿主同复制子背景(宿主项目自举 + 区域/背景标签置换) ──
rng = np.random.default_rng(SEED)
TESTS = [("T4SS-F · Chr", lambda r: r["model"] == "T4SS_typeF" and r["location"] == "chromosome", "chromosome"),
         ("T4SS-F · Pl", lambda r: r["model"] == "T4SS_typeF" and r["location"] == "plasmid", "plasmid"),
         ("MOB only · Chr", lambda r: r["model"] == "MOB" and r["location"] == "chromosome", "chromosome")]
enr = []
for lab, f, compt in TESTS:
    rs = [r for r in regs if f(r)]
    hosts = sorted({r["accession"] for r in rs})
    gidx = {g: i for i, g in enumerate(GROUPS)}
    # 逐宿主: 区域 CDS 与背景 CDS 的类别计数
    RC = {h: np.zeros(len(GROUPS)) for h in hosts}
    BC = {h: np.zeros(len(GROUPS)) for h in hosts}
    for r in rs:
        for g in reg_cds[r["element"]]:
            RC[r["accession"]][gidx[g]] += 1
    for a, cp, pj, g in bg_cds:
        if cp == compt and a in BC:
            BC[a][gidx[g]] += 1
    hp = {h: proj_of[h] for h in hosts}
    P = sorted(set(hp.values()))
    byp = {p: [h for h in hosts if hp[h] == p] for p in P}
    R0 = sum(RC.values()); B0 = sum(BC.values())
    obs = R0 / R0.sum() - B0 / B0.sum()
    boots = np.empty((NBOOT, len(GROUPS)))
    for b in range(NBOOT):
        ps = rng.choice(P, len(P), replace=True)
        hh = [h for p in ps for h in byp[p]]
        Rb = sum(RC[h] for h in hh); Bb = sum(BC[h] for h in hh)
        boots[b] = Rb / Rb.sum() - Bb / Bb.sum()
    lo, hi = np.percentile(boots, [2.5, 97.5], axis=0)
    # 置换: 每个宿主内把区域/背景标签打乱(保持各自个数)
    pools = {}
    for h in hosts:
        lab_r = [gidx[g] for r in rs if r["accession"] == h for g in reg_cds[r["element"]]]
        lab_b = [gidx[g] for a, cp, pj, g in bg_cds if cp == compt and a == h]
        pools[h] = (np.array(lab_r + lab_b), len(lab_r))
    ext = np.zeros(len(GROUPS))
    for _ in range(NPERM):
        Rp = np.zeros(len(GROUPS)); Bp = np.zeros(len(GROUPS))
        for h, (arr, nr) in pools.items():
            perm = rng.permutation(arr)
            Rp += np.bincount(perm[:nr], minlength=len(GROUPS))
            Bp += np.bincount(perm[nr:], minlength=len(GROUPS))
        d = Rp / Rp.sum() - Bp / Bp.sum()
        ext += (np.abs(d) >= np.abs(obs) - 1e-12)
    pv = (ext + 1) / (NPERM + 1.0)
    for i, g in enumerate(GROUPS):
        enr.append((lab, g, len(rs), len(hosts), len(P), float(R0[i] / R0.sum()), float(B0[i] / B0.sum()), float(obs[i]), float(lo[i]), float(hi[i]), float(pv[i])))
# BH 校正(跨全部检验)
ps = np.array([e[-1] for e in enr])
order = np.argsort(ps)
q = np.empty(len(ps))
prev = 1.0
for rank, idx in reversed(list(enumerate(order, 1))):
    prev = min(prev, ps[idx] * len(ps) / rank)
    q[idx] = prev
with open(OUT + "/enrichment.tsv", "w") as fh:
    fh.write("bar\tcategory\tn_regions\tn_hosts\tn_projects\tregion_frac\tbackground_frac\tdiff\tdiff_lo\tdiff_hi\tperm_p\tq_BH\n")
    for e, qq in zip(enr, q):
        fh.write("%s\t%s\t%d\t%d\t%d\t%.5f\t%.5f\t%.5f\t%.5f\t%.5f\t%.5f\t%.5f\n" % (*e, qq))

# ── 效应量(沿用 v10 的值: 长度比 3 个框 + GC 分层) ──
ms = json.load(open(V + "/analysis_summary.json"))
arch = {a["model"]: a for a in ms["architecture"]}
with open(OUT + "/effects_length.tsv", "w") as fh:
    fh.write("frame\tn_regions\tn_projects\tratio\tlo\thi\n")
    for k, lab in (("All_bounded_unadjusted", "All regions"), ("T4SS_F_and_T_adjust_model", "T4SS-F/T, system-adjusted"), ("T4SS_F_shared_species_adjust_species", "T4SS-F, species-adjusted")):
        a = arch[k]
        fh.write("%s\t%d\t%d\t%.6f\t%.6f\t%.6f\n" % (lab, a["n_regions"], a["n_projects"], a["plasmid_to_chromosome_length_ratio"], a["ci_low"], a["ci_high"]))
gcs = tsv(V + "/native_gc_summary.tsv")
keep = [("chromosome", "All", "Chr · all"), ("chromosome", "MOB", "Chr · MOB"), ("chromosome", "T4SS_typeF", "Chr · T4SS-F"), ("plasmid", "All", "Pl · all"), ("plasmid", "T4SS_typeF", "Pl · T4SS-F"), ("plasmid", "T4SS_typeT", "Pl · T4SS-T")]
d = {(r["location"], r["model"]): r for r in gcs}
with open(OUT + "/effects_gc.tsv", "w") as fh:
    fh.write("stratum\tn_regions\tn_projects\tmean_delta_pp\tlo\thi\n")
    for loc, mdl, lab in keep:
        r = d[(loc, mdl)]
        assert int(r["n_projects"]) >= 5, "区间用 >=5 个项目的层(v10 的规则), %s 只有 %s" % (lab, r["n_projects"])
        fh.write("%s\t%s\t%s\t%s\t%s\t%s\n" % (lab, r["n_regions"], r["n_projects"], r["project_balanced_mean_delta_pp"], r["boot_lo"], r["boot_hi"]))

stats = dict(n_regions=99, n_cds=5120, n_cds_annotated_region=n_ann_reg, frac_annotated_region=n_ann_reg / 5120.0, n_background=7283, n_background_annotated=n_ann_bg,
             frac_annotated_background=n_ann_bg / 7283.0, groups=GROUPS, seed=SEED, nperm=NPERM, nboot=NBOOT,
             flags=dict(collections.Counter(l.split("\t")[9].strip() for l in open(OUT + "/atlas_rows.tsv").read().strip().split("\n")[1:])),
             sig_q05=[(e[0], e[1], round(e[7], 4)) for e, qq in zip(enr, q) if qq < 0.05])
json.dump(stats, open(OUT + "/F4_stats.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps({k: v for k, v in stats.items() if k != "sig_q05"}, ensure_ascii=False))
print("q<0.05 的 (组, 类别, 差):", stats["sig_q05"])
