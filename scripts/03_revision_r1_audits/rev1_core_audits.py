#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part 1 Core Revision Audits for BMC Microbiology Major Revision (Shewanella 1,431 genomes).
Strictly read-only on ${SHEWANELLA_DATA_DIR:-./data}; writes only to antigravity_projects/shewanella_global/02_analysis/.
"""
import collections, csv, json, math, os, re, sys
import numpy as np
from scipy import stats
from ete3 import Tree

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = "${SHEWANELLA_R1_DIR:-./r1_work}/02_analysis/rev1"
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, V + "/05_scripts")
import ctxlib

def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

def clean_tip(n):
    for suf in (".fna.gz", ".fna", ".gz"):
        if n.endswith(suf):
            n = n[:-len(suf)]
    return n[3:] if n.startswith("u__") else n

# Load core datasets
qc_all = tsv(G + "/backbone/cohort_qc.tsv")
qc = {r["accession"]: r for r in qc_all}
pass_accs = {r["accession"] for r in qc_all if r["qc_status"] == "PASS"}
comp_accs = {l.strip() for l in open(G + "/ice/complete.txt") if l.strip()}
draft_pass = pass_accs - comp_accs
assert len(pass_accs) == 1319 and len(comp_accs) == 192 and len(draft_pass) == 1127

genomes_f1r = {r["accession"]: r for r in tsv(V + "/03_results/f1r/genomes.tsv")}
pres_rows = tsv(V + "/03_results/f1r/presence.tsv")
pres = {r["accession"]: r for r in pres_rows}
traits = [k for k in pres_rows[0].keys() if k != "accession"]
rowinfo = {r["key"]: r for r in tsv(V + "/03_results/f1r/bubble_rows.tsv")}
arg_ctx = tsv(V + "/03_results/f4ctx/arg_context.tsv")
amr_all = tsv(G + "/amr/amrfinder_all.tsv")
oxa_car = {r["accession"]: r for r in tsv(G + "/amr/oxa_carriage.tsv")}
isl_nodes = tsv(V + "/03_results/f4net/isl_nodes.tsv")
arg_vec = tsv(V + "/03_results/f4net/arg_vectors.tsv")
sig_ctx = tsv(V + "/03_results/f3ctx/signature_context.tsv")
locus_sv = tsv(V + "/03_results/f3locus/sv/sv_windows.tsv")
pan_arg = tsv(V + "/03_results/f3pan/arg_pan.tsv")

summary = {}

# ============================================================================
# 1. R1-Major 1 & R3-Minor 1: Intrinsic vs Acquired Classification Validation
# ============================================================================
print("--- [1] R1-Major 1 & R3-Minor 1: Intrinsic vs Acquired ---")
# A. Multi-criterion profile in 192 complete genomes (arg_context.tsv + signature + pangenome)
sig_map = {(r["accession"], r["contig"], int(r["start"]), int(r["stop"])): float(r["pctile"]) for r in sig_ctx}
pan_map = {(r["accession"], r["contig"], int(r["start"]), int(r["stop"])): r for r in pan_arg}

# Classify each intrinsic class D gene in arg_context into OXA-55/48/548/900 using species / symbol / classD tree
# Check amr_all for exact symbol & subclass
oxa_lin_file = V + "/03_results/f3/classd_proteins.tsv"
if not os.path.exists(oxa_lin_file):
    # find classD lineage table
    for root_d, _, fns in os.walk(V + "/03_results/f3"):
        for fn in fns:
            if fn.endswith(".tsv"):
                pass

# Check qnrA flanking synteny across complete genomes with Bakta GFF3!
qnrA_rows = [r for r in arg_ctx if r["group"] == "qnrA"]
qnrA_flanks_up = collections.Counter()
qnrA_flanks_dn = collections.Counter()
qnrA_flanks_both = collections.Counter()
qnrA_species = collections.Counter(r["species"] for r in qnrA_rows)
qnrA_locs = collections.Counter(r["location"] for r in qnrA_rows)

# Also check OXA-900-like (S. putrefaciens intrinsic class D in complete genomes)
oxa900_rows = [r for r in arg_ctx if r["group"] == "class D (intrinsic lineage)" and r["species"] == "Shewanella putrefaciens"]
oxa900_flanks_both = collections.Counter()

def get_flanking_genes(acc, ctg, st, en):
    gff_p = f"{G}/annot/{acc}/{acc}.gff3"
    if not os.path.exists(gff_p):
        return None
    reps = [l.rstrip("\n").split("\t") for l in open(f"{G}/ice/replicon/{acc}.tsv")]
    cmap = {f"contig_{i+1}": r[0] for i, r in enumerate(reps)}
    # check if gff uses contig_N or replicon name
    cds = []
    for line in open(gff_p):
        if line.startswith("#") or line.startswith(">"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS":
            continue
        c_name = cmap.get(f[0], f[0])
        if c_name != ctg:
            continue
        at = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        cds.append((int(f[3]), int(f[4]), f[6], at.get("gene", ""), at.get("product", "")))
    cds.sort()
    # find overlapping CDS
    best_i, best_ov = None, 0
    for i, (a, b, sd, gn, pr) in enumerate(cds):
        ov = min(b, en) - max(a, st) + 1
        if ov > best_ov:
            best_i, best_ov = i, ov
    if best_i is None:
        return None
    strand = cds[best_i][2]
    # orient relative to focal gene strand
    def label_at(idx):
        if 0 <= idx < len(cds):
            gn, pr = cds[idx][3], cds[idx][4]
            return gn if gn else pr[:35]
        return "EDGE"
    if strand == "+":
        up = [label_at(best_i - 2), label_at(best_i - 1)]
        dn = [label_at(best_i + 1), label_at(best_i + 2)]
    else:
        up = [label_at(best_i + 2), label_at(best_i + 1)]
        dn = [label_at(best_i - 1), label_at(best_i - 2)]
    return (tuple(up), tuple(dn))

qnrA_checked = 0
for r in qnrA_rows:
    res = get_flanking_genes(r["accession"], r["contig"], int(r["start"]), int(r["stop"]))
    if res:
        qnrA_checked += 1
        qnrA_flanks_up[res[0]] += 1
        qnrA_flanks_dn[res[1]] += 1
        qnrA_flanks_both[(res[0][1], res[1][0])] += 1

oxa900_checked = 0
for r in oxa900_rows:
    res = get_flanking_genes(r["accession"], r["contig"], int(r["start"]), int(r["stop"]))
    if res:
        oxa900_checked += 1
        oxa900_flanks_both[(res[0][1], res[1][0])] += 1

# Group profiles in 192 complete genomes
def group_profile(rows_list):
    n = len(rows_list)
    if n == 0:
        return {}
    chrom = sum(1 for r in rows_list if r["location"] == "chromosome")
    plas = sum(1 for r in rows_list if r["location"] == "plasmid")
    in_el = sum(1 for r in rows_list if r["in_element"] not in ("", "0"))
    in_prov = sum(1 for r in rows_list if r["in_provirus"] not in ("", "0"))
    in_int = sum(1 for r in rows_list if r["in_integron"] not in ("", "0"))
    dists = [int(r["dist_is"]) for r in rows_list if r["dist_is"] != ""]
    d_le1500 = sum(1 for d in dists if d <= 1500)
    d_le1000 = sum(1 for d in dists if d <= 1000)
    sigs = [sig_map[(r["accession"], r["contig"], int(r["start"]), int(r["stop"]))] for r in rows_list if (r["accession"], r["contig"], int(r["start"]), int(r["stop"])) in sig_map]
    sig95 = sum(1 for s in sigs if s >= 0.95)
    pans = [pan_map[(r["accession"], r["contig"], int(r["start"]), int(r["stop"]))] for r in rows_list if (r["accession"], r["contig"], int(r["start"]), int(r["stop"])) in pan_map]
    pers = sum(1 for p in pans if p["partition"] == "persistent")
    in_rgp = sum(1 for p in pans if p["in_rgp"] == "1")
    return dict(
        n=n, chromosome=chrom, plasmid=plas, in_ice_ime=in_el, in_provirus=in_prov, in_integron=in_int,
        n_with_is_dist=len(dists), median_dist_is_bp=float(np.median(dists)) if dists else None,
        is_le_1500bp=d_le1500, is_le_1000bp=d_le1000,
        n_with_sig=len(sigs), median_sig_pctile=round(float(np.median(sigs)), 4) if sigs else None, sig_ge_95=sig95,
        n_in_pangenome=len(pans), persistent=pers, in_rgp=in_rgp,
        species_counts=dict(collections.Counter(r["species"] for r in rows_list).most_common(8))
    )

# Also check OXA-900-like and qnrA across ALL 1,319 PASS genomes!
# Check exact species carriage of qnrA and OXA-900-like from pres
qnrA_sp_pass = collections.Counter()
qnrA_sp_tot = collections.Counter()
oxa900_sp_pass = collections.Counter()
for acc in pass_accs:
    sp = qc[acc]["ani_species"]
    qnrA_sp_tot[sp] += 1
    if int(pres[acc]["qnrA"]):
        qnrA_sp_pass[sp] += 1
    if int(pres[acc]["OXA-900"]):
        oxa900_sp_pass[sp] += 1

qnrA_by_sp = {sp: f"{qnrA_sp_pass[sp]}/{qnrA_sp_tot[sp]} ({100*qnrA_sp_pass[sp]/qnrA_sp_tot[sp]:.1f}%)" for sp in qnrA_sp_pass}
oxa900_by_sp = {sp: f"{oxa900_sp_pass[sp]}/{qnrA_sp_tot[sp]} ({100*oxa900_sp_pass[sp]/qnrA_sp_tot[sp]:.1f}%)" for sp in oxa900_sp_pass}

# Check OXA-900-like at the conserved pcp-regulator locus across all 1,431 / 1,319 genomes
locus_by_acc = {r["accession"]: r for r in locus_sv}
putref_pass = [a for a in pass_accs if qc[a]["ani_species"] == "Shewanella putrefaciens"]
putref_locus = collections.Counter(locus_by_acc[a]["allele"] if a in locus_by_acc else "no_anchors" for a in putref_pass)

# Check ALL acquired-type class D hits across 1,319 PASS genomes!
# In amr_all, find all blaOXA* hits in PASS genomes that are NOT in the intrinsic lineages
# Use classD protein/gene list or check symbols like blaOXA-1, blaOXA-2, blaOXA-9, blaOXA-10, blaOXA-101, generic blaOXA
# Let's load exact f3/classd mapping if available
f3_files = os.listdir(V + "/03_results/f3")
print("f3 files:", f3_files)
# Inspect amr_all for blaOXA in PASS genomes
oxa_syms_pass = collections.Counter()
for r in amr_all:
    if r["Name"] in pass_accs and r["Type"] == "AMR" and "OXA" in r["Element symbol"]:
        oxa_syms_pass[r["Element symbol"]] += 1

# Check f3/proteins.tsv or similar to get exact acquired-type class D accessions across all 1,319 PASS genomes
acq_classd_accs_pass = set()
acq_classd_rows_pass = []
for fn in f3_files:
    if "hit" in fn or "seq" in fn or "prot" in fn or "oxa" in fn:
        p_ = os.path.join(V + "/03_results/f3", fn)
        if fn.endswith(".tsv"):
            rs = tsv(p_)
            print("  f3 tsv:", fn, "n=", len(rs), "cols=", list(rs[0].keys()) if rs else [])
            if rs and any("lineage" in k or "group" in k or "clade" in k for k in rs[0].keys()):
                for r in rs:
                    vals = " ".join(r.values()).lower()
                    if "acquir" in vals:
                        acc_ = r.get("accession") or r.get("Name") or ""
                        if acc_ in pass_accs:
                            acq_classd_accs_pass.add(acc_)
                        acq_classd_rows_pass.append(r)

# Compute exact sensitivity of including acquired-type class D (blaOXA-1/-2/-9/-10 + acquired generic blaOXA) in acquired counts!
# First get explicit acquired OXA symbols from amr_all (non-intrinsic)
# In prep_resistome_landscape.py: intrinsic = oxa48_like, oxa55_family, blaOXA (generic), qnrA* -> Wait! What about blaOXA-548 and blaOXA-1/2/9/10?
# Let's check directly in f1r/presence.tsv & genomes.tsv whether blaOXA-1/-2/-9/-10 were ALREADY in genomes.tsv n_acquired or excluded!
rz_all = tsv(G + "/fig/data_resistome.tsv")
intr_f1r = set()
for r in oxa_car.values():
    for c in ("oxa48_like", "oxa55_family"):
        if r[c]:
            intr_f1r.add(r[c])
intr_f1r = {x for x in intr_f1r if x != "blaOXA(家族级)"} | {"blaOXA"}
intr_f1r |= {g for g in {r["symbol"] for r in rz_all if r["type"] == "AMR"} if g.startswith("qnrA")}
# Check which blaOXA symbols were NOT in intr_f1r
non_intr_oxa_in_rz = collections.Counter(r["symbol"] for r in rz_all if r["type"] == "AMR" and "OXA" in r["symbol"] and r["symbol"] not in intr_f1r and r["accession"] in pass_accs)
generic_oxa_in_rz = [r for r in rz_all if r["type"] == "AMR" and r["symbol"] == "blaOXA" and r["accession"] in pass_accs]
print("non_intr_oxa_in_rz (PASS):", non_intr_oxa_in_rz)
print("generic blaOXA in PASS:", len(generic_oxa_in_rz))

# Check which PASS genomes have acquired-type class D proteins (from f3 table or exact 7 in complete + all in PASS)
# Check how many PASS genomes with acquired-type OXA already have >=1 other acquired ARG
cur_acq_carriers = {a for a in pass_accs if int(genomes_f1r[a]["n_acquired"]) > 0}
cur_acq_units = {(qc[a]["bioproject"], qc[a]["ani_species"]) for a in cur_acq_carriers}
cur_acq_projs = {qc[a]["bioproject"] for a in cur_acq_carriers}

# Sensitivity if we add the 7 complete-subset acquired-type class D CDS to the 340 other AMR CDS -> 347 CDS
acq7_rows = [r for r in arg_ctx if r["group"] == "class D (acquired-type)"]
# Check if each of the 7 lies within 10kb of an existing island or forms a new island
isl_by_rep = collections.defaultdict(list)
for r in isl_nodes:
    isl_by_rep[(r["accession"], r["replicon"])].append((int(r["start"]), int(r["end"]), r["node"], r["community"]))
acq7_island_map = []
for r in acq7_rows:
    st, en = int(r["start"]), int(r["stop"])
    hits = []
    for a, b, nd, cm in isl_by_rep.get((r["accession"], r["contig"]), []):
        gap = max(0, max(a - en, st - b))
        if gap <= 10000:
            hits.append((nd, cm, gap))
    acq7_island_map.append(dict(accession=r["accession"], species=r["species"], location=r["location"], symbol=r["symbol"], in_integron=r["in_integron"], near_islands=hits))

# Check what happens if qnrA is reclassified as acquired (sensitivity test for R1-Major 1!)
qnrA_pass_accs = {a for a in pass_accs if int(pres[a]["qnrA"])}
qnrA_only_no_other_acq = qnrA_pass_accs - cur_acq_carriers
# Check Brier skill / parsimony sensitivity
summary["R1_M1_intrinsic_vs_acquired"] = dict(
    complete_192_profiles={
        "class_D_intrinsic_all": group_profile([r for r in arg_ctx if r["group"] == "class D (intrinsic lineage)"]),
        "OXA_900_like_putrefaciens": group_profile(oxa900_rows),
        "qnrA_all": group_profile(qnrA_rows),
        "class_D_acquired_type_7": group_profile(acq7_rows),
        "other_acquired_AMR_340": group_profile([r for r in arg_ctx if r["group"] == "other AMR"]),
    },
    qnrA_flanks_checked=qnrA_checked,
    qnrA_immediate_flanks_top5=qnrA_flanks_both.most_common(5),
    qnrA_up2_top5=[(list(k), v) for k, v in qnrA_flanks_up.most_common(5)],
    qnrA_dn2_top5=[(list(k), v) for k, v in qnrA_flanks_dn.most_common(5)],
    oxa900_flanks_checked=oxa900_checked,
    oxa900_immediate_flanks_top5=oxa900_flanks_both.most_common(5),
    qnrA_species_prevalence_PASS=qnrA_by_sp,
    oxa900_species_prevalence_PASS=oxa900_by_sp,
    putrefaciens_locus_occupancy_PASS=dict(putref_locus),
    non_intr_oxa_in_rz_PASS=dict(non_intr_oxa_in_rz),
    acq7_complete_island_mapping=acq7_island_map,
    current_acq_carriers_PASS=len(cur_acq_carriers),
    current_acq_units_PASS=len(cur_acq_units),
    current_acq_projects_PASS=len(cur_acq_projs),
    qnrA_carriers_PASS=len(qnrA_pass_accs),
    qnrA_only_no_other_acq=len(qnrA_only_no_other_acq),
)

# ============================================================================
# 2. R1-Major 2 & R3-Major 5: Representativeness of 192 Complete Subset
# ============================================================================
print("--- [2] R1-Major 2 & R3-Major 5: 192 Complete vs 1,127 Draft vs 1,319 PASS ---")
def subset_stats(acc_set):
    n = len(acc_set)
    sp_c = collections.Counter(qc[a]["ani_species"] for a in acc_set)
    src_c = collections.Counter(genomes_f1r[a]["niche_group"] for a in acc_set)
    bp_c = collections.Counter(qc[a]["bioproject"] for a in acc_set)
    ctry_c = collections.Counter(qc[a]["geo_loc_name"].split(":")[0].strip() if qc[a]["geo_loc_name"] else "Unknown" for a in acc_set)
    # unify HK/TW/MO -> China
    for k_ in ("Taiwan", "Hong Kong", "Macao", "Macau"):
        if k_ in ctry_c:
            ctry_c["China"] += ctry_c.pop(k_)
    n_acq_car = sum(1 for a in acc_set if int(genomes_f1r[a]["n_acquired"]) > 0)
    n_mdr = sum(1 for a in acc_set if int(genomes_f1r[a]["n_classes"]) >= 3)
    trait_rates = {t: sum(int(pres[a][t]) for a in acc_set) for t in traits}
    bp_vals = sorted(bp_c.values(), reverse=True)
    return dict(
        n=n,
        n_named_species=len([s for s in sp_c if s != "unassigned"]),
        n_unassigned=sp_c["unassigned"],
        top_species=sp_c.most_common(12),
        sources=dict(src_c),
        n_bioprojects=len(bp_c),
        singleton_bioprojects=sum(1 for v in bp_vals if v == 1),
        top1_bp_share=round(bp_vals[0]/n, 4) if bp_vals else 0,
        top5_bp_share=round(sum(bp_vals[:5])/n, 4) if bp_vals else 0,
        top10_bp_share=round(sum(bp_vals[:10])/n, 4) if bp_vals else 0,
        top_countries=ctry_c.most_common(8),
        n_any_acquired=n_acq_car,
        pct_any_acquired=round(100*n_acq_car/n, 2),
        n_mdr_3plus=n_mdr,
        pct_mdr_3plus=round(100*n_mdr/n, 2),
        trait_counts=trait_rates,
        trait_pcts={t: round(100*c/n, 2) for t, c in trait_rates.items()},
    )

st_comp = subset_stats(comp_accs)
st_draft = subset_stats(draft_pass)
st_all = subset_stats(pass_accs)

# Statistical comparisons: complete (192) vs draft (1,127)
_, p_any_acq = stats.fisher_exact([[st_comp["n_any_acquired"], 192 - st_comp["n_any_acquired"]],
                                   [st_draft["n_any_acquired"], 1127 - st_draft["n_any_acquired"]]])
_, p_mdr = stats.fisher_exact([[st_comp["n_mdr_3plus"], 192 - st_comp["n_mdr_3plus"]],
                               [st_draft["n_mdr_3plus"], 1127 - st_draft["n_mdr_3plus"]]])
# Per-trait Fisher tests (192 vs 1127)
trait_comp_vs_draft = {}
for t in traits:
    c1, c2 = st_comp["trait_counts"][t], st_draft["trait_counts"][t]
    orr, pv = stats.fisher_exact([[c1, 192 - c1], [c2, 1127 - c2]])
    trait_comp_vs_draft[t] = dict(comp_n=c1, comp_pct=round(100*c1/192, 2), draft_n=c2, draft_pct=round(100*c2/1127, 2), odds_ratio=round(orr, 3) if np.isfinite(orr) else "inf", fisher_p=round(pv, 5))

# Species distribution Fisher/chi2 for top 10 species
top10_sp = [s for s, _ in st_all["top_species"][:10]]
sp_comp_vs_draft = {}
for sp_ in top10_sp:
    c1 = sum(1 for a in comp_accs if qc[a]["ani_species"] == sp_)
    c2 = sum(1 for a in draft_pass if qc[a]["ani_species"] == sp_)
    orr, pv = stats.fisher_exact([[c1, 192 - c1], [c2, 1127 - c2]])
    sp_comp_vs_draft[sp_] = dict(comp_n=c1, comp_pct=round(100*c1/192, 2), draft_n=c2, draft_pct=round(100*c2/1127, 2), fisher_p=round(pv, 5))

# Source distribution comparison (192 vs 1127)
all_srcs = sorted(set(st_all["sources"]))
src_comp_vs_draft = {}
for sr_ in all_srcs:
    c1 = st_comp["sources"].get(sr_, 0)
    c2 = st_draft["sources"].get(sr_, 0)
    orr, pv = stats.fisher_exact([[c1, 192 - c1], [c2, 1127 - c2]])
    src_comp_vs_draft[sr_] = dict(comp_n=c1, comp_pct=round(100*c1/192, 2), draft_n=c2, draft_pct=round(100*c2/1127, 2), fisher_p=round(pv, 5))

# Check generalizability of Island Families 1 & 2 into the 1,127 draft genomes!
# Get gene repertoire of Family 1, Family 2, and Family 1+2 in the 192 subset
fam1_genes = set()
fam2_genes = set()
for r in isl_nodes:
    gs = r["genes"].split(";")
    if r["community"] == "1":
        fam1_genes.update(gs)
    elif r["community"] == "2":
        fam2_genes.update(gs)
fam12_genes = fam1_genes | fam2_genes

# In 1,127 draft genomes, examine all acquired AMR calls from amrfinder_all.tsv (using same acquired filter)
# Build exact acquired call set in draft_pass
intr_exact = set()
for r in arg_ctx:
    if r["group"] in ("class D (intrinsic lineage)", "qnrA"):
        intr_exact.add(r["symbol"])
# Better: use exact rz_all logic (intr_f1r) which matches genomes.tsv
draft_acq_calls = [r for r in rz_all if r["type"] == "AMR" and r["accession"] in draft_pass and r["symbol"] not in intr_f1r]
comp_acq_calls = [r for r in rz_all if r["type"] == "AMR" and r["accession"] in comp_accs and r["symbol"] not in intr_f1r]
draft_in_fam12 = sum(1 for r in draft_acq_calls if r["symbol"] in fam12_genes)
comp_in_fam12 = sum(1 for r in comp_acq_calls if r["symbol"] in fam12_genes)
# Also check Family 1 & 2 signature gene co-occurrence in draft carriers (from presence.tsv)
# Family 1 signature: sul1 + blaNDM-1 + ble; Family 2 signature: floR + sul2 + aph(3'')-Ib + aph(6)-Id
draft_carriers = [a for a in draft_pass if int(genomes_f1r[a]["n_acquired"]) > 0]
draft_has_f1_sig = sum(1 for a in draft_carriers if int(pres[a]["sul1"]) or (int(pres[a]["blaNDM-1"]) and int(pres[a]["ble"])))
draft_has_f2_sig = sum(1 for a in draft_carriers if any(int(pres[a][g]) for g in ("floR", "sul2", "aph(3'')-Ib", "aph(6)-Id")))
draft_has_f1_or_f2_sig = sum(1 for a in draft_carriers if any(int(pres[a][g]) for g in ("sul1", "blaNDM-1", "ble", "floR", "sul2", "aph(3'')-Ib", "aph(6)-Id")))
# Contig-level co-localization of key pairs in draft genomes (within 10 kb on same contig!)
draft_amr_by_ctg = collections.defaultdict(list)
for r in amr_all:
    if r["Name"] in draft_pass and r["Type"] == "AMR" and r["Element symbol"] not in intr_f1r:
        draft_amr_by_ctg[(r["Name"], r["Contig id"])].append((int(r["Start"]), int(r["Stop"]), r["Element symbol"]))
pair_checks = [("blaNDM-1", "ble"), ("aph(3'')-Ib", "aph(6)-Id"), ("sul2", "floR"), ("sul2", "aph(3'')-Ib"), ("sul1", "aadA2")]
draft_coloc = {}
for g1, g2 in pair_checks:
    both_g = [a for a in draft_pass if int(pres[a].get(g1, 0)) and int(pres[a].get(g2, 0))]
    same_ctg_10k = 0
    for a in both_g:
        found = False
        for (acc_, ctg_), lst in draft_amr_by_ctg.items():
            if acc_ != a:
                continue
            p1 = [(s, e) for s, e, sym in lst if sym == g1]
            p2 = [(s, e) for s, e, sym in lst if sym == g2]
            for s1, e1 in p1:
                for s2, e2 in p2:
                    if max(0, max(s1 - e2, s2 - e1)) <= 10000:
                        found = True
                        break
            if found:
                break
        if found:
            same_ctg_10k += 1
    draft_coloc[f"{g1}+{g2}"] = dict(draft_genomes_with_both=len(both_g), same_contig_le10kb=same_ctg_10k, pct=round(100*same_ctg_10k/len(both_g), 1) if both_g else 0)

# Rank correlation of acquired trait prevalences between 192 complete and 1,127 draft
acq_traits = [t for t in traits if rowinfo[t]["kind"] == "acquired"]
rho_acq_prev, p_rho_acq = stats.spearmanr([st_comp["trait_pcts"][t] for t in acq_traits], [st_draft["trait_pcts"][t] for t in acq_traits])

summary["R1_M2_R3_M5_subset_representativeness"] = dict(
    complete_192=st_comp,
    draft_1127=st_draft,
    pass_1319=st_all,
    fisher_p_any_acquired=round(p_any_acq, 5),
    fisher_p_mdr_3plus=round(p_mdr, 5),
    spearman_rho_23_acquired_prevalences=round(float(rho_acq_prev), 4),
    spearman_p_23_acquired_prevalences=round(float(p_rho_acq), 6),
    species_comparison_top10=sp_comp_vs_draft,
    source_comparison=src_comp_vs_draft,
    trait_comparison_28=trait_comp_vs_draft,
    draft_generalizability=dict(
        fam12_unique_gene_symbols=len(fam12_genes),
        draft_total_acq_calls=len(draft_acq_calls),
        draft_calls_in_fam12_repertoire=draft_in_fam12,
        draft_pct_calls_in_fam12_repertoire=round(100*draft_in_fam12/len(draft_acq_calls), 2),
        comp_total_acq_calls=len(comp_acq_calls),
        comp_calls_in_fam12_repertoire=comp_in_fam12,
        comp_pct_calls_in_fam12_repertoire=round(100*comp_in_fam12/len(comp_acq_calls), 2),
        draft_carriers_total=len(draft_carriers),
        draft_carriers_with_f1_or_f2_sig=draft_has_f1_or_f2_sig,
        draft_carriers_pct_with_f1_or_f2_sig=round(100*draft_has_f1_or_f2_sig/len(draft_carriers), 2),
        draft_pair_colocalization_le10kb=draft_coloc,
    )
)

# ============================================================================
# 3. R1-Major 5 & R3-Minor 6: blaNDM-1 LOBO Sensitivity + Intact vs Truncated
# ============================================================================
print("--- [3] R1-Major 5 & R3-Minor 6: blaNDM-1 LOBO & Truncation ---")
ndm_sv = tsv(V + "/03_results/f_ndm1/sv/sv_windows.tsv")
ndm_pls = {r["wid"]: r for r in tsv(V + "/03_results/f_ndm1/win_plsdb.tsv")}
lin_rows = tsv(V + "/03_results/f_lineage/lineages.tsv") if os.path.exists(V + "/03_results/f_lineage/lineages.tsv") else []
if not lin_rows:
    for fn in os.listdir(V + "/03_results/f_lineage"):
        if fn.endswith(".tsv"):
            print("  f_lineage file:", fn)
lin_file = None
for fn in ("members.tsv", "genome_lineages.tsv", "clusters.tsv", "ani_clusters.tsv", "ndm1_lineages.tsv"):
    if os.path.exists(V + "/03_results/f_lineage/" + fn):
        lin_file = V + "/03_results/f_lineage/" + fn
        break
if lin_file is None:
    for fn in sorted(os.listdir(V + "/03_results/f_lineage")):
        if fn.endswith(".tsv"):
            rs_ = tsv(V + "/03_results/f_lineage/" + fn)
            if rs_ and "accession" in rs_[0] and any("lin" in k or "cluster" in k for k in rs_[0]):
                lin_file = V + "/03_results/f_lineage/" + fn
                break
lin_map = {}
if lin_file:
    rs_ = tsv(lin_file)
    lcol = [k for k in rs_[0] if "lin" in k or "cluster" in k][0]
    for r in rs_:
        lin_map[r["accession"]] = r[lcol]
print("lineage map loaded:", len(lin_map), "from", lin_file)

# Separate blaNDM-1 (84) vs all blaNDM (86)
ndm1_84_accs = {a for a in pass_accs if int(pres[a]["blaNDM-1"])}
assert len(ndm1_84_accs) == 84
ndm1_rows = [r for r in ndm_sv if r["accession"] in ndm1_84_accs]
assert len(ndm1_rows) == 84

# LOBO across all 19 BioProjects carrying blaNDM-1
bp_ndm1 = collections.Counter(r["project"] for r in ndm1_rows)
lobo_rows = []
for bp_drop, cnt in bp_ndm1.most_common():
    rem = [r for r in ndm1_rows if r["project"] != bp_drop]
    rem_units = {(r["project"], r["species"]) for r in rem}
    rem_lins = {lin_map.get(r["accession"], r["accession"]) for r in rem}
    rem_sp = {r["species"] for r in rem}
    rem_svs = collections.Counter(r["sv"] for r in rem)
    rem_bps = {r["project"] for r in rem}
    rem_max_bp = max(collections.Counter(r["project"] for r in rem).values())
    lobo_rows.append(dict(
        dropped_bp=bp_drop, dropped_n=cnt, rem_genomes=len(rem), rem_units=len(rem_units),
        rem_bioprojects=len(rem_bps), rem_lineages=len(rem_lins), rem_species=len(rem_sp),
        rem_n_sv_types=len(rem_svs), rem_max_bp_share=round(100*rem_max_bp/len(rem), 1)
    ))
# Also drop top 2 BioProjects simultaneously!
top2_bps = {bp for bp, _ in bp_ndm1.most_common(2)}
rem_top2 = [r for r in ndm1_rows if r["project"] not in top2_bps]
drop_top2_stats = dict(
    dropped_bps=sorted(top2_bps), dropped_n=84 - len(rem_top2),
    rem_genomes=len(rem_top2),
    rem_units=len({(r["project"], r["species"]) for r in rem_top2}),
    rem_bioprojects=len({r["project"] for r in rem_top2}),
    rem_lineages=len({lin_map.get(r["accession"], r["accession"]) for r in rem_top2}),
    rem_species=len({r["species"] for r in rem_top2}),
    rem_sv_counts=dict(collections.Counter(r["sv"] for r in rem_top2)),
)

# Intact (13) vs Truncated (73) stratified summary across all 86 blaNDM windows
def win_group_summary(wlist):
    n = len(wlist)
    lens = [int(r["length"]) for r in wlist]
    pls = [ndm_pls[r["wid"]] for r in wlist]
    pid99 = sum(1 for p in pls if float(p["best_pid"]) >= 99.0)
    pid995 = sum(1 for p in pls if float(p["best_pid"]) >= 99.5)
    cov90 = sum(1 for p in pls if float(p["best_cov"]) >= 0.90)
    tied_mg = sum(1 for p in pls if int(p["n_tied_genera"]) > 1)
    best_pids = [float(p["best_pid"]) for p in pls if float(p["best_pid"]) > 0]
    best_covs = [float(p["best_cov"]) for p in pls if float(p["best_cov"]) > 0]
    return dict(
        n=n,
        n_projects=len({r["project"] for r in wlist}),
        n_species=len({r["species"] for r in wlist}),
        n_lineages=len({lin_map.get(r["accession"], r["accession"]) for r in wlist}),
        n_complete_genomes=sum(1 for r in wlist if r["level"] in ("Complete Genome", "Chromosome")),
        len_median=int(np.median(lens)), len_iqr=[int(np.percentile(lens, 25)), int(np.percentile(lens, 75))],
        len_min=min(lens), len_max=max(lens),
        plsdb_pid_ge99=pid99, plsdb_pid_ge995=pid995, plsdb_cov_ge90=cov90,
        plsdb_pid_median=round(float(np.median(best_pids)), 3) if best_pids else None,
        plsdb_cov_median=round(float(np.median(best_covs)), 4) if best_covs else None,
        multi_genus_ties=tied_mg,
        sv_counts=dict(collections.Counter(r["sv"] for r in wlist)),
        best_genera=dict(collections.Counter(p["best_genus"] for p in pls if p["best_genus"]).most_common(10)),
        has_end_U=sum(1 for r in wlist if r["U"] == "end"),
        has_end_D=sum(1 for r in wlist if r["D"] == "end"),
        both_flanks_named=sum(1 for r in wlist if r["U"] != "end" and r["D"] != "end"),
    )

intact_w = [r for r in ndm_sv if r["left_trunc"] == "0" and r["right_trunc"] == "0"]
trunc_w = [r for r in ndm_sv if not (r["left_trunc"] == "0" and r["right_trunc"] == "0")]
assert len(intact_w) == 13 and len(trunc_w) == 73

# Detailed R3-Minor 6 table per SV type
sv_detail = []
for sv_name, grp in sorted(collections.defaultdict(list, {k: [r for r in ndm_sv if r["sv"] == k] for k in set(r["sv"] for r in ndm_sv)}).items(), key=lambda kv: (-len(kv[1]), kv[0])):
    sv_detail.append(dict(
        sv=sv_name, U=grp[0]["U"], D=grp[0]["D"], n=len(grp),
        intact=sum(1 for r in grp if r["left_trunc"] == "0" and r["right_trunc"] == "0"),
        left_only_trunc=sum(1 for r in grp if r["left_trunc"] == "1" and r["right_trunc"] == "0"),
        right_only_trunc=sum(1 for r in grp if r["left_trunc"] == "0" and r["right_trunc"] == "1"),
        both_trunc=sum(1 for r in grp if r["left_trunc"] == "1" and r["right_trunc"] == "1"),
        n_projects=len({r["project"] for r in grp}),
        n_lineages=len({lin_map.get(r["accession"], r["accession"]) for r in grp}),
        len_median=int(np.median([int(r["length"]) for r in grp])),
        len_range=[min(int(r["length"]) for r in grp), max(int(r["length"]) for r in grp)],
    ))

summary["R1_M5_R3_m6_ndm1"] = dict(
    lobo_min_max=dict(
        min_rem_genomes=min(r["rem_genomes"] for r in lobo_rows),
        min_rem_units=min(r["rem_units"] for r in lobo_rows),
        min_rem_lineages=min(r["rem_lineages"] for r in lobo_rows),
        min_rem_species=min(r["rem_species"] for r in lobo_rows),
        min_rem_bioprojects=min(r["rem_bioprojects"] for r in lobo_rows),
    ),
    lobo_top5_projects=lobo_rows[:5],
    drop_top2_bioprojects=drop_top2_stats,
    intact_13=win_group_summary(intact_w),
    truncated_73=win_group_summary(trunc_w),
    sv_type_truncation_breakdown=sv_detail,
)

# ============================================================================
# 4. R1-Minor 2 & R3-Major 7: Sampling-Unit Representative Mismatch & Sensitivity
# ============================================================================
print("--- [4] R1-Minor 2 & R3-Major 7: Sampling-Unit Representative & Unit Size ---")
LEVEL_RANK = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}
unit_of = {a: (qc[a]["bioproject"], qc[a]["ani_species"]) for a in pass_accs}
by_unit = collections.defaultdict(list)
for a in pass_accs:
    by_unit[unit_of[a]].append(a)
assert len(by_unit) == 558

def rep_key(a):
    q = qc[a]
    return (LEVEL_RANK.get(q["assembly_level"], 9), -float(q["completeness"] or 0), float(q["contamination"] or 0), a)

rep_default = {u: sorted(m, key=rep_key)[0] for u, m in by_unit.items()}
unit_sizes = [len(m) for m in by_unit.values()]
size_dist = dict(
    n_units=558,
    n_singleton_units=sum(1 for s in unit_sizes if s == 1),
    n_multi_genome_units=sum(1 for s in unit_sizes if s > 1),
    median_size=float(np.median(unit_sizes)),
    iqr_size=[float(np.percentile(unit_sizes, 25)), float(np.percentile(unit_sizes, 75))],
    max_size=max(unit_sizes),
    size_ge5=sum(1 for s in unit_sizes if s >= 5),
    size_ge10=sum(1 for s in unit_sizes if s >= 10),
)

# Load tree and implement fast Hartigan parsimony
t_full = Tree(V + "/03_results/phylo_cohort/cohort.treefile", format=1)
for lf in t_full:
    lf.name = clean_tip(lf.name)

def build_tree_arrays(tips):
    tp = t_full.copy()
    tp.prune(sorted(tips), preserve_branch_length=True)
    order = list(tp.traverse("postorder"))
    for i, nd in enumerate(order):
        nd.add_feature("nid", i)
    child = [[c.nid for c in nd.children] for nd in order]
    leaf_ids = [nd.nid for nd in order if nd.is_leaf()]
    leaf_names = [nd.name for nd in order if nd.is_leaf()]
    return child, leaf_ids, leaf_names

def hartigan_vec(child, leaf_ids, S0):
    # S0: (n_leaf, nperm) uint8 0/1
    n_nodes = len(child)
    nperm = S0.shape[1]
    bits = np.zeros((n_nodes, nperm), dtype=np.uint8)
    for idx_, nid in enumerate(leaf_ids):
        bits[nid] = np.where(S0[idx_] == 0, 1, 2).astype(np.uint8)
    cost = np.zeros(nperm, dtype=np.int32)
    for nid, ch in enumerate(child):
        if not ch:
            continue
        k = len(ch)
        c0 = np.zeros(nperm, dtype=np.int16)
        c1 = np.zeros(nperm, dtype=np.int16)
        for c in ch:
            b = bits[c]
            c0 += (b & 1)
            c1 += ((b >> 1) & 1)
        mx = np.maximum(c0, c1)
        cost += (k - mx)
        bits[nid] = np.where(c0 == mx, 1, 0).astype(np.uint8) | np.where(c1 == mx, 2, 0).astype(np.uint8)
    return cost

# Mismatch audit across all 28 traits + unit-size correlation
NPERM_S = 1999
rng_u = np.random.default_rng(20261127)
child_def, leaf_ids_def, leaf_names_def = build_tree_arrays(list(rep_default.values()))
nL_def = len(leaf_ids_def)
perm_idx_def = np.argsort(rng_u.random((NPERM_S, nL_def)), axis=1)

# Singleton-only tree (units with exactly 1 genome -> ZERO mismatch AND ZERO unit-size bias!)
sing_tips = [m[0] for u, m in by_unit.items() if len(m) == 1]
child_sing, leaf_ids_sing, leaf_names_sing = build_tree_arrays(sing_tips)
perm_idx_sing = np.argsort(rng_u.random((NPERM_S, len(leaf_ids_sing))), axis=1)

unit_audit_rows = []
for k in traits:
    n_pos_units = 0
    n_rep_pos = 0
    n_mismatch = 0  # unit positive, rep negative (rep can never be positive while unit is negative)
    n_maj50 = 0
    prevs_in_pos = []
    pos_sizes = []
    neg_sizes = []
    for u, m in by_unit.items():
        cs = [int(pres[a][k]) for a in m]
        any_pos = int(any(cs))
        rep_pos = int(pres[rep_default[u]][k])
        if any_pos:
            n_pos_units += 1
            prevs_in_pos.append(sum(cs) / len(cs))
            pos_sizes.append(len(m))
            if rep_pos:
                n_rep_pos += 1
            else:
                n_mismatch += 1
            if sum(cs) >= 0.5 * len(cs):
                n_maj50 += 1
        else:
            neg_sizes.append(len(m))
    # Parsimony ratios:
    # (1) Original aggregate ("any carrier") on default rep tree
    u_any = {u: int(any(int(pres[a][k]) for a in m)) for u, m in by_unit.items()}
    u_maj = {u: int(sum(int(pres[a][k]) for a in m) >= 0.5 * len(m)) for u, m in by_unit.items()}
    v_any = np.array([u_any[unit_of[nm]] for nm in leaf_names_def], dtype=np.uint8)
    v_rep = np.array([int(pres[nm][k]) for nm in leaf_names_def], dtype=np.uint8)
    v_maj = np.array([u_maj[unit_of[nm]] for nm in leaf_names_def], dtype=np.uint8)

    def eval_ratio(ch, lids, v, pidx):
        if v.sum() < 2:
            return None, int(v.sum()), 0, 0.0
        obs = int(hartigan_vec(ch, lids, v[:, None])[0])
        null = hartigan_vec(ch, lids, v[pidx].T)
        nm = float(null.mean())
        return round(obs / nm, 4) if nm > 0 else None, int(v.sum()), obs, round((1 + int((null <= obs).sum())) / (len(null) + 1), 4)

    r_any, nc_any, obs_any, p_any = eval_ratio(child_def, leaf_ids_def, v_any, perm_idx_def)
    r_rep, nc_rep, obs_rep, p_rep = eval_ratio(child_def, leaf_ids_def, v_rep, perm_idx_def)
    r_maj, nc_maj, obs_maj, p_maj = eval_ratio(child_def, leaf_ids_def, v_maj, perm_idx_def)

    # (4) Carrier-first representative pruning (if unit positive, pick best CARRIER genome as tip!)
    cf_tips = []
    for u, m in by_unit.items():
        carriers_u = [a for a in m if int(pres[a][k])]
        if carriers_u:
            cf_tips.append(sorted(carriers_u, key=rep_key)[0])
        else:
            cf_tips.append(rep_default[u])
    ch_cf, lids_cf, lnames_cf = build_tree_arrays(cf_tips)
    v_cf = np.array([int(pres[nm][k]) for nm in lnames_cf], dtype=np.uint8)
    assert int(v_cf.sum()) == n_pos_units
    r_cf, nc_cf, obs_cf, p_cf = eval_ratio(ch_cf, lids_cf, v_cf, perm_idx_def)

    # (5) Singleton-unit only (n=1 genome per unit -> zero size bias, zero mismatch)
    v_sing = np.array([int(pres[nm][k]) for nm in leaf_names_sing], dtype=np.uint8)
    r_sing, nc_sing, obs_sing, p_sing = eval_ratio(child_sing, leaf_ids_sing, v_sing, perm_idx_sing)

    unit_audit_rows.append(dict(
        trait=k, kind=rowinfo[k]["kind"], n_pos_units=n_pos_units, n_rep_pos=n_rep_pos,
        n_mismatch=n_mismatch, mismatch_pct_of_all_558=round(100*n_mismatch/558, 2),
        mismatch_pct_of_pos_units=round(100*n_mismatch/n_pos_units, 1) if n_pos_units else 0.0,
        median_within_pos_unit_prev=round(float(np.median(prevs_in_pos)), 3) if prevs_in_pos else None,
        n_majority50_units=n_maj50,
        ratio_orig_any=r_any, obs_orig=obs_any,
        ratio_rep_only=r_rep, obs_rep=obs_rep,
        ratio_carrier_first=r_cf, obs_cf=obs_cf,
        ratio_majority50=r_maj, obs_maj=obs_maj,
        ratio_singleton_only=r_sing, n_sing_pos=nc_sing,
    ))

# Summarize intrinsic vs acquired ranges under EVERY sensitivity definition!
def range_by_kind(field):
    intr_v = [r[field] for r in unit_audit_rows if r["kind"] == "intrinsic" and r[field] is not None]
    acq_v = [r[field] for r in unit_audit_rows if r["kind"] == "acquired" and r[field] is not None]
    return dict(intrinsic=[min(intr_v), max(intr_v)], acquired=[min(acq_v), max(acq_v)], n_acq_eval=len(acq_v))

# Also run 50 random 1-genome-per-unit draws (eliminates BOTH mismatch and unit-size bias!)
rand_intr_max, rand_acq_min = [], []
for d_i in range(50):
    rtips = [m[int(rng_u.integers(0, len(m)))] for u, m in by_unit.items()]
    ch_r, lids_r, lnames_r = build_tree_arrays(rtips)
    pidx_r = np.argsort(rng_u.random((499, len(lids_r))), axis=1)
    im, am = 0.0, 9.9
    for k in traits:
        v_ = np.array([int(pres[nm][k]) for nm in lnames_r], dtype=np.uint8)
        if v_.sum() < 2:
            continue
        obs_ = int(hartigan_vec(ch_r, lids_r, v_[:, None])[0])
        nm_ = float(hartigan_vec(ch_r, lids_r, v_[pidx_r].T).mean())
        rat = obs_ / nm_
        if rowinfo[k]["kind"] == "intrinsic":
            im = max(im, rat)
        else:
            am = min(am, rat)
    rand_intr_max.append(im)
    rand_acq_min.append(am)

# Write per-unit table (for Additional file)
with open(OUT + "/sampling_unit_audit_28traits.tsv", "w") as fh:
    cols = list(unit_audit_rows[0].keys())
    fh.write("\t".join(cols) + "\n")
    for r in unit_audit_rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")

summary["R1_m2_R3_M7_sampling_units"] = dict(
    size_distribution=size_dist,
    intrinsic_mismatch_total=sum(r["n_mismatch"] for r in unit_audit_rows if r["kind"] == "intrinsic"),
    acquired_mismatch_range_pct_of_558=[min(r["mismatch_pct_of_all_558"] for r in unit_audit_rows if r["kind"] == "acquired"),
                                        max(r["mismatch_pct_of_all_558"] for r in unit_audit_rows if r["kind"] == "acquired")],
    acquired_mismatch_range_pct_of_pos=[min(r["mismatch_pct_of_pos_units"] for r in unit_audit_rows if r["kind"] == "acquired"),
                                        max(r["mismatch_pct_of_pos_units"] for r in unit_audit_rows if r["kind"] == "acquired")],
    ranges_orig_any=range_by_kind("ratio_orig_any"),
    ranges_rep_only=range_by_kind("ratio_rep_only"),
    ranges_carrier_first=range_by_kind("ratio_carrier_first"),
    ranges_majority50=range_by_kind("ratio_majority50"),
    ranges_singleton_only=range_by_kind("ratio_singleton_only"),
    random_1_per_unit_50draws=dict(
        intrinsic_max_median=round(float(np.median(rand_intr_max)), 4),
        intrinsic_max_range=[round(min(rand_intr_max), 4), round(max(rand_intr_max), 4)],
        acquired_min_median=round(float(np.median(rand_acq_min)), 4),
        acquired_min_range=[round(min(rand_acq_min), 4), round(max(rand_acq_min), 4)],
        all_50_draws_non_overlapping=all(a < b for a, b in zip(rand_intr_max, rand_acq_min)),
    ),
    per_trait=unit_audit_rows,
)

# ============================================================================
# 5. R3-Minor 2: IS Density Recomputed on Strictly Matched PASS Complete Genomes
# ============================================================================
print("--- [5] R3-Minor 2: Matched PASS Complete Genome IS Density ---")
is_orig = json.load(open(V + "/03_results/f3ctx/is_density.json"))
# Identify the 5 non-PASS complete genomes that were in complete_only (195)
cw_all = [r for r in locus_sv if r["level"] in ("Complete Genome", "Chromosome")]
cw_pass = [r for r in cw_all if r["accession"] in pass_accs]
cw_fail = [r for r in cw_all if r["accession"] not in pass_accs]
cw_pass_isescan = [r for r in cw_pass if os.path.exists(f"{G}/gi/isescan/{r['accession']}/fna/{r['accession']}.fna.tsv")]
cw_pass_matched182 = [r for r in cw_pass_isescan if ctxlib.has_annot(r["accession"])]

def calc_dens(rows_l):
    bp = sum(int(r["length"]) for r in rows_l)
    nis = sum(len([x for x in (r["is_in_interval"] + "," + r["is_outside_interval"]).replace(";", ",").split(",") if x]) for r in rows_l)
    return dict(n_windows=len(rows_l), n_genomes=len({r["accession"] for r in rows_l}), bp=bp, n_IS=nis, IS_per_Mb=round(nis / (bp / 1e6), 3) if bp else None)

# Recompute core-anchored and random-window on the EXACT SAME genome set as cw_pass_matched182 (PASS complete genomes that have BOTH a locus window AND ISEScan AND Bakta!)
matched_accs = sorted({r["accession"] for r in cw_pass_matched182})
mean_len = int(is_orig["core_anchored"]["window_len"])
h_ = mean_len // 2
rng_is = np.random.default_rng(20261001)
rand_is = rand_bp = 0
core_is = core_bp = core_nw = 0
for acc in matched_accs:
    reps_ = {l.rstrip("\n").split("\t")[0]: int(l.rstrip("\n").split("\t")[1]) for l in open(f"{G}/ice/replicon/{acc}.tsv")}
    iss_ = collections.defaultdict(list)
    for r in tsv(f"{G}/gi/isescan/{acc}/fna/{acc}.fna.tsv"):
        a_, b_ = sorted((int(r["isBegin"]), int(r["isEnd"])))
        iss_[r["seqID"]].append((a_, b_))
    # random 400
    names_ = list(reps_)
    lens_ = np.array([reps_[n] for n in names_], dtype=float)
    ch_ = rng_is.choice(len(names_), size=400, p=lens_ / lens_.sum())
    for c_ in ch_:
        n_ = names_[c_]; Lr = reps_[n_]
        if Lr <= mean_len: continue
        s_ = int(rng_is.integers(1, Lr - mean_len + 1)); e_ = s_ + mean_len - 1
        rand_is += sum(1 for a_, b_ in iss_.get(n_, []) if a_ >= s_ and b_ <= e_)
        rand_bp += mean_len
    # core-anchored
    for ctg, cs, ce in ctxlib.load_core_anchors(acc):
        mid = (cs + ce) // 2
        ws, we = mid - h_, mid - h_ + mean_len - 1
        if ws < 1 or we > reps_[ctg]: continue
        core_is += sum(1 for a_, b_ in iss_.get(ctg, []) if a_ >= ws and b_ <= we)
        core_bp += mean_len
        core_nw += 1

# Bootstrap CI for locus matched_accs
byg_m = collections.defaultdict(list)
for r in cw_pass_matched182:
    byg_m[r["accession"]].append(r)
cw_n_fn = lambda r: len([x for x in (r["is_in_interval"] + "," + r["is_outside_interval"]).replace(";", ",").split(",") if x])
bs_loc = []
for _ in range(2000):
    ix = rng_is.integers(0, len(matched_accs), len(matched_accs))
    n_ = sum(cw_n_fn(r) for i in ix for r in byg_m[matched_accs[i]])
    b_ = sum(int(r["length"]) for i in ix for r in byg_m[matched_accs[i]])
    bs_loc.append(n_ / (b_ / 1e6))

d_loc_pass = calc_dens(cw_pass)
d_loc_m = calc_dens(cw_pass_matched182)
d_rand_m = round(rand_is / (rand_bp / 1e6), 3)
d_core_m = round(core_is / (core_bp / 1e6), 3)
mu_m = d_rand_m * (d_loc_m["bp"] / 1e6)
p_pois_m = float(stats.poisson.cdf(d_loc_m["n_IS"], mu_m))

summary["R3_m2_is_density_matched_PASS"] = dict(
    original_195_full=dict(n_windows=is_orig["complete_only"]["n_windows"], n_IS=is_orig["complete_only"]["n_IS"], IS_per_Mb=round(is_orig["complete_only"]["IS_per_Mb"], 3),
                           core_IS_per_Mb=round(is_orig["core_anchored"]["IS_per_Mb"], 3), random_IS_per_Mb=round(is_orig["random_window_contained_IS_per_Mb"], 3)),
    excluded_5_fail_genomes=[dict(accession=r["accession"], qc_status=qc[r["accession"]]["qc_status"], n_IS=cw_n_fn(r)) for r in cw_fail],
    pass_complete_locus=d_loc_pass,
    strictly_matched_same_genomes=dict(
        n_genomes=len(matched_accs),
        locus=d_loc_m,
        locus_boot_95ci=[round(float(np.percentile(bs_loc, 2.5)), 3), round(float(np.percentile(bs_loc, 97.5)), 3)],
        core_anchored_IS_per_Mb=d_core_m, core_n_windows=core_nw, core_n_IS=core_is,
        random_window_IS_per_Mb=d_rand_m,
        poisson_expected_from_random=round(mu_m, 2), poisson_p_le=round(p_pois_m, 6),
    )
)

# ============================================================================
# 6. R3-Minor 3: Overlapping (Non-Exclusive) Vector Breakdown of 340 Acquired CDS
# ============================================================================
print("--- [6] R3-Minor 3: Non-Exclusive Vector Co-occurrence ---")
vec_combos = collections.Counter()
vec_by_loc = collections.defaultdict(collections.Counter)
vec_marg = collections.Counter()
vec_by_fam_overlap = collections.defaultdict(lambda: collections.Counter())
for r in arg_vec:
    pl, ic, ig, is1 = int(r["plasmid"]), int(r["ice"]), int(r["integron"]), int(r["is1kb"])
    tags = []
    if pl: tags.append("Plasmid"); vec_marg["Plasmid"] += 1
    if ic: tags.append("ICE/IME"); vec_marg["ICE/IME"] += 1
    if ig: tags.append("Integron"); vec_marg["Integron"] += 1
    if is1: tags.append("IS<=1kb"); vec_marg["IS<=1kb"] += 1
    combo = " + ".join(tags) if tags else "None"
    vec_combos[combo] += 1
    vec_by_loc[r["location"]][combo] += 1
    fm = r["community"] or "none"
    if pl: vec_by_fam_overlap[fm]["Plasmid"] += 1
    if ic: vec_by_fam_overlap[fm]["ICE/IME"] += 1
    if ig: vec_by_fam_overlap[fm]["Integron"] += 1
    if is1: vec_by_fam_overlap[fm]["IS<=1kb"] += 1
    vec_by_fam_overlap[fm]["total"] += 1

summary["R3_m3_overlapping_vectors"] = dict(
    n_total=len(arg_vec),
    marginal_non_exclusive=dict(vec_marg),
    exact_combinations=dict(vec_combos.most_common()),
    by_replicon_location={k: dict(v.most_common()) for k, v in vec_by_loc.items()},
    by_island_family={k: dict(v) for k, v in sorted(vec_by_fam_overlap.items())},
)

# ============================================================================
# 7. R3-Minor 4: IncC Merged Group Distance-Matrix Sensitivity (Centroid Mean vs Representative)
# ============================================================================
print("--- [7] R3-Minor 4: IncC Merged-Group Mean Distance Sensitivity ---")
incc_nodes = [r for r in tsv(V + "/03_results/f5net/pl_nodes.tsv") if r["community"] == "1"]
incc_nodes.sort(key=lambda r: (r["source"] != "ours", r["genus"], r["node"]))
incc_names = [r["node"] for r in incc_nodes]
incc_idx = {n: i for i, n in enumerate(incc_names)}
N_all = len(incc_names)
Dm_all = np.full((N_all, N_all), np.nan)
for ln in open(V + "/03_results/f5net/dist_all.tsv"):
    f = ln.rstrip("\n").split("\t")
    if f[0] in incc_idx and f[1] in incc_idx:
        i, j, d = incc_idx[f[0]], incc_idx[f[1]], float(f[2])
        Dm_all[i, j] = d if np.isnan(Dm_all[i, j]) else min(Dm_all[i, j], d)
Dm_all = (Dm_all + Dm_all.T) / 2.0
np.fill_diagonal(Dm_all, 0.0)
derep = tsv(V + "/03_results/f5net/incc/derep.tsv")
cl_members = collections.defaultdict(list)
cl_rep = {}
cl_genus = {}
for r in derep:
    cid = int(r["cluster"])
    cl_members[cid].append(incc_idx[r["node"]])
    cl_genus[cid] = r["genus"]
    if r["is_representative"] == "1":
        cl_rep[cid] = incc_idx[r["node"]]
cids = sorted(cl_members)
K = len(cids)
assert K == 109
Dm_rep = np.zeros((K, K))
Dm_mean = np.zeros((K, K))
for a_i, ca in enumerate(cids):
    for b_i, cb in enumerate(cids):
        if a_i == b_i:
            continue
        Dm_rep[a_i, b_i] = Dm_all[cl_rep[ca], cl_rep[cb]]
        Dm_mean[a_i, b_i] = float(Dm_all[np.ix_(cl_members[ca], cl_members[cb])].mean())
max_diff_rep_vs_mean = float(np.max(np.abs(Dm_rep - Dm_mean)))
med_diff_rep_vs_mean = float(np.median(np.abs(Dm_rep[np.triu_indices(K, 1)] - Dm_mean[np.triu_indices(K, 1)])))

def nj_tree(D):
    n = D.shape[0]
    D = D.copy()
    sub = {i: f"t{i}" for i in range(n)}
    active = list(range(n))
    while len(active) > 3:
        m = len(active)
        A = D[np.ix_(active, active)]
        rs = A.sum(1)
        Q = (m - 2) * A - rs[:, None] - rs[None, :]
        np.fill_diagonal(Q, np.inf)
        k = int(np.argmin(Q))
        ia, ib = divmod(k, m)
        if ia > ib: ia, ib = ib, ia
        a, b = active[ia], active[ib]
        dab = D[a, b]
        la = max(0.0, 0.5 * dab + (rs[ia] - rs[ib]) / (2.0 * (m - 2)))
        lb = max(0.0, dab - la)
        sub[a] = f"({sub[a]}:{la:.8f},{sub[b]}:{lb:.8f})"
        new_row = 0.5 * (D[a, :] + D[b, :] - dab)
        D[a, :] = new_row; D[:, a] = new_row; D[a, a] = 0.0
        active.remove(b)
    a, b, c = active
    dab, dac, dbc = D[a, b], D[a, c], D[b, c]
    la, lb, lc = max(0.0, (dab+dac-dbc)/2), max(0.0, (dab+dbc-dac)/2), max(0.0, (dac+dbc-dab)/2)
    return f"({sub[a]}:{la:.8f},{sub[b]}:{lb:.8f},{sub[c]}:{lc:.8f});"

def fitch_multi(tree, state):
    changes = 0; sets = {}
    for nd in tree.traverse("postorder"):
        if nd.is_leaf():
            sets[nd] = {state[nd.name]}
        else:
            cur = sets[nd.children[0]]
            for c in nd.children[1:]:
                inter = cur & sets[c]
                if inter: cur = inter
                else: cur = cur | sets[c]; changes += 1
            sets[nd] = cur
    return changes

t_mean = Tree(nj_tree(Dm_mean), format=1)
t_mean.set_outgroup(t_mean.get_midpoint_outgroup())
for lf in t_mean:
    lf.name = f"c{cids[int(lf.name[1:])]}"
st_she = {f"c{c}": int(cl_genus[c] == "Shewanella") for c in cids}
st_gen = {f"c{c}": cl_genus[c] for c in cids}
obs_she_m = fitch_multi(t_mean, st_she)
obs_gen_m = fitch_multi(t_mean, st_gen)
leaves_m = [lf.name for lf in t_mean]
lv_m = np.array([st_she[n] for n in leaves_m])
rng_ic = np.random.default_rng(20261002)
null_she_m = [fitch_multi(t_mean, {leaves_m[i]: int(p[i]) for i in range(K)}) for p in (rng_ic.permutation(lv_m) for _ in range(1999))]
p_she_m = (1 + sum(1 for x in null_she_m if x <= obs_she_m)) / 2000.0
summary["R3_m4_incc_derep"] = dict(
    n_clusters=K, n_multi_member_clusters=sum(1 for m in cl_members.values() if len(m) > 1),
    shewanella_clusters=[dict(cid=c, n_members=len(cl_members[c]), rep=incc_names[cl_rep[c]]) for c in cids if cl_genus[c] == "Shewanella"],
    max_abs_diff_rep_vs_cluster_mean=round(max_diff_rep_vs_mean, 6),
    median_abs_diff_rep_vs_cluster_mean=round(med_diff_rep_vs_mean, 6),
    cluster_mean_fitch_shewanella_obs=obs_she_m,
    cluster_mean_fitch_shewanella_null_mean=round(float(np.mean(null_she_m)), 3),
    cluster_mean_fitch_shewanella_p=round(p_she_m, 4),
    cluster_mean_fitch_all_genera_obs=obs_gen_m,
)

# ============================================================================
# 8. R3-Major 1 Integrative Test: Intrinsic OXA Lineage vs Acquired AMR / Island Carriage
# ============================================================================
print("--- [8] R3-Major 1: Integrative Link (Intrinsic Class D vs Acquired AMR) ---")
# For each of the 1,319 PASS genomes & 558 sampling units: classify intrinsic class D group
intr_grp_pass = {}
for a in pass_accs:
    if int(pres[a]["OXA-55"]): g_ = "OXA-55-like"
    elif int(pres[a]["OXA-48"]): g_ = "OXA-48-like"
    elif int(pres[a]["OXA-548"]): g_ = "OXA-548-like"
    elif int(pres[a]["OXA-900"]): g_ = "OXA-900-like"
    else: g_ = "None_called"
    intr_grp_pass[a] = g_

int_by_grp = {}
for g_ in ("OXA-55-like", "OXA-48-like", "OXA-548-like", "OXA-900-like", "None_called"):
    accs_g = [a for a in pass_accs if intr_grp_pass[a] == g_]
    acq_g = [a for a in accs_g if int(genomes_f1r[a]["n_acquired"]) > 0]
    ndm_g = [a for a in accs_g if int(pres[a]["blaNDM-1"])]
    units_g = {(qc[a]["bioproject"], qc[a]["ani_species"]) for a in accs_g}
    units_acq_g = {(qc[a]["bioproject"], qc[a]["ani_species"]) for a in acq_g}
    int_by_grp[g_] = dict(
        genomes=len(accs_g), acq_carriers=len(acq_g), acq_pct=round(100*len(acq_g)/len(accs_g), 1) if accs_g else 0,
        ndm1_carriers=len(ndm_g), ndm1_pct=round(100*len(ndm_g)/len(accs_g), 1) if accs_g else 0,
        units=len(units_g), units_with_acq=len(units_acq_g), unit_acq_pct=round(100*len(units_acq_g)/len(units_g), 1) if units_g else 0,
    )
# Co-carriage of intrinsic carbapenemase-lineage OXA-48-like + acquired blaNDM-1 (dual carbapenemase genomic background!)
dual_oxa48_ndm1 = [a for a in pass_accs if int(pres[a]["OXA-48"]) and int(pres[a]["blaNDM-1"])]
dual_oxa55_ndm1 = [a for a in pass_accs if int(pres[a]["OXA-55"]) and int(pres[a]["blaNDM-1"])]
dual_any_intr_ndm1 = [a for a in pass_accs if intr_grp_pass[a] != "None_called" and int(pres[a]["blaNDM-1"])]
# Check if Family 1 and Family 2 islands cross multiple intrinsic OXA backgrounds
fam_intr_bg = collections.defaultdict(collections.Counter)
for r in isl_nodes:
    fam_intr_bg[r["community"]][intr_grp_pass[r["accession"]]] += 1

summary["R3_M1_integrative_bipartite"] = dict(
    acquired_by_intrinsic_classD_group=int_by_grp,
    dual_oxa48like_and_blaNDM1_genomes=len(dual_oxa48_ndm1),
    dual_oxa48like_and_blaNDM1_species=dict(collections.Counter(qc[a]["ani_species"] for a in dual_oxa48_ndm1)),
    dual_oxa55like_and_blaNDM1_genomes=len(dual_oxa55_ndm1),
    dual_any_intrinsic_oxa_and_blaNDM1=len(dual_any_intr_ndm1),
    island_families_by_host_intrinsic_OXA_background={k: dict(v) for k, v in sorted(fam_intr_bg.items())},
)

json.dump(summary, open(OUT + "/rev1_summary.json", "w"), indent=2, ensure_ascii=False)
print("SAVED:", OUT + "/rev1_summary.json")
