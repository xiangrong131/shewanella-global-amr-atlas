#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part 3 Replicon-Stratified & Mobile/Accessory-Matched PLSDB 2025 Background Controls
+ IncC Mash Threshold / Reference Selection / Conserved-Backbone Sensitivity Audit.
Addresses R1-Major 3, R3-Major 4, R1-Major 6.
Strictly read-only on ${SHEWANELLA_DATA_DIR:-./data}; writes only to antigravity_projects/shewanella_global/02_analysis/rev3/.
"""
import collections, csv, glob, json, os, re, subprocess, sys
import numpy as np
import networkx as nx
from scipy import stats

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = "${SHEWANELLA_R1_DIR:-./r1_work}/02_analysis/rev3"
os.makedirs(OUT, exist_ok=True)

DB = V + "/03_results/plsdb_blast/plsdb2025"
META = "${HOME}/database/plasmid_db/01_plsdb/metadata.tsv"
BLASTN = "${CONDA_PREFIX:-/opt/conda}/bin/blastn"
MASH = "${CONDA_PREFIX:-/opt/conda}/envs/drep/bin/mash"
THREADS = 16
SEED = 20261127
MINID = 95.0

def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

def read_fasta(p):
    d, name, buf = {}, None, []
    for line in open(p):
        if line.startswith(">"):
            if name: d[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name: d[name] = "".join(buf)
    return d

def merged_ivs(ivs):
    out = []
    for a, b in sorted(ivs):
        if out and a <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out

def merged_len(ivs):
    return sum(b - a + 1 for a, b in merged_ivs(ivs))

# Load PLSDB metadata once
plsdb_meta = {}
with open(META, encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        plsdb_meta[r["accession"]] = (r["genus"] or "unclassified", r["species"] or "", int(r["length"] or 0))
base_acc = lambda a: a[3:] if a.startswith("NZ_") else a

def run_plsdb_eval(fna_path, seg_meta, tag):
    """
    seg_meta: {seg_id: (replicon_name, length)}
    Returns summary dict and per-segment list using exact same megablast criteria as prep_island_plsdb.py.
    """
    raw = f"{OUT}/{tag}_plsdb_raw.tsv"
    if not os.path.exists(raw) or os.path.getsize(raw) == 0:
        cmd = [BLASTN, "-task", "megablast", "-query", fna_path, "-db", DB, "-evalue", "1e-20",
               "-max_target_seqs", "5000", "-num_threads", str(THREADS),
               "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen", "-out", raw + ".tmp"]
        subprocess.run(cmd, check=True)
        os.replace(raw + ".tmp", raw)
    hsp = collections.defaultdict(list)
    for line in open(raw):
        q, s, pid, aln, qs, qe, ss, se, ev, bs, sl = line.rstrip("\n").split("\t")
        if float(pid) < MINID:
            continue
        a, b = sorted((int(qs), int(qe)))
        hsp[(q, s)].append((a, b, float(pid), int(aln)))
    best_cov = {k: 0.0 for k in seg_meta}
    best_pid = {k: 0.0 for k in seg_meta}
    best_gen = {k: "" for k in seg_meta}
    for (q, s), hs in hsp.items():
        if q not in seg_meta:
            continue
        rep_nm, qlen = seg_meta[q]
        if base_acc(s) == base_acc(rep_nm) or plsdb_meta.get(s, ("unclassified",))[0] == "Shewanella":
            continue
        cov = merged_len([(a, b) for a, b, _, _ in hs]) / float(qlen)
        if cov > best_cov[q]:
            wp = sum(p * l for _, _, p, l in hs) / float(sum(l for _, _, _, l in hs))
            best_cov[q] = cov
            best_pid[q] = wp
            best_gen[q] = plsdb_meta.get(s, ("unclassified",))[0]
    covs = list(best_cov.values())
    pids_hit = [best_pid[k] for k in seg_meta if best_cov[k] >= 0.5]
    return dict(
        tag=tag, n=len(seg_meta),
        n_ge50=sum(1 for c in covs if c >= 0.5), pct_ge50=round(100*sum(1 for c in covs if c >= 0.5)/len(covs), 1) if covs else 0,
        n_ge80=sum(1 for c in covs if c >= 0.8), pct_ge80=round(100*sum(1 for c in covs if c >= 0.8)/len(covs), 1) if covs else 0,
        n_ge90=sum(1 for c in covs if c >= 0.9), pct_ge90=round(100*sum(1 for c in covs if c >= 0.9)/len(covs), 1) if covs else 0,
        cov_median=round(float(np.median(covs)), 4) if covs else 0,
        cov_iqr=[round(float(np.percentile(covs, 25)), 4), round(float(np.percentile(covs, 75)), 4)] if covs else [0, 0],
        pid_ge50_median=round(float(np.median(pids_hit)), 3) if pids_hit else None,
        top_genera_ge50=dict(collections.Counter(best_gen[k] for k in seg_meta if best_cov[k] >= 0.5).most_common(6)),
    ), best_cov

# ============================================================================
# 1. Replicon-Stratified Breakdown of the 72 Resistance Islands (Unmasked & Masked)
# ============================================================================
print("--- [1] Replicon-Stratified 72 Resistance Islands ---")
isl_nodes = {r["node"]: r for r in tsv(V + "/03_results/f4net/isl_nodes.tsv")}
isl_unm = {r["node"]: r for r in tsv(V + "/03_results/f4net/isl_plsdb_summary.tsv")}
isl_msk = {r["node"]: r for r in tsv(V + "/03_results/f4net/masked/isl_masked.tsv")}
arg_ctx = tsv(V + "/03_results/f4ctx/arg_context.tsv")

def strat_island_stats(loc_filter):
    nds = [k for k, r in isl_nodes.items() if loc_filter is None or r["location"] == loc_filter]
    unm_c = [float(isl_unm[k]["best_cov"]) for k in nds]
    unm_p = [float(isl_unm[k]["best_pid"]) for k in nds if float(isl_unm[k]["best_cov"]) >= 0.5]
    msk_ev = [k for k in nds if isl_msk[k]["evaluable"] == "1" or isl_msk[k]["evaluable"] == "True"]
    msk_c = [float(isl_msk[k]["best_cov"]) for k in msk_ev]
    lens = [int(isl_nodes[k]["len"]) for k in nds]
    return dict(
        n=len(nds), len_median=int(np.median(lens)), len_iqr=[int(np.percentile(lens, 25)), int(np.percentile(lens, 75))],
        unmasked_ge50=sum(1 for c in unm_c if c >= 0.5), unmasked_pct50=round(100*sum(1 for c in unm_c if c >= 0.5)/len(nds), 1),
        unmasked_ge80=sum(1 for c in unm_c if c >= 0.8), unmasked_ge90=sum(1 for c in unm_c if c >= 0.9),
        unmasked_cov_median=round(float(np.median(unm_c)), 4),
        unmasked_cov_iqr=[round(float(np.percentile(unm_c, 25)), 4), round(float(np.percentile(unm_c, 75)), 4)],
        unmasked_pid_ge50_median=round(float(np.median(unm_p)), 3) if unm_p else None,
        unmasked_pid_ge50_iqr=[round(float(np.percentile(unm_p, 25)), 3), round(float(np.percentile(unm_p, 75)), 3)] if unm_p else None,
        masked_evaluable=len(msk_ev),
        masked_ge50=sum(1 for c in msk_c if c >= 0.5), masked_pct50=round(100*sum(1 for c in msk_c if c >= 0.5)/len(nds), 1),
        masked_ge80=sum(1 for c in msk_c if c >= 0.8), masked_ge90=sum(1 for c in msk_c if c >= 0.9),
        masked_cov_median=round(float(np.median(msk_c)), 4) if msk_c else None,
        masked_cov_iqr=[round(float(np.percentile(msk_c, 25)), 4), round(float(np.percentile(msk_c, 75)), 4)] if msk_c else None,
    )

strat_res = dict(
    all_72=strat_island_stats(None),
    plasmid_37=strat_island_stats("plasmid"),
    chromosome_35=strat_island_stats("chromosome"),
)
# Representative shared island boundaries (top 8 islands across Family 1 & Family 2, both plasmid & chromosome)
rep_boundaries = []
for fam_ in ("1", "2"):
    for loc_ in ("plasmid", "chromosome"):
        cands = [k for k, r in isl_nodes.items() if r["community"] == fam_ and r["location"] == loc_]
        cands.sort(key=lambda k: (-float(isl_msk[k]["best_cov"]), -int(isl_nodes[k]["n_arg"])))
        for k in cands[:2]:
            rn = isl_nodes[k]; ru = isl_unm[k]; rm = isl_msk[k]
            rep_boundaries.append(dict(
                node=k, family=fam_, location=loc_, accession=rn["accession"], species=rn["species"],
                replicon=rn["replicon"], start=int(rn["start"]), end=int(rn["end"]), length=int(rn["len"]),
                n_arg=int(rn["n_arg"]), genes=rn["genes"],
                unmasked_best_acc=ru["best_acc"], unmasked_best_genus=ru["best_genus"],
                unmasked_cov=float(ru["best_cov"]), unmasked_pid=float(ru["best_pid"]),
                masked_cov=float(rm["best_cov"]), masked_best_genus=rm["best_genus"],
            ))

# ============================================================================
# 2. Replicon-Stratified & Mobile/Accessory-Matched Background Controls vs PLSDB 2025
# ============================================================================
print("--- [2] Building Replicon-Stratified & Mobile/Accessory Background Controls ---")
rng = np.random.default_rng(SEED)
comp = [l.strip() for l in open(G + "/ice/complete.txt") if l.strip()]
avoid = collections.defaultdict(list)
for a in arg_ctx:
    lo, hi = sorted((int(a["start"]), int(a["stop"])))
    avoid[(a["accession"], a["contig"])].append((lo - 3000, hi + 3000))
for r in isl_nodes.values():
    avoid[(r["accession"], r["replicon"])].append((int(r["start"]) - 3000, int(r["end"]) + 3000))

fa_cache = {}
def get_fa(acc):
    if acc not in fa_cache:
        fa_cache[acc] = read_fasta(f"{G}/gi/fna/{acc}.fna")
    return fa_cache[acc]

# Control P1: Non-AMR segments from the SAME AMR-bearing plasmids (matched to 37 plasmid island lengths where plasmid has room!)
p1_segs, p1_meta = {}, {}
plasmid_islands = [r for r in isl_nodes.values() if r["location"] == "plasmid"]
for r in plasmid_islands:
    acc, ctg, ln = r["accession"], r["replicon"], int(r["len"])
    seq = get_fa(acc)[ctg]
    L = len(seq)
    if L <= ln + 1000:
        continue
    for _ in range(3000):
        st = int(rng.integers(1, L - ln))
        en = st + ln - 1
        if any(not (en < a or st > b) for a, b in avoid[(acc, ctg)]):
            continue
        sub = seq[st-1:en]
        if sub.upper().count("N") > 0.01 * ln: continue
        nm = f"p1_{r['node']}"
        p1_segs[nm] = sub; p1_meta[nm] = (ctg, ln)
        break
print(f"Control P1 (non-AMR backbone on AMR plasmids): {len(p1_segs)}/{len(plasmid_islands)} matched")

# Control P2: Segments from AMR-FREE cohort plasmids (all 54 AMR-free plasmids >= 3 kb, matched to plasmid island lengths or full plasmid if shorter!)
amr_plasmid_keys = {(a["accession"], a["contig"]) for a in arg_ctx if a["location"] == "plasmid"}
p2_segs, p2_meta = {}, {}
for acc in comp:
    for line in open(f"{G}/ice/replicon/{acc}.tsv"):
        ctg, L_s, ty = line.rstrip("\n").split("\t")[:3]
        L = int(L_s)
        if ty != "plasmid" or (acc, ctg) in amr_plasmid_keys or L < 3000:
            continue
        seq = get_fa(acc)[ctg]
        # sample 1 segment of length min(L, median plasmid island length ~18 kb) or full plasmid if <= 25 kb
        target_ln = min(L, int(rng.choice([int(r["len"]) for r in plasmid_islands])))
        if target_ln < 3000: target_ln = min(L, 5000)
        st = 1 if L <= target_ln else int(rng.integers(1, L - target_ln + 1))
        sub = seq[st-1:st-1+target_ln]
        if sub.upper().count("N") > 0.01 * target_ln: continue
        nm = f"p2_{acc}_{ctg}"
        p2_segs[nm] = sub; p2_meta[nm] = (ctg, len(sub))
print(f"Control P2 (AMR-free cohort plasmids): {len(p2_segs)} plasmids")

# Control C1: Non-AMR chromosomal ICE/IME/dCONJ regions from bounded_regions_99.tsv!
br99 = tsv(G + "/GigaScience_revision_v10_20260930/evidence/mobile/bounded_regions_99.tsv")
c1_segs, c1_meta = {}, {}
for r in br99:
    if r["location"] != "chromosome": continue
    acc, ctg = r["accession"], r["replicon"]
    if acc not in set(comp): continue
    st, en = int(r["bound_start"]), int(r["bound_stop"])
    if r.get("wraps_origin") == "1" or en <= st:
        continue
    # exclude if overlaps any AMR gene
    if any(not (en < a + 3000 or st > b - 3000) for a, b in avoid[(acc, ctg)]):
        continue
    seq = get_fa(acc)[ctg]
    sub = seq[st-1:en]
    if len(sub) < 3000 or sub.upper().count("N") > 0.01 * len(sub):
        continue
    nm = f"c1_{r['element']}"
    c1_segs[nm] = sub; c1_meta[nm] = (ctg, len(sub))
print(f"Control C1 (non-AMR chromosomal ICE/IME/dCONJ): {len(c1_segs)} elements")

# Control C2: Non-AMR chromosomal RGPs (from the 4 species pangenomes, >=5 kb, no AMR overlap!)
c2_segs, c2_meta = {}, {}
for sp_k in ("algae", "baltica", "putrefaciens", "xiamenensis"):
    rgp_p = f"{V}/03_results/panrgp_sp/{sp_k}/out/regions_of_genomic_plasticity.tsv"
    for r in tsv(rgp_p):
        if r["wholeContig"] == "True": continue
        acc = r["genome"]
        reps_ = [l.rstrip("\n").split("\t") for l in open(f"{G}/ice/replicon/{acc}.tsv")]
        cmap = {f"contig_{i+1}": x[0] for i, x in enumerate(reps_)}
        rtype = {x[0]: x[2] for x in reps_}
        ctg = cmap[r["contig"]]
        if rtype[ctg] != "chromosome": continue
        st, en, ln = int(r["start"]), int(r["stop"]), int(r["length"])
        if ln < 5000 or ln > 80000: continue
        if any(not (en < a or st > b) for a, b in avoid[(acc, ctg)]):
            continue
        c2_meta_cand = (acc, ctg, st, en, ln, f"c2_{sp_k}_{r['region']}")
        c2_segs[c2_meta_cand[5]] = c2_meta_cand
# Sample up to 100 non-AMR chromosomal RGPs across the 4 species
c2_keys = sorted(c2_segs.keys())
if len(c2_keys) > 100:
    c2_keys = list(rng.choice(c2_keys, size=100, replace=False))
c2_fastas, c2_m = {}, {}
for k_ in c2_keys:
    acc, ctg, st, en, ln, nm = c2_segs[k_]
    sub = get_fa(acc)[ctg][st-1:en]
    if sub.upper().count("N") > 0.01 * len(sub): continue
    c2_fastas[nm] = sub; c2_m[nm] = (ctg, len(sub))
print(f"Control C2 (non-AMR chromosomal RGPs): {len(c2_fastas)} regions")

# Control C3: 10 independent draws of 35 length-matched non-AMR chromosomal segments (matched to the 35 chromosomal islands!)
chrom_islands = [r for r in isl_nodes.values() if r["location"] == "chromosome"]
c3_fastas, c3_m = {}, {}
for draw_i in range(10):
    for r in chrom_islands:
        acc, ln = r["accession"], int(r["len"])
        reps_ = [l.rstrip("\n").split("\t") for l in open(f"{G}/ice/replicon/{acc}.tsv")]
        chrom = [x for x in reps_ if x[2] == "chromosome"][0]
        ctg, L = chrom[0], int(chrom[1])
        seq = get_fa(acc)[ctg]
        for _ in range(5000):
            st = int(rng.integers(1, L - ln))
            en = st + ln - 1
            if any(not (en < a or st > b) for a, b in avoid[(acc, ctg)]): continue
            sub = seq[st-1:en]
            if sub.upper().count("N") > 0.01 * ln: continue
            nm = f"c3_d{draw_i}_{r['node']}"
            c3_fastas[nm] = sub; c3_m[nm] = (ctg, ln)
            break
print(f"Control C3 (10 draws x 35 non-AMR chromosomal segments): {len(c3_fastas)} segments")

def write_fa(path, d):
    with open(path, "w") as fh:
        for k, v in d.items():
            fh.write(f">{k}\n{v}\n")

ctrl_results = {}
for tag, fdict, mdict in [
    ("ctrl_P1_nonAMR_on_AMR_plasmids", p1_segs, p1_meta),
    ("ctrl_P2_AMRfree_plasmids", p2_segs, p2_meta),
    ("ctrl_C1_nonAMR_chrom_ICE_IME", c1_segs, c1_meta),
    ("ctrl_C2_nonAMR_chrom_RGPs", c2_fastas, c2_m),
    ("ctrl_C3_10draws_chrom_random", c3_fastas, c3_m),
]:
    fp = f"{OUT}/{tag}.fna"
    write_fa(fp, fdict)
    st_, _ = run_plsdb_eval(fp, mdict, tag)
    ctrl_results[tag] = st_
    print("  DONE:", tag, st_["n_ge50"], "/", st_["n"], f"({st_['pct_ge50']}%)")

# Fisher exact comparisons (replicon-stratified!)
p_chrom_vs_ice = stats.fisher_exact([
    [strat_res["chromosome_35"]["unmasked_ge50"], 35 - strat_res["chromosome_35"]["unmasked_ge50"]],
    [ctrl_results["ctrl_C1_nonAMR_chrom_ICE_IME"]["n_ge50"], ctrl_results["ctrl_C1_nonAMR_chrom_ICE_IME"]["n"] - ctrl_results["ctrl_C1_nonAMR_chrom_ICE_IME"]["n_ge50"]]
])[1]
p_chrom_vs_rgp = stats.fisher_exact([
    [strat_res["chromosome_35"]["unmasked_ge50"], 35 - strat_res["chromosome_35"]["unmasked_ge50"]],
    [ctrl_results["ctrl_C2_nonAMR_chrom_RGPs"]["n_ge50"], ctrl_results["ctrl_C2_nonAMR_chrom_RGPs"]["n"] - ctrl_results["ctrl_C2_nonAMR_chrom_RGPs"]["n_ge50"]]
])[1]
p_plas_vs_p2 = stats.fisher_exact([
    [strat_res["plasmid_37"]["unmasked_ge50"], 37 - strat_res["plasmid_37"]["unmasked_ge50"]],
    [ctrl_results["ctrl_P2_AMRfree_plasmids"]["n_ge50"], ctrl_results["ctrl_P2_AMRfree_plasmids"]["n"] - ctrl_results["ctrl_P2_AMRfree_plasmids"]["n_ge50"]]
])[1]

# ============================================================================
# 3. R1-Major 6: IncC Plasmid Community Sensitivity & Conserved-Backbone Separation
# ============================================================================
print("--- [3] R1-Major 6: IncC Mash Threshold, Reference Sensitivity, & AMR-Masked Backbone ---")
pl_nodes = tsv(V + "/03_results/f5net/pl_nodes.tsv")
pl_node_map = {r["node"]: r for r in pl_nodes}
all_pl_names = [r["node"] for r in pl_nodes]
idx_pl = {n: i for i, n in enumerate(all_pl_names)}
N_pl = len(all_pl_names)
D_pl = np.ones((N_pl, N_pl))
for line in open(V + "/03_results/f5net/dist_all.tsv"):
    a, b, d, p, sh = line.rstrip("\n").split("\t")
    if a in idx_pl and b in idx_pl:
        D_pl[idx_pl[a], idx_pl[b]] = float(d)
np.fill_diagonal(D_pl, 0.0)

incc_ours_12 = {r["node"] for r in pl_nodes if r["source"] == "ours" and r["community"] == "1"}
assert len(incc_ours_12) == 12

# A. Intra- vs inter-community edge audit at primary EDGE_D=0.05 (explains modularity=0.029!)
c1_nodes = {r["node"] for r in pl_nodes if r["community"] == "1"}
c1_intra, c1_inter, other_intra = 0, 0, 0
for i in range(N_pl):
    for j in range(i+1, N_pl):
        if D_pl[i, j] <= 0.05:
            a, b = all_pl_names[i], all_pl_names[j]
            in_a, in_b = a in c1_nodes, b in c1_nodes
            if in_a and in_b: c1_intra += 1
            elif in_a != in_b: c1_inter += 1
            else: other_intra += 1

# B. Sensitivity across Mash distance thresholds (0.02 - 0.10)
mash_thr_sens = []
for thr in (0.02, 0.03, 0.04, 0.05, 0.075, 0.10):
    Gr = nx.Graph()
    Gr.add_nodes_from(all_pl_names)
    for i in range(N_pl):
        for j in range(i+1, N_pl):
            if D_pl[i, j] <= thr:
                Gr.add_edge(all_pl_names[i], all_pl_names[j], weight=1.0 - D_pl[i, j])
    comms = nx.community.louvain_communities(Gr, weight="weight", seed=20261001, resolution=1.0)
    mod = float(nx.community.modularity(Gr, comms, weight="weight")) if Gr.number_of_edges() > 0 else 0.0
    # Find communities containing any of the 12 cohort IncC plasmids
    incc_split = []
    for c in comms:
        ov = c & incc_ours_12
        if ov:
            incc_split.append((len(ov), len(c), len({pl_node_map[x]["genus"] for x in c})))
    incc_split.sort(reverse=True)
    # Also connected component containing the 12
    cc_split = sorted([(len(c & incc_ours_12), len(c)) for c in nx.connected_components(Gr) if c & incc_ours_12], reverse=True)
    mash_thr_sens.append(dict(
        mash_threshold=thr, n_edges=Gr.number_of_edges(), n_communities=sum(1 for c in comms if len(c) > 1),
        modularity=round(mod, 4),
        cohort_12_in_largest_incc_comm=incc_split[0][0] if incc_split else 0,
        largest_incc_comm_size=incc_split[0][1] if incc_split else 0,
        largest_incc_comm_genera=incc_split[0][2] if incc_split else 0,
        cohort_12_louvain_split=incc_split,
        cohort_12_connected_comp_split=cc_split,
    ))

# C. Cohort-only (78 plasmids, ZERO reference plasmids!) Mash network
ours_names = [r["node"] for r in pl_nodes if r["source"] == "ours"]
Gr_o = nx.Graph(); Gr_o.add_nodes_from(ours_names)
for i, a in enumerate(ours_names):
    for b in ours_names[i+1:]:
        d = D_pl[idx_pl[a], idx_pl[b]]
        if d <= 0.05:
            Gr_o.add_edge(a, b, weight=1.0 - d)
cc_o = sorted([c for c in nx.connected_components(Gr_o) if len(c) > 1], key=len, reverse=True)
cohort_only_incc = [dict(size=len(c), n_of_12_incc=len(c & incc_ours_12), n_non_incc=len(c - incc_ours_12)) for c in cc_o if c & incc_ours_12]
# Pairwise Mash distance among the 12 cohort IncC plasmids
d12 = [D_pl[idx_pl[a], idx_pl[b]] for i, a in enumerate(sorted(incc_ours_12)) for b in sorted(incc_ours_12)[i+1:]]

# D. Reference-selection cap sensitivity using dist_db.tsv (varying PER_Q and PER_GENUS!)
DBD = "${CONDA_PREFIX:-/opt/conda}/envs/mob_suite/lib/python3.9/site-packages/mob_suite/databases"
refmeta = {r["sample_id"]: r for r in csv.DictReader(open(DBD + "/clusters.txt", encoding="utf-8"), delimiter="\t")}
genus_of_ref = lambda acc: (refmeta.get(acc, {}).get("organism", "unclassified").split() or ["unclassified"])[0]
near_db = collections.defaultdict(list)
for line in open(V + "/03_results/f5net/dist_db.tsv"):
    ref, q, d, p, sh = line.rstrip("\n").split("\t")
    near_db[q].append((float(d), ref))
ref_sens = []
for pq, pg in [(6, 2), (12, 3), (24, 5), (50, 999)]:
    refs_s = set()
    incc_refs_s = set()
    for q in sorted(near_db):
        cnt = collections.Counter(); k = 0
        for d, rf in sorted(near_db[q]):
            g = genus_of_ref(rf)
            if cnt[g] >= pg or rf in refs_s: continue
            cnt[g] += 1; refs_s.add(rf); k += 1
            if q in incc_ours_12: incc_refs_s.add(rf)
            if k >= pq: break
    # check rep types of incc_refs_s
    incc_rep_hits = sum(1 for rf in incc_refs_s if "IncC" in refmeta.get(rf, {}).get("rep_type(s)", ""))
    incc_genera = collections.Counter(genus_of_ref(rf) for rf in incc_refs_s)
    ref_sens.append(dict(
        per_query=pq, per_genus=pg, total_refs=len(refs_s),
        refs_near_12_cohort_incc=len(incc_refs_s),
        refs_typed_IncC=incc_rep_hits,
        n_genera_near_12_incc=len(incc_genera),
        top_genera=incc_genera.most_common(6),
    ))

# E. Conserved IncC Backbone vs Accessory AMR/IS Regions Separation!
# Mask ALL AMR/STRESS/IS/island sequences out of the 156 Community-1 plasmids:
# Step 1: Collect all 72 island sequences + all ISEScan sequences from our cohort (or BLAST our 72 islands + AMR/IS intervals against the 156 IncC plasmids!)
# Even cleaner: run blastn of (a) all 72 resistance islands AND (b) all AMRFinder AMR/STRESS CDS from our 192 genomes AND (c) all ISEScan IS sequences from our 192 genomes against the 156 IncC plasmids, mask every hit (>=85% id, >=200 bp) + 500 bp pad, PLUS for the 12 cohort IncC plasmids also mask their exact annotated AMR/island/IS/integron coordinates!
print("--- [3E] Masking Accessory AMR/Island/IS Regions from 156 IncC Plasmids ---")
all_pl_fa = read_fasta(V + "/03_results/f5net/all.fna")
incc_156_fa = {n: all_pl_fa[n] for n in sorted(c1_nodes) if n in all_pl_fa}
incc_156_path = f"{OUT}/incc_156_raw.fna"
write_fa(incc_156_path, incc_156_fa)

# Build mask library: 72 islands + all IS sequences from our 12 IncC host genomes + all AMR/STRESS regions on our 12 IncC plasmids
mask_lib = {}
for k, v in read_fasta(V + "/03_results/f4net/islands.fna").items():
    mask_lib[f"isl_{k}"] = v
# Also extract all IS elements from the 12 IncC host genomes
incc_host_accs = sorted({pl_node_map[n]["accession"] for n in incc_ours_12})
for acc in incc_host_accs:
    ip = f"{G}/gi/isescan/{acc}/fna/{acc}.fna.tsv"
    if not os.path.exists(ip): continue
    fa_ = get_fa(acc)
    for idx_, r in enumerate(tsv(ip)):
        a_, b_ = sorted((int(r["isBegin"]), int(r["isEnd"])))
        if r["seqID"] in fa_ and b_ - a_ >= 200:
            mask_lib[f"is_{acc}_{idx_}"] = fa_[r["seqID"]][a_-1:b_]
mask_lib_path = f"{OUT}/incc_mask_lib.fna"
write_fa(mask_lib_path, mask_lib)

# BLAST mask_lib against the 156 IncC plasmids
mb_out = subprocess.run(
    [BLASTN, "-query", mask_lib_path, "-subject", incc_156_path, "-evalue", "1e-10", "-dust", "no",
     "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send"],
    capture_output=True, text=True, check=True
).stdout.strip().splitlines()

mask_ivs = collections.defaultdict(list)
for line in mb_out:
    q, s, pid, aln, qs, qe, ss, se = line.split("\t")
    if float(pid) >= 85.0 and int(aln) >= 200:
        a, b = sorted((int(ss), int(se)))
        mask_ivs[s].append((max(1, a - 200), b + 200))

# Also mask exact AMR+island coordinates for the 12 cohort IncC plasmids
for n in incc_ours_12:
    acc = pl_node_map[n]["accession"]
    rep_nm = n[len(acc)+1:]
    for r in arg_ctx:
        if r["accession"] == acc and r["contig"] == rep_nm:
            a, b = sorted((int(r["start"]), int(r["stop"])))
            mask_ivs[n].append((max(1, a - 500), b + 500))
    for r in isl_nodes.values():
        if r["accession"] == acc and r["replicon"] == rep_nm:
            mask_ivs[n].append((max(1, int(r["start"]) - 500), int(r["end"]) + 500))

# Build backbone-only sequences (concatenate unmasked segments separated by 50 Ns so no artificial k-mers cross masked junctions!)
bb_fa = {}
bb_stats = []
for n, seq in incc_156_fa.items():
    L = len(seq)
    m_iv = merged_ivs([(max(1, a), min(L, b)) for a, b in mask_ivs.get(n, [])])
    masked_bp = sum(b - a + 1 for a, b in m_iv)
    keep_chunks = []
    pos = 1
    for a, b in m_iv:
        if a > pos:
            keep_chunks.append(seq[pos-1:a-1])
        pos = b + 1
    if pos <= L:
        keep_chunks.append(seq[pos-1:L])
    bb_seq = ("N" * 50).join(keep_chunks)
    bb_fa[n] = bb_seq
    bb_stats.append((n, L, masked_bp, L - masked_bp, masked_bp / float(L)))

bb_path = f"{OUT}/incc_156_backbone_only.fna"
write_fa(bb_path, bb_fa)
subprocess.run([MASH, "sketch", "-k", "21", "-s", "1000", "-i", "-p", "16", "-o", f"{OUT}/incc_bb", bb_path], check=True, capture_output=True)
bb_dist_path = f"{OUT}/incc_bb_dist.tsv"
with open(bb_dist_path, "w") as fo:
    subprocess.run([MASH, "dist", "-p", "16", f"{OUT}/incc_bb.msh", f"{OUT}/incc_bb.msh"], stdout=fo, check=True)

# Evaluate backbone-only Mash distances among the 156 IncC plasmids AND between the 12 cohort IncC plasmids and other genera!
bb_names = sorted(bb_fa)
bb_idx = {n: i for i, n in enumerate(bb_names)}
D_bb = np.ones((len(bb_names), len(bb_names)))
for line in open(bb_dist_path):
    a, b, d, p, sh = line.rstrip("\n").split("\t")
    D_bb[bb_idx[a], bb_idx[b]] = float(d)
np.fill_diagonal(D_bb, 0.0)

# Check how many of the 156 remain in ONE connected component at Mash <= 0.05 on pure backbone-only sequences!
Gr_bb = nx.Graph(); Gr_bb.add_nodes_from(bb_names)
for i in range(len(bb_names)):
    for j in range(i+1, len(bb_names)):
        if D_bb[i, j] <= 0.05:
            Gr_bb.add_edge(bb_names[i], bb_names[j], weight=1.0 - D_bb[i, j])
cc_bb = sorted([len(c) for c in nx.connected_components(Gr_bb)], reverse=True)

# Pairwise backbone-only distance of the 12 cohort IncC plasmids to (a) other Shewanella IncC and (b) non-Shewanella IncC!
ours_to_ext_raw, ours_to_ext_bb = [], []
for n in sorted(incc_ours_12):
    ext_ns = [x for x in bb_names if pl_node_map[x]["genus"] != "Shewanella"]
    ours_to_ext_raw.append(min(D_pl[idx_pl[n], idx_pl[x]] for x in ext_ns))
    ours_to_ext_bb.append(min(D_bb[bb_idx[n], bb_idx[x]] for x in ext_ns))

# Also verify pairwise BLAST backbone alignment coverage between the 12 cohort IncC backbones and closest non-Shewanella IncC backbones!
ours_bb_path = f"{OUT}/incc_12_ours_bb.fna"
ext_bb_path = f"{OUT}/incc_ext_bb.fna"
write_fa(ours_bb_path, {n: bb_fa[n] for n in sorted(incc_ours_12)})
write_fa(ext_bb_path, {n: bb_fa[n] for n in bb_names if pl_node_map[n]["genus"] != "Shewanella"})
bb_blast = subprocess.run(
    [BLASTN, "-task", "megablast", "-query", ours_bb_path, "-subject", ext_bb_path, "-evalue", "1e-20", "-num_threads", str(THREADS),
     "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send"],
    capture_output=True, text=True, check=True
).stdout.strip().splitlines()
bb_hsp = collections.defaultdict(list)
for line in bb_blast:
    q, s, pid, aln, qs, qe, ss, se = line.split("\t")
    if float(pid) >= 95.0:
        a, b = sorted((int(qs), int(qe)))
        bb_hsp[(q, s)].append((a, b, float(pid), int(aln)))
bb_aln_best = []
for n in sorted(incc_ours_12):
    unm_bp = len(bb_fa[n].replace("N", ""))
    best_c, best_p, best_s = 0.0, 0.0, ""
    for (q, s), hs in bb_hsp.items():
        if q != n: continue
        cv = merged_len([(a, b) for a, b, _, _ in hs]) / float(unm_bp)
        if cv > best_c:
            best_c = cv
            best_p = sum(p * l for _, _, p, l in hs) / float(sum(l for _, _, _, l in hs))
            best_s = s
    bb_aln_best.append(dict(
        cohort_plasmid=n, species=pl_node_map[n]["species"],
        total_bp=len(incc_156_fa[n]), backbone_bp=unm_bp,
        masked_frac=round(1.0 - unm_bp / float(len(incc_156_fa[n])), 3),
        best_ext_backbone_cov=round(best_c, 4), best_ext_backbone_pid=round(best_p, 3),
        best_ext_plasmid=best_s, best_ext_genus=pl_node_map[best_s]["genus"] if best_s else "",
    ))

bb_summary = dict(
    n_incc_plasmids=len(bb_names),
    median_masked_frac_all156=round(float(np.median([x[4] for x in bb_stats])), 3),
    median_backbone_bp_all156=int(np.median([x[3] for x in bb_stats])),
    backbone_only_mash_le005_components=cc_bb,
    backbone_only_max_dist=round(float(D_bb.max()), 5),
    backbone_only_median_dist=round(float(np.median(D_bb[np.triu_indices(len(bb_names), 1)])), 5),
    cohort12_nearest_ext_raw_mash_median=round(float(np.median(ours_to_ext_raw)), 5),
    cohort12_nearest_ext_raw_mash_range=[round(min(ours_to_ext_raw), 5), round(max(ours_to_ext_raw), 5)],
    cohort12_nearest_ext_backbone_mash_median=round(float(np.median(ours_to_ext_bb)), 5),
    cohort12_nearest_ext_backbone_mash_range=[round(min(ours_to_ext_bb), 5), round(max(ours_to_ext_bb), 5)],
    cohort12_backbone_blast_cov_median=round(float(np.median([x["best_ext_backbone_cov"] for x in bb_aln_best])), 4),
    cohort12_backbone_blast_cov_range=[round(min(x["best_ext_backbone_cov"] for x in bb_aln_best), 4), round(max(x["best_ext_backbone_cov"] for x in bb_aln_best), 4)],
    cohort12_backbone_blast_pid_median=round(float(np.median([x["best_ext_backbone_pid"] for x in bb_aln_best])), 3),
    cohort12_backbone_details=bb_aln_best,
)

summary3 = dict(
    R1_M3_R3_M4_replicon_stratified_islands=strat_res,
    R1_M3_representative_boundaries=rep_boundaries,
    R3_M4_background_controls=ctrl_results,
    R3_M4_fisher_tests=dict(
        chrom_islands_vs_nonAMR_chrom_ICE_p=float(p_chrom_vs_ice),
        chrom_islands_vs_nonAMR_chrom_RGP_p=float(p_chrom_vs_rgp),
        plasmid_islands_vs_AMRfree_plasmids_p=float(p_plas_vs_p2),
    ),
    R1_M6_incc_edge_audit=dict(c1_nodes=len(c1_nodes), c1_intra_edges=c1_intra, c1_inter_edges=c1_inter, other_edges=other_intra),
    R1_M6_mash_threshold_sensitivity=mash_thr_sens,
    R1_M6_cohort_only_78_incc=dict(components_with_12_incc=cohort_only_incc, pairwise_mash_12_median=round(float(np.median(d12)), 5), pairwise_mash_12_max=round(max(d12), 5)),
    R1_M6_reference_selection_sensitivity=ref_sens,
    R1_M6_incc_conserved_backbone_vs_accessory=bb_summary,
)

json.dump(summary3, open(OUT + "/rev3_plsdb_and_incc.json", "w"), indent=2, ensure_ascii=False)
print("SAVED:", OUT + "/rev3_plsdb_and_incc.json")
