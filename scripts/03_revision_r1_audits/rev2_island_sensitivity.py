#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part 2 Resistance Island Parameter Sensitivity, Structural Coherence, and Non-Redundant Dominance Audit
Addresses R1-Major 4 and R3-Major 3.
Strictly read-only on ${SHEWANELLA_DATA_DIR:-./data}; writes only to antigravity_projects/shewanella_global/02_analysis/rev2/.
"""
import collections, csv, json, os, subprocess, sys
import numpy as np
import networkx as nx

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = "${SHEWANELLA_R1_DIR:-./r1_work}/02_analysis/rev2"
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, V + "/05_scripts")
from ctxlib import tsv, load_replicons

BLASTN = "${CONDA_PREFIX:-/opt/conda}/bin/blastn"
SEED = 20261001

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

def merged_len(ivs):
    if not ivs: return 0
    ivs = sorted(ivs)
    tot, cs, ce = 0, None, None
    for a, b in ivs:
        if ce is None or a > ce + 1:
            if ce is not None: tot += ce - cs + 1
            cs, ce = a, b
        else:
            ce = max(ce, b)
    return tot + (ce - cs + 1 if ce is not None else 0)

def ari_score(labels_a, labels_b):
    # Pure numpy Adjusted Rand Index (no sklearn dependency needed)
    assert len(labels_a) == len(labels_b)
    n = len(labels_a)
    ua = {v: i for i, v in enumerate(sorted(set(labels_a)))}
    ub = {v: i for i, v in enumerate(sorted(set(labels_b)))}
    C = np.zeros((len(ua), len(ub)), dtype=np.int64)
    for a, b in zip(labels_a, labels_b):
        C[ua[a], ub[b]] += 1
    c2 = lambda x: x * (x - 1) // 2
    sum_comb = int(c2(C).sum())
    sum_a = int(c2(C.sum(axis=1)).sum())
    sum_b = int(c2(C.sum(axis=0)).sum())
    tot = c2(n)
    if tot == 0: return 1.0
    exp_idx = (sum_a * sum_b) / float(tot)
    max_idx = 0.5 * (sum_a + sum_b)
    if max_idx == exp_idx: return 1.0
    return float((sum_comb - exp_idx) / (max_idx - exp_idx))

def cluster_graph(ids, edges, resolution=1.0, seed=SEED):
    Gr = nx.Graph()
    Gr.add_nodes_from(ids)
    for a, b, w in edges:
        Gr.add_edge(a, b, weight=w)
    comms = nx.community.louvain_communities(Gr, weight="weight", seed=seed, resolution=resolution)
    comms = sorted([sorted(c) for c in comms], key=lambda c: (-len(c), c[0]))
    cid = {}
    k = 0
    for c in comms:
        if len(c) == 1:
            cid[c[0]] = 0
        else:
            k += 1
            for n_ in c:
                cid[n_] = k
    mod = float(nx.community.modularity(Gr, comms, weight="weight")) if Gr.number_of_edges() > 0 else 0.0
    return cid, k, comms, mod, Gr

qc = {r["accession"]: r for r in tsv(G + "/backbone/cohort_qc.tsv")}
arg_ctx = tsv(V + "/03_results/f4ctx/arg_context.tsv")
oth = [a for a in arg_ctx if a["group"] == "other AMR"]
assert len(oth) == 340
isl_orig = tsv(V + "/03_results/f4ctx/islands/islands.tsv")
nodes_orig = tsv(V + "/03_results/f4net/isl_nodes.tsv")
node_map = {r["node"]: r for r in nodes_orig}
isl_meta = {f"isl{int(r['island'])}": r for r in isl_orig}
ids72 = sorted(node_map, key=lambda x: int(x[3:]))
orig_cid = {r["node"]: int(r["community"]) for r in nodes_orig}
orig_labels72 = [orig_cid[n] for n in ids72]

# Load all-vs-all BLAST raw for the 72 primary islands (rerun with MINID=90 to test 90/95/98!)
fna72 = V + "/03_results/f4net/islands.fna"
seqs72 = read_fasta(fna72)
ilen72 = {k: len(v) for k, v in seqs72.items()}

blast72_out = subprocess.run(
    [BLASTN, "-query", fna72, "-subject", fna72, "-evalue", "1e-10", "-dust", "no", "-max_hsps", "200",
     "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send"],
    capture_output=True, text=True, check=True
).stdout.strip().splitlines()

def build_pairs_from_blast(lines, id_list, len_map, minid=95.0, minlen=300):
    qi = collections.defaultdict(list)
    for line in lines:
        q, s, pid, aln, qs, qe, ss, se = line.split("\t")
        if q == s or float(pid) < minid or int(aln) < minlen:
            continue
        a, b = sorted((int(qs), int(qe)))
        qi[(q, s)].append((a, b))
    share = {k: merged_len(v) for k, v in qi.items()}
    pairs = []
    for i, a in enumerate(id_list):
        for b in id_list[i+1:]:
            x = min(share.get((a, b), 0), len_map[a])
            y = min(share.get((b, a), 0), len_map[b])
            sh_max = max(x, y)
            sh_short = x if len_map[a] <= len_map[b] else y
            sh_min = min(x, y)
            if sh_max > 0:
                short_l = float(min(len_map[a], len_map[b]))
                long_l = float(max(len_map[a], len_map[b]))
                jacc = sh_min / float(len_map[a] + len_map[b] - sh_min) if (len_map[a] + len_map[b] - sh_min) > 0 else 0.0
                pairs.append(dict(
                    a=a, b=b, sh_max=sh_max, sh_short=sh_short,
                    frac_max=sh_max / short_l, frac_short=sh_short / short_l,
                    frac_long=sh_short / long_l, jaccard=jacc
                ))
    return pairs

# ============================================================================
# A. Sensitivity to Similarity, Edge, Weight, Resolution, and Seed on the 72 Primary Islands
# ============================================================================
print("--- [A] Clustering & Similarity Parameter Sensitivity on 72 Islands ---")
param_grid_results = []
configs = [
    ("Primary (id>=95, >=1.5kb, max_dir/short, res=1.0)", 95.0, 300, 1500, 0.0, "frac_max", 1.0),
    ("Strict shorter-seq denom (id>=95, >=1.5kb, short_dir/short)", 95.0, 300, 1500, 0.0, "frac_short", 1.0),
    ("Symmetric Jaccard weight (id>=95, >=1.5kb)", 95.0, 300, 1500, 0.0, "jaccard", 1.0),
    ("Identity >=90% (len>=1.5kb)", 90.0, 300, 1500, 0.0, "frac_short", 1.0),
    ("Identity >=98% (len>=1.5kb)", 98.0, 300, 1500, 0.0, "frac_short", 1.0),
    ("Edge >=1.0 kb (id>=95)", 95.0, 300, 1000, 0.0, "frac_short", 1.0),
    ("Edge >=2.5 kb (id>=95)", 95.0, 300, 2500, 0.0, "frac_short", 1.0),
    ("Edge >=5.0 kb (id>=95)", 95.0, 300, 5000, 0.0, "frac_short", 1.0),
    ("Coverage >=10% of shorter island (>=1.5kb)", 95.0, 300, 1500, 0.10, "frac_short", 1.0),
    ("Coverage >=20% of shorter island (>=1.5kb)", 95.0, 300, 1500, 0.20, "frac_short", 1.0),
    ("Coverage >=30% of shorter island (>=1.5kb)", 95.0, 300, 1500, 0.30, "frac_short", 1.0),
    ("Coverage >=50% of shorter island (>=1.5kb)", 95.0, 300, 1500, 0.50, "frac_short", 1.0),
    ("Louvain resolution=0.5", 95.0, 300, 1500, 0.0, "frac_max", 0.5),
    ("Louvain resolution=0.75", 95.0, 300, 1500, 0.0, "frac_max", 0.75),
    ("Louvain resolution=1.25", 95.0, 300, 1500, 0.0, "frac_max", 1.25),
    ("Louvain resolution=1.5", 95.0, 300, 1500, 0.0, "frac_max", 1.5),
]

pairs_cache = {}
for label, mid, mlen, ebp, fmin, wkey, res_ in configs:
    if (mid, mlen) not in pairs_cache:
        pairs_cache[(mid, mlen)] = build_pairs_from_blast(blast72_out, ids72, ilen72, mid, mlen)
    ps = pairs_cache[(mid, mlen)]
    edges = []
    for p in ps:
        sh_val = p["sh_max"] if wkey == "frac_max" else p["sh_short"]
        fr_val = p["frac_max"] if wkey == "frac_max" else p["frac_short"]
        if sh_val >= ebp and fr_val >= fmin:
            edges.append((p["a"], p["b"], p[wkey]))
    cid, k, comms, mod, Gr = cluster_graph(ids72, edges, resolution=res_, seed=SEED)
    # Count islands and CDS in top 2 families (by island count, and by CDS count)
    fam_isl = collections.Counter(cid[n] for n in ids72 if cid[n] > 0)
    fam_cds = collections.Counter()
    for n in ids72:
        if cid[n] > 0:
            fam_cds[cid[n]] += int(node_map[n]["n_arg"])
    top2_by_isl = [f for f, _ in fam_isl.most_common(2)]
    top2_isl_n = sum(fam_isl[f] for f in top2_by_isl)
    top2_cds_n = sum(fam_cds[f] for f in top2_by_isl)
    n_sing = sum(1 for n in ids72 if cid[n] == 0)
    ari = ari_score(orig_labels72, [cid[n] for n in ids72])
    # Also check how many of original 53 Family 1+2 islands stay in top-2 families
    orig_f12_in_top2 = sum(1 for n in ids72 if orig_cid[n] in (1, 2) and cid[n] in top2_by_isl)
    param_grid_results.append(dict(
        setting=label, n_edges=len(edges), n_families=k, n_singletons=n_sing,
        modularity=round(mod, 4), top2_islands=top2_isl_n, top2_cds=top2_cds_n,
        top2_cds_pct=round(100*top2_cds_n/340, 1), ari_vs_primary=round(ari, 4),
        orig_f12_retained_in_top2=f"{orig_f12_in_top2}/53",
        fam_sizes=[len(c) for c in comms if len(c) > 1][:6]
    ))

# Seed stability across 50 random seeds for primary graph
ps95 = pairs_cache[(95.0, 300)]
edges_prim = [(p["a"], p["b"], p["frac_max"]) for p in ps95 if p["sh_max"] >= 1500]
seed_aris = []
seed_identical = 0
for s_i in range(50):
    cid_s, _, _, _, _ = cluster_graph(ids72, edges_prim, resolution=1.0, seed=1000 + s_i)
    a_ = ari_score(orig_labels72, [cid_s[n] for n in ids72])
    seed_aris.append(a_)
    if a_ > 0.999999:
        seed_identical += 1

# ============================================================================
# B. Masked-Sequence Clustering (Cluster 72 Islands AFTER Masking IS/intI/qacE/sul1!)
# ============================================================================
print("--- [B] Masked-Sequence Island Clustering ---")
# Use the exact masked_islands.fna from 03_results/f4net/masked/masked_islands.fna!
mfna = V + "/03_results/f4net/masked/masked_islands.fna"
fmap_rows = tsv(V + "/03_results/f4net/masked/frag_map.tsv") if os.path.exists(V + "/03_results/f4net/masked/frag_map.tsv") else []
isl_masked_tab = {r["node"]: r for r in tsv(V + "/03_results/f4net/masked/isl_masked.tsv")}
# Read masked fragment headers to map fragment -> island
mseqs = read_fasta(mfna)
frag2isl = {}
for k_ in mseqs:
    # format usually isl0_f1 or similar; check first few
    isl_k = k_.split("_")[0]
    frag2isl[k_] = isl_k
print("masked frags:", len(mseqs), "sample keys:", list(mseqs.keys())[:5])

m_blast = subprocess.run(
    [BLASTN, "-query", mfna, "-subject", mfna, "-evalue", "1e-10", "-dust", "no", "-max_hsps", "200",
     "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send"],
    capture_output=True, text=True, check=True
).stdout.strip().splitlines()

# Aggregate masked hits at island level (per fragment coords shifted by fragment offset)
frag_off = {}
cur_off = collections.defaultdict(int)
for k_ in sorted(mseqs):
    ik = frag2isl[k_]
    frag_off[k_] = cur_off[ik]
    cur_off[ik] += len(mseqs[k_]) + 100  # non-overlapping pseudo-coords
m_unm_len = {ik: int(isl_masked_tab[ik]["unmasked_bp"]) for ik in ids72}

m_qi = collections.defaultdict(list)
for line in m_blast:
    q, s, pid, aln, qs, qe, ss, se = line.split("\t")
    iq, is_ = frag2isl[q], frag2isl[s]
    if iq == is_ or float(pid) < 95.0 or int(aln) < 300:
        continue
    a, b = sorted((int(qs), int(qe)))
    m_qi[(iq, is_)].append((a + frag_off[q], b + frag_off[q]))
m_share = {k: merged_len(v) for k, v in m_qi.items()}
m_edges_1500, m_edges_1000 = [], []
for i, a in enumerate(ids72):
    for b in ids72[i+1:]:
        la, lb = max(1, m_unm_len[a]), max(1, m_unm_len[b])
        x = min(m_share.get((a, b), 0), la)
        y = min(m_share.get((b, a), 0), lb)
        sh = x if la <= lb else y
        if sh >= 1000:
            m_edges_1000.append((a, b, sh / float(min(la, lb))))
        if sh >= 1500:
            m_edges_1500.append((a, b, sh / float(min(la, lb))))

cid_m15, k_m15, comms_m15, mod_m15, _ = cluster_graph(ids72, m_edges_1500, resolution=1.0, seed=SEED)
cid_m10, k_m10, comms_m10, mod_m10, _ = cluster_graph(ids72, m_edges_1000, resolution=1.0, seed=SEED)
# Cross-tab original Family 1 & 2 vs masked clusters
f1_in_m15 = collections.Counter(cid_m15[n] for n in ids72 if orig_cid[n] == 1)
f2_in_m15 = collections.Counter(cid_m15[n] for n in ids72 if orig_cid[n] == 2)
f1_in_m10 = collections.Counter(cid_m10[n] for n in ids72 if orig_cid[n] == 1)
f2_in_m10 = collections.Counter(cid_m10[n] for n in ids72 if orig_cid[n] == 2)
# Check how many edges cross between orig Family 1 and orig Family 2 BEFORE vs AFTER masking!
unm_f1_f2_edges = sum(1 for a, b, _ in edges_prim if {orig_cid[a], orig_cid[b]} == {1, 2})
unm_f1_in_edges = sum(1 for a, b, _ in edges_prim if orig_cid[a] == 1 and orig_cid[b] == 1)
unm_f2_in_edges = sum(1 for a, b, _ in edges_prim if orig_cid[a] == 2 and orig_cid[b] == 2)
m15_f1_f2_edges = sum(1 for a, b, _ in m_edges_1500 if {orig_cid[a], orig_cid[b]} == {1, 2})
m15_f1_in_edges = sum(1 for a, b, _ in m_edges_1500 if orig_cid[a] == 1 and orig_cid[b] == 1)
m15_f2_in_edges = sum(1 for a, b, _ in m_edges_1500 if orig_cid[a] == 2 and orig_cid[b] == 2)

masked_clustering = dict(
    edge_1500bp=dict(n_edges=len(m_edges_1500), n_families=k_m15, n_singletons=sum(1 for n in ids72 if cid_m15[n] == 0),
                     modularity=round(mod_m15, 4), ari_vs_primary=round(ari_score(orig_labels72, [cid_m15[n] for n in ids72]), 4),
                     orig_F1_distribution=dict(f1_in_m15), orig_F2_distribution=dict(f2_in_m15),
                     f1_internal_edges=m15_f1_in_edges, f2_internal_edges=m15_f2_in_edges, f1_f2_cross_edges=m15_f1_f2_edges),
    edge_1000bp=dict(n_edges=len(m_edges_1000), n_families=k_m10, n_singletons=sum(1 for n in ids72 if cid_m10[n] == 0),
                     modularity=round(mod_m10, 4), ari_vs_primary=round(ari_score(orig_labels72, [cid_m10[n] for n in ids72]), 4),
                     orig_F1_distribution=dict(f1_in_m10), orig_F2_distribution=dict(f2_in_m10)),
    unmasked_edge_breakdown=dict(f1_internal=unm_f1_in_edges, f2_internal=unm_f2_in_edges, f1_f2_cross=unm_f1_f2_edges),
)

# ============================================================================
# C. Distance Threshold Sensitivity (5 kb, 10 kb, 15 kb, 20 kb, 25 kb)
# ============================================================================
print("--- [C] Island Inter-Gene Distance Threshold Sensitivity (5-25 kb) ---")
accs_oth = sorted({a["accession"] for a in oth})
rep_info = load_replicons(accs_oth)
fa_cache = {acc: read_fasta(f"{G}/gi/fna/{acc}.fna") for acc in accs_oth}
by_rep_oth = collections.defaultdict(list)
for a in oth:
    by_rep_oth[(a["accession"], a["contig"])].append(a)

gap_results = []
for gap_bp in (5000, 10000, 15000, 20000, 25000):
    isls_g = []
    for (acc, ctg), lst in sorted(by_rep_oth.items()):
        lst_s = sorted(lst, key=lambda x: int(x["start"]))
        cur = [lst_s[0]]
        for x in lst_s[1:]:
            if int(x["start"]) - int(cur[-1]["stop"]) <= gap_bp:
                cur.append(x)
            else:
                isls_g.append((acc, ctg, cur))
                cur = [x]
        isls_g.append((acc, ctg, cur))
    # extract sequences (±4 kb from ARG span, matching islands.fna = ±3kb + ±1kb)
    g_fna = f"{OUT}/islands_gap{gap_bp}.fna"
    g_lens = {}
    g_narg = {}
    g_bp = {}
    g_cds_ids = {}
    with open(g_fna, "w") as fh:
        for idx_, (acc, ctg, lst) in enumerate(isls_g):
            L, loc = rep_info[(acc, ctg)]
            lo = max(1, int(lst[0]["start"]) - 4000)
            hi = min(L, int(lst[-1]["stop"]) + 4000)
            sq = fa_cache[acc][ctg][lo-1:hi]
            nid = f"g{idx_}"
            g_lens[nid] = len(sq)
            g_narg[nid] = len(lst)
            g_bp[nid] = qc[acc]["bioproject"]
            g_cds_ids[nid] = [(acc, ctg, int(x["start"]), int(x["stop"])) for x in lst]
            fh.write(f">{nid}\n{sq}\n")
    g_ids = list(g_lens.keys())
    bo = subprocess.run(
        [BLASTN, "-query", g_fna, "-subject", g_fna, "-evalue", "1e-10", "-dust", "no", "-max_hsps", "200",
         "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send"],
        capture_output=True, text=True, check=True
    ).stdout.strip().splitlines()
    ps_g = build_pairs_from_blast(bo, g_ids, g_lens, 95.0, 300)
    ed_g = [(p["a"], p["b"], p["frac_max"]) for p in ps_g if p["sh_max"] >= 1500]
    cid_g, k_g, comms_g, mod_g, _ = cluster_graph(g_ids, ed_g, resolution=1.0, seed=SEED)
    # CDS-level ARI against 10 kb primary!
    cds_to_orig = {}
    for nid72 in ids72:
        r_ = isl_meta[nid72]
        # map each CDS in oth to its primary island community
    # Build exact CDS -> primary community map
    orig_cds_comm = {}
    for x in oth:
        key_ = (x["accession"], x["contig"], int(x["start"]), int(x["stop"]))
        for nid72 in ids72:
            r_ = isl_meta[nid72]
            if r_["accession"] == x["accession"] and r_["replicon"] == x["contig"] and int(r_["start"]) <= int(x["stop"]) and int(r_["end"]) >= int(x["start"]):
                orig_cds_comm[key_] = orig_cid[nid72]
                break
    gap_cds_comm = {}
    for nid, clist in g_cds_ids.items():
        for ck in clist:
            gap_cds_comm[ck] = cid_g[nid]
    all_ck = sorted(orig_cds_comm)
    cds_ari = ari_score([orig_cds_comm[ck] for ck in all_ck], [gap_cds_comm[ck] for ck in all_ck])

    # Top 2 families by island count & by CDS count
    f_isl = collections.Counter(cid_g[n] for n in g_ids if cid_g[n] > 0)
    f_cds = collections.Counter()
    f_bps = collections.defaultdict(set)
    for n in g_ids:
        if cid_g[n] > 0:
            f_cds[cid_g[n]] += g_narg[n]
            f_bps[cid_g[n]].add(g_bp[n])
    top2_f = [f for f, _ in f_isl.most_common(2)]
    top2_cds_f = [f for f, _ in f_cds.most_common(2)]
    gap_results.append(dict(
        gap_kb=gap_bp // 1000, n_islands=len(g_ids), n_families=k_g,
        n_singletons=sum(1 for n in g_ids if cid_g[n] == 0),
        modularity=round(mod_g, 4),
        top2_by_islands=sum(f_isl[f] for f in top2_f),
        top2_by_islands_cds=sum(f_cds[f] for f in top2_f),
        top2_by_islands_cds_pct=round(100*sum(f_cds[f] for f in top2_f)/340, 1),
        top2_by_cds=sum(f_cds[f] for f in top2_cds_f),
        top2_by_cds_pct=round(100*sum(f_cds[f] for f in top2_cds_f)/340, 1),
        top2_distinct_bioprojects=len(set().union(*(f_bps[f] for f in top2_f))),
        cds_level_ari_vs_10kb=round(cds_ari, 4),
        fam_sizes=[len(c) for c in comms_g if len(c) > 1][:6]
    ))

# ============================================================================
# D. Non-Redundant Structure, BioProject-Level Dominance, & Structural Coherence (Primary 72 Islands)
# ============================================================================
print("--- [D] Non-Redundant Dominance & Structural Coherence ---")
# Check every family's unique structures, BioProjects, species, replicons, and within- vs between-family similarity
pair_lookup = {}
for p in ps95:
    pair_lookup[(p["a"], p["b"])] = p
    pair_lookup[(p["b"], p["a"])] = p

fam_detail = {}
all_bps_72 = {qc[r["accession"]]["bioproject"] for r in nodes_orig}
all_sv_72 = {isl_meta[r["node"]]["signature"] for r in nodes_orig}
all_bp_sv_72 = {(qc[r["accession"]]["bioproject"], isl_meta[r["node"]]["signature"]) for r in nodes_orig}

for f_id in sorted(set(orig_cid.values())):
    mems = [n for n in ids72 if orig_cid[n] == f_id]
    svs = {isl_meta[n]["signature"] for n in mems}
    bps = {qc[node_map[n]["accession"]]["bioproject"] for n in mems}
    bp_sv = {(qc[node_map[n]["accession"]]["bioproject"], isl_meta[n]["signature"]) for n in mems}
    sps = {node_map[n]["species"] for n in mems}
    locs = collections.Counter(node_map[n]["location"] for n in mems)
    cds_n = sum(int(node_map[n]["n_arg"]) for n in mems)
    # Within-family pairwise stats
    w_sh, w_fr, w_conn = [], [], 0
    w_tot_pairs = len(mems) * (len(mems) - 1) // 2
    for i, a in enumerate(mems):
        for b in mems[i+1:]:
            p = pair_lookup.get((a, b))
            if p and p["sh_max"] >= 1500:
                w_conn += 1
                w_sh.append(p["sh_short"])
                w_fr.append(p["frac_short"])
    # Between-family edges (to any other family)
    b_conn, b_sh, b_fr = 0, [], []
    for a in mems:
        for b in ids72:
            if orig_cid[b] != f_id:
                p = pair_lookup.get((a, b))
                if p and p["sh_max"] >= 1500:
                    b_conn += 1
                    b_sh.append(p["sh_short"])
                    b_fr.append(p["frac_short"])
    # Core gene presence across members
    gene_counts = collections.Counter()
    for n in mems:
        for g in set(node_map[n]["genes"].split(";")):
            gene_counts[g] += 1
    intI_n = sum(int(node_map[n]["has_intI"]) for n in mems)
    fam_detail[f"family_{f_id}" if f_id > 0 else "singletons"] = dict(
        n_islands=len(mems), n_cds=cds_n,
        n_unique_structures=len(svs), n_bioprojects=len(bps), n_bp_x_structure_units=len(bp_sv),
        n_species=len(sps), locations=dict(locs), has_intI_islands=intI_n,
        within_pair_density=round(w_conn / w_tot_pairs, 3) if w_tot_pairs else None,
        within_connected_median_shared_bp=int(np.median(w_sh)) if w_sh else None,
        within_connected_median_frac_short=round(float(np.median(w_fr)), 3) if w_fr else None,
        between_edges_count=b_conn,
        between_connected_median_shared_bp=int(np.median(b_sh)) if b_sh else None,
        between_connected_median_frac_short=round(float(np.median(b_fr)), 3) if b_fr else None,
        top_genes=gene_counts.most_common(8),
    )

# Combined Families 1+2 non-redundant dominance
f12_mems = [n for n in ids72 if orig_cid[n] in (1, 2)]
f12_svs = {isl_meta[n]["signature"] for n in f12_mems}
f12_bps = {qc[node_map[n]["accession"]]["bioproject"] for n in f12_mems}
f12_bp_sv = {(qc[node_map[n]["accession"]]["bioproject"], isl_meta[n]["signature"]) for n in f12_mems}
# Deduplicated CDS count (1 representative island per BioProject x structure!)
seen_bpsv = set()
dedup_tot_cds, dedup_f12_cds, dedup_tot_isl, dedup_f12_isl = 0, 0, 0, 0
for n in ids72:
    k_ = (qc[node_map[n]["accession"]]["bioproject"], isl_meta[n]["signature"])
    if k_ in seen_bpsv: continue
    seen_bpsv.add(k_)
    dedup_tot_isl += 1
    dedup_tot_cds += int(node_map[n]["n_arg"])
    if orig_cid[n] in (1, 2):
        dedup_f12_isl += 1
        dedup_f12_cds += int(node_map[n]["n_arg"])

# Also check pairwise gene-set Jaccard within vs between Families 1 and 2
def jacc_set(s1, s2): return len(s1 & s2) / float(len(s1 | s2)) if (s1 | s2) else 0.0
gsets = {n: set(node_map[n]["genes"].split(";")) for n in ids72}
f1_m = [n for n in ids72 if orig_cid[n] == 1]
f2_m = [n for n in ids72 if orig_cid[n] == 2]
j_f1 = [jacc_set(gsets[a], gsets[b]) for i, a in enumerate(f1_m) for b in f1_m[i+1:]]
j_f2 = [jacc_set(gsets[a], gsets[b]) for i, a in enumerate(f2_m) for b in f2_m[i+1:]]
j_12 = [jacc_set(gsets[a], gsets[b]) for a in f1_m for b in f2_m]

summary2 = dict(
    param_sensitivity_72=param_grid_results,
    louvain_50seed_stability=dict(n_seeds=50, n_exact_identical=seed_identical, min_ari=round(min(seed_aris), 4), median_ari=round(float(np.median(seed_aris)), 4)),
    masked_sequence_clustering=masked_clustering,
    distance_threshold_sensitivity=gap_results,
    non_redundant_dominance=dict(
        total_72_islands=72, total_unique_structures=len(all_sv_72), total_bioprojects=len(all_bps_72), total_bp_x_sv=len(all_bp_sv_72),
        fam12_islands=f"{len(f12_mems)}/72 ({100*len(f12_mems)/72:.1f}%)",
        fam12_unique_structures=f"{len(f12_svs)}/{len(all_sv_72)} ({100*len(f12_svs)/len(all_sv_72):.1f}%)",
        fam12_bioprojects=f"{len(f12_bps)}/{len(all_bps_72)} ({100*len(f12_bps)/len(all_bps_72):.1f}%)",
        fam12_bp_x_sv_units=f"{len(f12_bp_sv)}/{len(all_bp_sv_72)} ({100*len(f12_bp_sv)/len(all_bp_sv_72):.1f}%)",
        dedup_bp_x_sv_cds=f"{dedup_f12_cds}/{dedup_tot_cds} ({100*dedup_f12_cds/dedup_tot_cds:.1f}%)",
        gene_jaccard_within_f1_median=round(float(np.median(j_f1)), 3),
        gene_jaccard_within_f2_median=round(float(np.median(j_f2)), 3),
        gene_jaccard_between_f1_f2_median=round(float(np.median(j_12)), 3),
    ),
    family_details=fam_detail,
)

json.dump(summary2, open(OUT + "/rev2_island_sensitivity.json", "w"), indent=2, ensure_ascii=False)
print("SAVED:", OUT + "/rev2_island_sensitivity.json")
