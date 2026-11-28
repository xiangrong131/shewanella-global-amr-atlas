#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
座位基因树 vs 宿主树(共系统发育): OXA 基因与它两侧的核心基因是否同样紧跟宿主树?
INPUT : 03_results/f3locus/{states.tsv, windows/windows.tsv, windows/window_map.tsv, windows/bakta/win.tsv, windows/ids.fna} · 03_results/f3locus/sv/sv_windows.tsv
        · 03_results/phylo_cohort/cohort.treefile(宿主树: 1,319 个 PASS 基因组) · mafft · VeryFastTree
OUTPUT: 03_results/f3cophylo/{genes/<gene>.fna|.aln|.tree, gene_congruence.tsv, nn_discordance.tsv, cophylo_summary.json}

为什么要有(独立审阅 #3/#15): F2 c 只给了 OXA 蛋白距离对宿主距离的一个相关(0.94 / 谱系内 0.61), 没有对照 —— 「0.61」是高还是低, 得有同一批基因组里**别的基因**作参照:
座位两侧的核心基因(gshB · rsmE · endA · sprT · pcp · 调控因子)与 OXA 同在一个窗口里、同样的基因组, 它们是垂直遗传的核心基因, 给出「垂直遗传该有的相关」。
如果 OXA 的相关明显低于它两侧的核心基因, 就是 OXA(而非整段座位)在物种之间被交换过。

做法: 每个窗口里按产物名取座位基因的核苷酸序列(窗口序列已按座位朝向统一; '-' 链的取反向互补), 只留该基因完整的窗口(长度在中位数 ±20% 内), 逐基因 mafft(--auto) + VeryFastTree(GTR+Γ) 建基因树。
共同集合 = 同时有 OXA 与全部核心基因的窗口, 每个基因都在同一批 tip 上比(配对)。
指标 ① 全部 tip 对的 patristic 距离: 宿主树 vs 基因树的 Spearman ρ(另给 SUB 个 tip 的子样本范围, 看基因间的差别是不是抽样噪声); ② 最近邻不一致: 每个 tip 在基因树里的最近邻(距离 0 时取全部并列者)
是否至少有一个同种 —— 全是别的种者 = 不一致(转移/重组的候选, 也可能是物种界定的边缘), 并给『只有该基因不一致、其余 6 个基因都一致』的窗口数。
不用「同物种内的 ρ」: 同种基因组的基因序列大多逐碱基相同, 距离大量并列, 同种内秩相关对任何基因都不可靠(实测 pcp 这样的核心基因同种内 ρ 也 ≈ 随机置换的值)。
只用有命名物种的窗口(未定种不是一个物种)。
"""
import collections, csv, json, os, re, subprocess, sys
import numpy as np
from scipy.stats import spearmanr
from ete3 import Tree

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
L = V + "/03_results/f3locus"
W = L + "/windows"
OUT = V + "/03_results/f3cophylo"
HOST = os.environ.get("HOST_TREE", V + "/03_results/phylo_cohort/cohort.treefile")
MAFFT = "${CONDA_PREFIX:-/opt/conda}/bin/mafft"
VFT = "${CONDA_PREFIX:-/opt/conda}/envs/gubbins/bin/VeryFastTree"
SEED, NPERM = 20261001, 999
GENES = ["gshB", "rsmE", "endA", "sprT", "pcp", "OXA", "regulator"]
os.makedirs(OUT + "/genes", exist_ok=True)
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def rc(s):
    return s.translate(COMP)[::-1]


def clean(n):
    for suf in (".fna.gz", ".fna", ".gz"):
        if n.endswith(suf):
            n = n[:-len(suf)]
    return n[3:] if n.startswith("u__") else n


meta = {m["window"]: m for m in tsv(W + "/windows.tsv")}
wmap = [l.rstrip("\n").split("\t") for l in open(W + "/window_map.tsv")][1:]
win2wid = {b: a for a, b in wmap}
states = {s["accession"]: s for s in tsv(L + "/states.tsv")}
sw = {r["window"]: r for r in tsv(L + "/sv/sv_windows.tsv")}
qc = {r["accession"]: r for r in tsv(G + "/backbone/cohort_qc.tsv")}
seqs, name, buf = {}, None, []
for line in open(W + "/ids.fna"):
    if line.startswith(">"):
        if name:
            seqs[name] = "".join(buf)
        name, buf = line[1:].split()[0], []
    else:
        buf.append(line.strip())
seqs[name] = "".join(buf)
feats = collections.defaultdict(list)
for line in open(W + "/bakta/win.tsv"):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 8:
        continue
    sq, typ, st, en, strand, lt, gene, prod = f[:8]
    feats["W%04d" % int(sq.split("_")[1])].append(dict(st=int(st), en=int(en), strand=strand, typ=typ, gene=gene, prod=prod))
BACK = [("gshB", re.compile(r"Glutathione synthetase", re.I)), ("rsmE", re.compile(r"small subunit methyltransferase E", re.I)),
        ("endA", re.compile(r"deoxyribonuclease", re.I)), ("sprT", re.compile(r"\bSprT\b", re.I))]       # 与 prep_locus_sv.py 的 BACK 同一组规则; pcp 与调控因子用锚点区间判(见下)
gseq = {g: {} for g in GENES}                                # gene -> {accession: seq}
for win, m in meta.items():
    wid = win2wid[win]
    s = states[m["accession"]]
    a2, b2, orient = int(m["lo"]), int(m["hi"]), m["orient"]
    tow = (lambda p: p - a2 + 1) if orient == "+" else (lambda p: b2 - p + 1)
    if not (s["pcp_lo"] and s["reg_lo"]):
        continue
    pcp = sorted([tow(int(s["pcp_lo"])), tow(int(s["pcp_hi"]))])
    reg = sorted([tow(int(s["reg_lo"])), tow(int(s["reg_hi"]))])
    oxa = sorted([tow(int(s["oxa_lo"])), tow(int(s["oxa_hi"]))]) if s["oxa_lo"] else None
    wseq = seqs[wid]
    found = {}
    for f in feats[wid]:
        if f["typ"] != "cds":
            continue
        for nm, rx in BACK:
            if rx.search(f["prod"]) and nm not in found:
                found[nm] = f
        if abs(f["st"] - pcp[0]) < 40 and abs(f["en"] - pcp[1]) < 100:
            found["pcp"] = f
        if abs(f["st"] - reg[0]) < 40 and abs(f["en"] - reg[1]) < 100:
            found["regulator"] = f
        if oxa and "beta-lactamase" in f["prod"] and min(f["en"], oxa[1]) - max(f["st"], oxa[0]) > 0.5 * (f["en"] - f["st"]):
            found["OXA"] = f
    for g, f in found.items():
        sq = wseq[f["st"] - 1:f["en"]]
        sq = rc(sq) if f["strand"] == "-" else sq
        gseq[g][m["accession"]] = sq.upper()
# 完整基因: 长度在中位数 ±20%, 且不含 N
for g in GENES:
    lens = [len(v) for v in gseq[g].values()]
    med = float(np.median(lens))
    gseq[g] = {a: v for a, v in gseq[g].items() if abs(len(v) - med) <= 0.2 * med and "N" not in v}
    print(g, len(gseq[g]), "median len", int(med))
common = sorted(set.intersection(*[set(gseq[g]) for g in GENES]))
print("同时有全部座位基因的基因组(窗口): %d" % len(common))
host = Tree(HOST, format=1)
for lf in host:
    lf.name = clean(lf.name)
hl = set(host.get_leaf_names())
common = [a for a in common if a in hl]
print("且在宿主树上: %d" % len(common))
gene_trees = {}
for g in GENES:
    fa = "%s/genes/%s.fna" % (OUT, g)
    with open(fa, "w") as fh:
        for a in common:
            fh.write(">%s\n%s\n" % (a, gseq[g][a]))
    aln, tre = "%s/genes/%s.aln" % (OUT, g), "%s/genes/%s.tree" % (OUT, g)
    if not os.path.exists(tre):
        with open(aln, "w") as fo:
            subprocess.run([MAFFT, "--auto", "--thread", "16", fa], stdout=fo, stderr=subprocess.DEVNULL, check=True)
        with open(tre, "w") as fo:
            subprocess.run([VFT, "-nt", "-gtr", "-gamma", "-threads", "16", aln], stdout=fo, stderr=subprocess.DEVNULL, check=True)
    gene_trees[g] = Tree(tre, format=1)


def patristic(tree, names):
    """全部 tip 两两 patristic 距离(按给定顺序)。用后序合并: D[a,b] = depth(a)+depth(b)-2*depth(lca)。"""
    idx = {n: i for i, n in enumerate(names)}
    depth = {}
    for nd in tree.traverse("preorder"):
        depth[nd] = 0.0 if nd.up is None else depth[nd.up] + nd.dist
    n = len(names)
    D = np.zeros((n, n))
    below = {}
    for nd in tree.traverse("postorder"):
        if nd.is_leaf():
            below[nd] = [idx[nd.name]]
        else:
            kids = [below[c] for c in nd.children]
            for i in range(len(kids)):
                for j in range(i + 1, len(kids)):
                    ai, bj = np.array(kids[i]), np.array(kids[j])
                    D[np.ix_(ai, bj)] = depth[nd]
                    D[np.ix_(bj, ai)] = depth[nd]
            below[nd] = [x for k in kids for x in k]
    dep = np.array([depth[tree & nm] for nm in names])
    return dep[:, None] + dep[None, :] - 2 * D


# 只用有命名物种的窗口: 『unassigned』(186 个未定种)不是一个物种, 让它们当「同种」的参照会造出假的不一致
common = [a for a in common if qc[a]["ani_species"] != "unassigned"]
print("去掉未定种后: %d" % len(common))
for g in GENES:                                              # 基因树是在去掉未定种之前按全部共同窗口建的: 剪到同一批 tip
    gene_trees[g].prune(common, preserve_branch_length=True)
hp = host.copy()
hp.prune(common, preserve_branch_length=True)
Hd = patristic(hp, common)
sp = [qc[a]["ani_species"] for a in common]
sp_arr = np.array(sp)
iu = np.triu_indices(len(common), 1)
GD = {g: patristic(gene_trees[g], common) for g in GENES}
rows = []
nn_flags, nn_nb = {}, {}
for g in GENES:
    Gd = GD[g]
    r_all = spearmanr(Hd[iu], Gd[iu])[0]
    # 最近邻不一致: 基因树里每个 tip 的最近邻(并列全取), 全都不是同一物种 = 不一致(转移/重组的候选, 也可能是物种界定边缘)
    Gm = Gd.copy()
    np.fill_diagonal(Gm, np.inf)
    mn = Gm.min(axis=1)
    disc, nbs = [], []
    for i in range(len(common)):
        nb = np.where(np.isclose(Gm[i], mn[i], rtol=0, atol=1e-9))[0]
        disc.append(int(not any(sp[j] == sp[i] for j in nb)))
        nbs.append(collections.Counter(sp[j] for j in nb).most_common(1)[0][0])
    nn_flags[g], nn_nb[g] = np.array(disc), nbs
    rows.append(dict(gene=g, n_tips=len(common), rho_all=float(r_all), nn_discordant=int(sum(disc)), nn_discordant_frac=sum(disc) / float(len(common))))
# 每个基因「特有」的不一致: 该基因不一致、其余 6 个基因都一致的窗口数
for r in rows:
    others = [g for g in GENES if g != r["gene"]]
    only = nn_flags[r["gene"]].astype(bool) & ~np.any([nn_flags[g].astype(bool) for g in others], axis=0)
    r["nn_discordant_only_this_gene"] = int(only.sum())
    r["nn_discordant_in_all_genes"] = int((nn_flags[r["gene"]].astype(bool) & np.all([nn_flags[g].astype(bool) for g in others], axis=0)).sum())
# 子样本范围: 每次随机取 SUB 个 tip(不放回), 同一批 tip 上给所有基因算 rho —— 看基因间的差别是不是抽样噪声
rng = np.random.default_rng(SEED)
SUB, NSUB = min(400, len(common) // 2), 200
sub_rho = {g: [] for g in GENES}
for b in range(NSUB):
    pick = np.sort(rng.choice(len(common), SUB, replace=False))
    iu2 = np.triu_indices(SUB, 1)
    hv = Hd[np.ix_(pick, pick)][iu2]
    for g in GENES:
        sub_rho[g].append(spearmanr(hv, GD[g][np.ix_(pick, pick)][iu2])[0])
for r in rows:
    v = np.array(sub_rho[r["gene"]])
    r["sub_rho_median"], r["sub_rho_lo"], r["sub_rho_hi"] = float(np.median(v)), float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))
oxa_i = [i for i in range(len(common)) if nn_flags["OXA"][i]]
cols = ["gene", "n_tips", "rho_all", "sub_rho_median", "sub_rho_lo", "sub_rho_hi", "nn_discordant", "nn_discordant_frac", "nn_discordant_only_this_gene", "nn_discordant_in_all_genes"]
with open(OUT + "/gene_congruence.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(("%.5g" % r[c]) if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
with open(OUT + "/nn_discordance.tsv", "w") as fh:
    fh.write("accession\tspecies\t" + "\t".join(GENES) + "\toxa_neighbour_species\tn_genes_discordant\n")
    for i, a in enumerate(common):
        fh.write("%s\t%s\t%s\t%s\t%d\n" % (a, sp[i], "\t".join(str(int(nn_flags[g][i])) for g in GENES), nn_nb["OXA"][i], sum(int(nn_flags[g][i]) for g in GENES)))
summ = dict(host_tree=os.path.relpath(HOST, V), n_common=len(common), genes={g: len(gseq[g]) for g in GENES}, rows=rows, subsample=SUB, nsub=NSUB, seed=SEED,
            oxa_discordant=[dict(accession=common[i], species=sp[i], nearest_gene_species=nn_nb["OXA"][i], n_genes_discordant=int(sum(nn_flags[g][i] for g in GENES))) for i in oxa_i])
json.dump(summ, open(OUT + "/cophylo_summary.json", "w"), ensure_ascii=False, indent=1, default=float)
for r in rows:
    print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
print("OXA 不一致窗口:", [(common[i], sp[i], nn_nb["OXA"][i], int(sum(nn_flags[g][i] for g in GENES))) for i in oxa_i][:40])
