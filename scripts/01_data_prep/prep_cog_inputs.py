#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT  : v10 evidence/mobile/{bounded_regions_99.tsv, all99/genes.tsv, all99/all99_proteins.faa}
         annot/<acc>/<acc>.{tsv,faa}(Bakta, light 库, 无 COG 编号)· v10 input_snapshot/replicon/<acc>.tsv(contig→染色体/质粒)
OUTPUT : 03_results/cog/inputs.faa  ·  03_results/cog/background_sample.tsv  ·  03_results/cog/INPUTS.json

目的: 把审计与 v10 都指出的「区域内功能类别靠 10 条产物关键词、56.7% 落在未知/其它」换成标准注释(eggNOG COG 类别),
并且给每个区域类配一个**同宿主、同复制子类型的背景基因集**, 否则「区域里富含什么」没有参照。

背景集: 每个 (宿主, 复制子类型) 随机取 K 个**不在任何区域内**的 CDS(种子固定)。
  - 复制子类型取自 input_snapshot/replicon(chromosome / plasmid), 只在该宿主确实有区域的类型里取;
  - 区域内 CDS 以 genes.tsv 的 locus 为准, 另排除落在区间内的 CDS(环形区间按回绕处理)。
一个坑: Bakta .faa 的表头第一个词是 locus tag, 不是 protein_id; 区域蛋白 ID 形如 'N001|ALBKDA_04569', locus 在竖线后。
"""
import collections, csv, json, os, random, re, sys

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/GigaScience_revision_v10_20260930"
OUT = G + "/v12_pipeline/03_results/cog"
K = 100
SEED = 20261001
os.makedirs(OUT, exist_ok=True)


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fasta(p):
    d, k = {}, None
    for ln in open(p):
        ln = ln.rstrip("\n")
        if ln.startswith(">"):
            k = ln[1:].split()[0]
            d[k] = []
        elif k:
            d[k].append(ln.strip())
    return {a: "".join(b) for a, b in d.items()}


regs = tsv(V + "/evidence/mobile/bounded_regions_99.tsv")
genes = tsv(V + "/evidence/mobile/all99/genes.tsv")
prot = fasta(V + "/evidence/mobile/all99/all99_proteins.faa")
assert len(regs) == 99 and len(genes) == 5120 and len(prot) == 5120, (len(regs), len(genes), len(prot))
assert all(g["protein_id"] in prot for g in genes), "genes.tsv 的 protein_id 与蛋白 fasta 对不上"

reg_loci = collections.defaultdict(set)
for g in genes:
    reg_loci[g["accession"]].add(g["protein_id"].split("|", 1)[1])
intervals = collections.defaultdict(list)            # (acc, replicon) -> [(start, stop, wraps)]
for r in regs:
    intervals[(r["accession"], r["replicon"])].append((int(r["bound_start"]), int(r["bound_stop"]), r["wraps_origin"] == "1"))
host_comp = collections.defaultdict(set)
for r in regs:
    host_comp[r["accession"]].add(r["location"])


def contig_map(acc):
    """Bakta 把序列改名成 contig_1..N; 复制子表用原始登录号。按**顺序**配对并用**长度**逐条断言
    (gbff 的 LOCUS 行长度 == 复制子表第 2 列), 对不上直接抛错, 不靠顺序猜。"""
    rep = [l.rstrip("\n").split("\t") for l in open(V + "/input_snapshot/replicon/%s.tsv" % acc) if l.strip()]
    loc = [(m.group(1), int(m.group(2))) for l in open(G + "/annot/%s/%s.gbff" % (acc, acc)) for m in [re.match(r"LOCUS\s+(\S+)\s+(\d+) bp", l)] if m]
    assert len(rep) == len(loc), "%s: 复制子表 %d 行 vs gbff %d 条" % (acc, len(rep), len(loc))
    for r, (n, L) in zip(rep, loc):
        assert int(r[1]) == L, "%s: %s 长度 %s != 复制子表 %s(%s)" % (acc, n, L, r[1], r[0])
    return {n: (r[0], r[2]) for r, (n, L) in zip(rep, loc)}


def inside(acc, rep, s, e):
    lo, hi = min(s, e), max(s, e)
    for a, b, wrap in intervals.get((acc, rep), []):
        if (not wrap and lo <= b and hi >= a) or (wrap and (hi >= a or lo <= b)):
            return True
    return False


rng = random.Random(SEED)
fa, bg, info = [], [], {"hosts": 0, "bg_skipped_no_candidates": []}
for g in genes:
    fa.append(">R|%s\n%s\n" % (g["protein_id"], prot[g["protein_id"]]))
for acc in sorted(host_comp):
    info["hosts"] += 1
    cmap = contig_map(acc)                     # bakta contig -> (原始复制子 ID, 类型)
    rep_type = {orig: typ for orig, typ in cmap.values()}
    cds = []
    for ln in open(G + "/annot/%s/%s.tsv" % (acc, acc)):
        if ln.startswith("#") or not ln.strip():
            continue
        x = ln.rstrip("\n").split("\t")
        if len(x) < 8 or x[1] != "cds":
            continue
        cds.append((cmap[x[0]][0], int(x[2]), int(x[3]), x[5], x[7]))   # 原始复制子 ID, start, stop, locus, product
    seqs = fasta(G + "/annot/%s/%s.faa" % (acc, acc))
    for comp in sorted(host_comp[acc]):
        cand = [c for c in cds if rep_type.get(c[0]) == comp and c[3] not in reg_loci[acc] and not inside(acc, c[0], c[1], c[2]) and c[3] in seqs]
        if not cand:
            info["bg_skipped_no_candidates"].append((acc, comp))
            continue
        pick = rng.sample(cand, min(K, len(cand)))
        for c in pick:
            bg.append((acc, comp, c[0], c[3], c[4], len(cand)))
            fa.append(">B|%s|%s|%s\n%s\n" % (acc, comp, c[3], seqs[c[3]]))
open(OUT + "/inputs.faa", "w").write("".join(fa))
with open(OUT + "/background_sample.tsv", "w") as fh:
    fh.write("accession\tcompartment\tcontig\tlocus\tproduct\tn_candidates\n")
    for b in bg:
        fh.write("\t".join(str(v) for v in b) + "\n")
info.update(n_region_cds=len(genes), n_background=len(bg), K=K, seed=SEED,
            bg_by_comp=dict(collections.Counter(b[1] for b in bg)), n_fasta=sum(1 for l in fa if l.startswith(">")))
json.dump(info, open(OUT + "/INPUTS.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(info, ensure_ascii=False))
