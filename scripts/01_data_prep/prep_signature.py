#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
基因组签名(Karlin 二核苷酸相对丰度差 δ): 一个基因的碱基组成对它所在的复制子是不是「外来」的 —— 基因岛判定的第二个常规轴(第一个是 GC, 见 gc_context.tsv)。
INPUT : 03_results/f4ctx/arg_context.tsv(515 个耐药 CDS) · 03_results/f3locus/states.tsv(座位两侧基因 pcp / 调控因子 与 座位上的 OXA 坐标) · v10 source_data/F2_unique_membership.tsv
        annot/<acc>/<acc>.{fna,gff3}(Bakta) · ice/replicon/<acc>.tsv
OUTPUT: 03_results/f3ctx/signature_context.tsv · signature_summary.json

δ(基因, 参照) = (1/16) Σ_xy |ρ_xy(基因) − ρ_xy(参照)|, ρ_xy = f_xy / (f_x f_y); 计数用「序列 + 反向互补」合并(与链无关)。
参照有两套: ① 复制子(主; 基因对它自己所在的复制子比, 去掉「质粒本来就和染色体不同」的复制子效应) ② 全基因组(次, 对照)。
百分位 = 同一参照集里长度相近(±20%, 不足 50 个放宽到 ±40%、±70%)的 CDS 中 δ 不大于该基因的比例 —— δ 随长度变化, 不按长度分层就会把短基因都判成「异常」。
行: 耐药 CDS 四组(内源 D 类酶 · qnrA · acquired-type D 类酶 · 其它获得性耐药)· 座位两侧的核心基因(pcp · 调控因子; 对照: 「染色体上保守座位里的核心基因」本身的百分位什么样)·
    座位上有 OXA 但 AMRFinder 没调用的基因(完整/染色体级基因组, 见 prep_locus_oxa_extra.py)。
"""
import collections, csv, json, os
import numpy as np
from sigcore import GenomeSig, has_annot

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
OUT = V + "/03_results/f3ctx"


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


comp = set(l.strip() for l in open(G + "/ice/complete.txt") if l.strip())
called = {r["accession"] for r in tsv(G + "/GigaScience_revision_v10_20260930/source_data/F2_unique_membership.tsv")}
genes = []                                                      # (accession, group, symbol, contig, start, stop)
for r in tsv(V + "/03_results/f4ctx/arg_context.tsv"):
    genes.append((r["accession"], r["group"], r["symbol"], r["contig"], int(r["start"]), int(r["stop"])))
n_arg = len(genes)
for s in tsv(V + "/03_results/f3locus/states.tsv"):
    a = s["accession"]
    if a not in comp:
        continue
    if s["pcp_lo"] and s["reg_lo"]:
        genes.append((a, "locus flank (pcp)", "pcp", s["contig"], int(s["pcp_lo"]), int(s["pcp_hi"])))
        genes.append((a, "locus flank (regulator)", "reg", s["contig"], int(s["reg_lo"]), int(s["reg_hi"])))
    if s["state"].startswith("oxa_at_locus") and a not in called and s["oxa_lo"]:
        genes.append((a, "class D (locus-called, no AMRFinder call)", "OXA-like", s["contig"], int(s["oxa_lo"]), int(s["oxa_hi"])))
by = collections.defaultdict(list)
for g in genes:
    by[g[0]].append(g)
rows, skipped, no_annot = [], collections.Counter(), []
arg_accs = {g[0] for g in genes[:n_arg]}
for acc in sorted(by):
    if not has_annot(acc):                                       # 个别完整基因组没有 Bakta 注释(annot/failed.txt): 耐药行必须有, 座位对照行没有就跳过并列名
        assert acc not in arg_accs, acc
        no_annot.append(acc)
        continue
    gs = GenomeSig(acc)
    for (a, grp, sym, contig, s0, s1) in by[acc]:
        r = gs.gene(contig, s0, s1)
        if r["pctile_rep"] is None:                              # 复制子上可比的 CDS 太少(很小的质粒): 放弃, 计数
            skipped[grp] += 1
            continue
        rows.append(dict(accession=a, group=grp, symbol=sym, location=gs.a.type[contig], contig=contig, start=min(s0, s1), stop=max(s0, s1), length=r["length"], delta=round(r["delta_rep"], 5),
                         pctile=round(r["pctile_rep"], 4), n_ref=r["n_ref_rep"], pctile_genome=round(r["pctile_gen"], 4), gc_pctile=round(r["gc_pctile"], 4)))
cols = list(rows[0].keys())
with open(OUT + "/signature_context.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")
sm = {}
for g in sorted({r["group"] for r in rows}):
    for loc in ("chromosome", "plasmid"):
        sub = [r for r in rows if r["group"] == g and r["location"] == loc]
        if not sub:
            continue
        v = np.array([r["pctile"] for r in sub])
        vg = np.array([r["pctile_genome"] for r in sub])
        sm["%s|%s" % (g, loc)] = dict(n=int(len(v)), median=float(np.median(v)), q25=float(np.percentile(v, 25)), q75=float(np.percentile(v, 75)), n_ge95=int((v >= 0.95).sum()), frac_ge95=float((v >= 0.95).mean()),
                                      frac_le05=float((v <= 0.05).mean()), median_genome_ref=float(np.median(vg)), n_ge95_genome_ref=int((vg >= 0.95).sum()))
json.dump(dict(n_rows=len(rows), n_arg_input=n_arg, n_genomes=len(by) - len(no_annot), no_bakta_annotation=no_annot, skipped_too_few_reference=dict(skipped), groups=sm,
               match_rule="reference = CDS of the same replicon; length within 20% (40%, 70% if fewer than 50); whole reference set if >= 30; skipped otherwise", min_cds_len=150), open(OUT + "/signature_summary.json", "w"), indent=1)
print("基因 %d 个(耐药 %d), 放弃 %s" % (len(rows), n_arg, dict(skipped)))
for k, v in sm.items():
    print("%-62s n=%-4d median %.2f  >=0.95: %d  (genome-ref median %.2f, >=0.95: %d)" % (k, v["n"], v["median"], v["n_ge95"], v["median_genome_ref"], v["n_ge95_genome_ref"]))
