#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
prep_mst_library_scan.py — v19(2026-10-09)一次性: 本地 atlas 真图库里所有「最小生成树」面板的节点单位清单。
起因: 用户『最小生成树一般都是 MLST 分析的, 我还没见过用于基因分析的』。登记表里 F3 b / S15 的四个 MST 出处(38629492 Fig. 5 · 40675954 Fig. 1 b · 37722404 Fig. 3 a · 41363859 Fig. 2 c)
      只核了「形态名 + 引文逐字」, 没问「这张真图的节点是什么」。这里把库里所有 MST 面板的问题与 mark 读出来, 按节点单位分类, 数一数有几个是以基因等位为节点的。
INPUT : atlas 真图库(figref.figures(); 须用带 yaml 的 python: miniconda3/envs/bgc_post)
OUTPUT: 03_results/mst_library_scan.tsv(pmid · 图号 · panel · 节点单位 · 问题 · mark)· 03_results/mst_library_scan.json(计数)
分类按问题 + mark 的文字(正则, 先到先得): ST(sequence type / MLST 谱型)→ 分离株 / 基因组(cgMLST · wgMLST · SNP · isolate · genome · strain)→ 基因等位(allele / gene variant, 不含 MLST 的 allele profile)→ 其它。
分类只是读文字的第一遍; 全部行都会逐条印出, 人读过一遍(README 写『节点单位按各图问题与 mark 文字判读』)。
"""
import collections, csv, json, os, re, sys

V12 = os.environ.get("V12_ROOT", "${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline")
sys.path.insert(0, V12 + "/05_scripts")
import figref                                                    # noqa: E402

PAT = r"minimum[- ]spanning|\bmst\b|goeburst|haplotype network|median[- ]joining|allele network|tcs network"
UNIT = [("re-coloured copy of the neighbouring MST panel", r"same mst|same minimum|identical minimum|same layout|mst topology"),
        ("sequence type (ST / MLST profile)", r"\bsts?\b|sequence types?|mlst profile|st-scc"),
        ("isolate / genome (cgMLST, wgMLST or SNP)", r"isolate|genome|strain|cgmlst|wgmlst|\bsnp\b|sample|outbreak"),
        ("gene allele or gene variant", r"gene allele|allele of|gene variant|variant network|haplotype")]
rows, seen = [], set()
for mod, e, pans in figref.figures():
    for p in pans:
        txt = " ".join(str(p.get(k, "")) for k in ("mark", "question", "annotations_present", "encodings")).lower()
        if not re.search(PAT, txt):
            continue
        key = (str(e.get("pmid")), str(e.get("label", "")).strip(), str(p.get("id")))
        if key in seen:
            continue
        seen.add(key)
        qm = (str(p.get("question", "")) + " " + str(p.get("mark", ""))).lower()
        unit = "other"
        for u, pat in UNIT:
            if re.search(pat, qm):
                unit = u
                break
        rows.append(dict(pmid=key[0], label=key[1], panel=key[2], node_unit=unit,
                         question=" ".join(str(p.get("question", "")).split())[:240], mark=" ".join(str(p.get("mark", "")).split())[:160]))
rows.sort(key=lambda r: (r["pmid"], r["label"], r["panel"]))
cnt = collections.Counter(r["node_unit"] for r in rows)
with open(V12 + "/03_results/mst_library_scan.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("pmid\tlabel\tpanel\tnode_unit\tquestion\tmark\n")
    for r in rows:
        fh.write("\t".join(r[k] for k in ("pmid", "label", "panel", "node_unit", "question", "mark")) + "\n")
json.dump(dict(n_panels=len(rows), n_papers=len({r["pmid"] for r in rows}), by_unit=dict(cnt), registered_msts=["38629492 Fig. 5 a", "40675954 Fig. 1 b", "37722404 Figure 3 a", "41363859 Figure 2. c"]),
          open(V12 + "/03_results/mst_library_scan.json", "w"), indent=1)
for r in rows:
    print("%-9s %-10s %-4s %-42s %s" % (r["pmid"], r["label"], r["panel"], r["node_unit"], r["question"][:110]))
print("—— 图库里的最小生成树面板 %d 个(%d 篇论文): %s ——" % (len(rows), len({r["pmid"] for r in rows}), dict(cnt)))
sys.exit(0 if cnt.get("gene allele or gene variant", 0) == 0 and cnt.get("other", 0) == 0 else 1)
