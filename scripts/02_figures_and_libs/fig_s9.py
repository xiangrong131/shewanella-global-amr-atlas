#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
S9 · 获得性耐药岛的结构类型(v30 合并: 原 S4 的 a + 原 S5 的 a(取耐药基因 >= 3 个的 5 行)→ 现 a、b; 原 S4 的 b(两个 > 40 kb 的最大岛; blaNDM-1 的背景在 Fig. 4 a)与原 S5 的另两行(耐药基因 <= 2 个)删去, 数字留在图注里)。
每行一种结构(有名成分按位置排成的串: 耐药基因 · IS · 整合酶 · 消毒剂/金属抗性), 标该结构出现的岛数。
a = 落在已界定 ICE/IME 边界之外、<= 40 kb 的行(共用一个比例尺): 在 >= 2 个岛里重复出现且 >= 2 个耐药基因的结构 + 耐药基因最多的单个岛;
b = 落在已界定 ICE 边界之内的岛(耐药基因 >= 3 个的行), 行标注 ICE 与它的系统类型。
INPUT : 03_results/f4fig/{isl_rows, isl_genes, isl_links}.tsv(prep_f4_acq.py ← prep_arg_islands.py); 作图函数在 isl_gallery.py
OUTPUT: 04_figures/S9.pdf|png

形态出处(开过图; 登记见 PANEL_REFS.tsv; 元素名随合并改了字母, 形态与出处不变):
  a, b 多行基因箭头 + 相邻行同源带 + 比例尺 + 抗性基因名直标 + 转座子/IS 着色   ← 34373455 Fig. 2 c(线性多轨同线性 + 抗性基因标注)+ 40675954 Fig. 3 c(同源带 + 比例尺)
"""
import isl_gallery as ig

rows = ig.tsv(ig.D + "/isl_rows.tsv")
small = [int(r["row"]) for r in rows if r["in_element"] == "0" and r["big"] == "0"]
ice_all = [int(r["row"]) for r in rows if r["in_element"] == "1"]
ice = [k for k in ice_all if int(rows[k]["n_arg"]) >= 3]
assert small and ice and len(ice) < len(ice_all) and all(rows[k]["big"] == "0" for k in ice_all), (small, ice, ice_all)
print("S9 a: %d 行, b: %d / %d 行(耐药基因 >= 3 个)" % (len(small), len(ice), len(ice_all)))
ig.build("S9", [("a", small), ("b", ice)],
         [("a", "gene-arrow structure-type rows with homology ribbons and scale bar"),
          ("b", "gene-arrow structure rows inside ICE regions with homology ribbons and scale bar"),
          ("a_names", "resistance gene names above and below arrows"),
          ("a_arrow", "arrow fill = drug class, mobile element, integrase, biocide or metal resistance")])
