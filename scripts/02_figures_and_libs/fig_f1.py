#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
F1 · 队列概览(取样框; v14 起由补充图 S1 升为主图 F1)。hero = 国家级基因组计数的世界地图; 下方 2 个不同图型的 panel。
v23(2026-10-10 用户: 『taiwan 数据全部纳入 china』『1b 和 1c 被拉升得太高』『1c 要不换成样本来源 panel』『去除主图多余的文字』):
  · China 含 Hong Kong 与 Taiwan(地图、行表、各处计数同一口径); 地图只留色条, 不再写「Not mapped」说明与小国引线(数字进图注);
  · b 的国家行只留 >= 20 条的 13 个(其余并成一行)、去掉『最大 BioProject 占比』一列(BioProject 的事不进主图), 行高不变 → 面板不再拉长;
  · c 由「物种累积曲线」换成「样本来源 × 物种组」堆叠条(累积曲线与『每个项目取一条』对照移到补充图 S13 b)。
INPUT : 03_results/f1/*(prep_f1.py)· ~/database/naturalearth/ne_50m_admin_0_countries.geojson
OUTPUT: 04_figures/F1.pdf|png

形态出处(开过图; 登记见 PANEL_REFS.tsv):
  a 国家多边形填色(5 档序数蓝, 白 = 0), 色条放进左下海面, 裁到 57°S, 经纬度刻度       ← 40675954 Fig. 1 a(分档借 39658567 Fig. 1 / 40486757 Fig. 4 a)
  b 国家(行)×物种(列)计数热图 + 右侧两条边际: 基因组数条 · 命名物种数的「随机抽样带 + 观测刻度」   ← 37963868 Fig. 1 a-c / 41507221 Fig. 1 B / 39263320 Fig. 1 a; 第二条轨道无出处(规则登记, b_richness)
  c 样本来源(行)× 物种组(段)的横向堆叠条, 行 = 来源组(与补充图 S14 同一套映射), 段色 = 物种组(与 b 的列同色)   ← 33536414 Fig. 5 c(横向条)· 37872141 Fig. 1 b1(按类别分段的堆叠条)
一个字母一个 panel; 三个 panel 三种图型(地图 / 热图+条 / 堆叠条), 无重复。采集年份的逐年堆叠条与物种累积曲线见 S13(fig_s13.py)。
"""
import csv, json, math
import numpy as np
from matplotlib.collections import PatchCollection
from matplotlib.colors import LogNorm
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path
import vstyle as vs
from vstyle import INK, INK2, GREY, NA, UNKNOWN, OTHER, UNASSIG, PAL, ax_mm, letter, sp_color, COUNT_COLOR

PROJ, PW = vs.W, vs.W_MM
R = PROJ + "/03_results/f1"
GEO = "${HOME}/database/naturalearth/ne_50m_admin_0_countries.geojson"
H_MM = 143.0


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


cc = tsv(R + "/country_counts.tsv")
cs = tsv(R + "/country_species.tsv")
srcs = tsv(R + "/source_species.tsv")
st = json.load(open(R + "/F1_stats.json"))
fig = vs.fig_mm(H_MM)
axl = ax_mm(fig, 0, 0, PW, H_MM)
axl.set_xlim(0, PW)
axl.set_ylim(H_MM, 0)
axl.axis("off")
axl.set_zorder(-1)

# ═════════════════════════ a · 世界地图 ═════════════════════════
BINS = [5, 15, 40, 100]                    # 1–4 / 5–14 / 15–39 / 40–99 / ≥100
BIN_LABEL = ["1–4", "5–14", "15–39", "40–99", "≥100"]


def bin_of(n):
    return int(np.searchsorted(BINS, n, side="right"))


ALIAS = {"USA": "United States of America", "Viet Nam": "Vietnam", "Serbia": "Republic of Serbia", "Tanzania": "United Republic of Tanzania"}
cnt = {ALIAS.get(r["country"], r["country"]): int(r["n"]) for r in cc}
assert sum(cnt.values()) == st["n_land"], (sum(cnt.values()), st["n_land"])
assert "Taiwan" not in cnt and cnt["China"] == st["china"] and st["china"] >= st["taiwan_in_china"] + st["hongkong_in_china"], "Taiwan 与 Hong Kong 要并在 China 里"
geo = json.load(open(GEO, encoding="utf-8"))
feat_names = [f["properties"]["ADMIN"] for f in geo["features"]]
missing = [k for k in cnt if k not in feat_names]
assert not missing, "这些国家在 Natural Earth 50m 里找不到: %s" % missing
MERGE = {"Hong Kong S.A.R.": "China", "Taiwan": "China", "Macao S.A.R": "China"}          # 与 prep_f1 的口径同一条: Hong Kong · Taiwan 并入 China(Macao 没有基因组, 只是不留白缝)
assert all(k in feat_names for k in MERGE), [k for k in MERGE if k not in feat_names]
A_X, A_Y, A_W = 11.0, 5.0, 157.0
LAT0, LAT1 = -57.0, 78.0
K = A_W / 360.0                              # mm / 度(等距圆柱, 经纬度同尺)
A_H = (LAT1 - LAT0) * K
axa = ax_mm(fig, A_X, A_Y, A_W, A_H)
axa.set_xlim(-180, 180)
axa.set_ylim(LAT0, LAT1)


def rings(geom):
    if geom["type"] == "Polygon":
        return [geom["coordinates"]]
    return geom["coordinates"]


patches, area_mm2 = [], {}
for f in geo["features"]:
    nm = f["properties"]["ADMIN"]
    if nm == "Antarctica":
        continue
    key = MERGE.get(nm, nm)
    n = cnt.get(key, 0)
    fc = "white" if n == 0 else COUNT_COLOR[bin_of(n)]
    for poly in rings(f["geometry"]):
        _ext = np.asarray(poly[0])
        _a = 0.5 * abs(np.dot(_ext[:, 0], np.roll(_ext[:, 1], -1)) - np.dot(_ext[:, 1], np.roll(_ext[:, 0], -1))) * K * K
        if n == 0 and _a < 0.06:
            continue
        verts, codes = [], []
        for ring in poly:
            r = np.asarray(ring)
            verts.extend(r.tolist())
            codes.extend([Path.MOVETO] + [Path.LINETO] * (len(r) - 2) + [Path.CLOSEPOLY])
        patches.append(PathPatch(Path(verts, codes), fc=fc, ec=INK, lw=0.25))
        if n > 0:
            ext = np.asarray(poly[0])
            x, y = ext[:, 0], ext[:, 1]
            a = 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))) * K * K
            area_mm2[key] = area_mm2.get(key, 0.0) + a
axa.add_collection(PatchCollection(patches, match_original=True, zorder=2))
vs.declare("a", "country choropleth world map")
vs.declare("a_bins", "five ordinal sequential-blue count bins")
vs.declare("a_ramp", "white-to-dark-blue ramp, white = none")
axa.set_aspect("equal", adjustable="box")
axa.set_xticks([-120, -60, 0, 60, 120])
axa.set_xticklabels(["120°W", "60°W", "0°", "60°E", "120°E"])
axa.set_yticks([-30, 0, 30, 60])
axa.set_yticklabels(["30°S", "0°", "30°N", "60°N"])
vs.clean(axa)
axa.spines["left"].set_linewidth(0.5)
axa.spines["bottom"].set_linewidth(0.5)
letter(axa, "a", dx=-3.5, dy=0.0)

# 色条(5 档, 放进左下海面); v23: 不再写「Not mapped」说明(海洋 / 无地点的条数进图注)
cbx, cby, cbw, cbh = 19.0, A_Y + A_H - 13.0, 7.4, 2.6
axl.text(cbx, cby - 1.0, "Genomes per country", fontsize=vs.FS, fontweight="bold", ha="left", va="bottom")
for k_ in range(5):
    axl.add_patch(Rectangle((cbx + k_ * cbw, cby), cbw, cbh, fc=COUNT_COLOR[k_], ec=INK, lw=0.25))
    axl.text(cbx + k_ * cbw + cbw / 2.0, cby + cbh + 0.6, BIN_LABEL[k_], fontsize=vs.FS, ha="center", va="top")
axl.add_patch(Rectangle((cbx + 5 * cbw + 2.0, cby), cbw * 0.8, cbh, fc="white", ec=INK, lw=0.25))
axl.text(cbx + 5 * cbw + 2.0 + cbw * 0.4, cby + cbh + 0.6, "0", fontsize=vs.FS, ha="center", va="top")
# 面积 < 1 mm² 的多边形在图上读不出颜色(没有引线、没有标注): 名单与基因组数写进旁表, 图注读
small = sorted([k for k, a in area_mm2.items() if a < 1.0], key=lambda k: -cnt[k])
print("小国(<1 mm²):", [(k, cnt[k], round(area_mm2[k], 2)) for k in small])
json.dump(dict(small=[dict(country=k, n=cnt[k], area_mm2=round(float(area_mm2[k]), 3)) for k in small], called_out=[], unlisted=[k for k in small]), open(R + "/F1_small.json", "w"), indent=1)

# ═════════════════════════ b · 国家 × 物种热图 + 边际条 ═════════════════════════
groups = st["gorder"]
rows_order = [r["country"] for r in cc if r["shown_as_row"] == "1"] + ["__OTHER__"]
mat = {rw: {g: 0 for g in groups} for rw in rows_order}
for r in cs:
    mat[r["row"]][r["group"]] += int(r["n"])
assert sum(sum(v.values()) for v in mat.values()) == st["n_land"]
assert len(rows_order) - 1 == st["rows_shown"] and all(int(r["n"]) >= st["min_rows"] for r in cc if r["shown_as_row"] == "1") and all(int(r["n"]) < st["min_rows"] for r in cc if r["shown_as_row"] != "1")
info = {r["country"]: r for r in cc}
B_Y0 = 85.5
RHB = 3.3
HX0, CW = 24.0, 3.4
axh = ax_mm(fig, HX0, B_Y0, CW * len(groups), RHB * len(rows_order))
norm = LogNorm(vmin=1, vmax=max(max(v.values()) for v in mat.values()))
for i, rw in enumerate(rows_order):
    for j, g in enumerate(groups):
        v = mat[rw][g]
        if v > 0:
            axh.add_patch(Rectangle((j, i), 1, 1, fc=vs.SEQ_CMAP(norm(v)), ec="none", lw=0))
vs.declare("b", "country x species count heatmap with marginal bars")
vs.declare("b_enc", "heatmap cell fill = sequential count ramp")
axh.set_xlim(0, len(groups))
axh.set_ylim(len(rows_order), 0)
axh.set_xticks([])
axh.set_yticks([])
for s_ in axh.spines.values():
    s_.set_linewidth(0.4)
# 行名(右对齐在热图左侧)
for i, rw in enumerate(rows_order):
    lab = "Other (%d countries)" % st["n_rest_countries"] if rw == "__OTHER__" else rw
    axl.text(HX0 - 1.2, B_Y0 + i * RHB + RHB / 2.0, lab, fontsize=vs.FS, ha="right", va="center")
# 列头: 物种色片 + 45° 名(c 的段色也读这一排色片)
SP_NAME = lambda g: "Unassigned" if g == "unassigned" else g.replace("Shewanella ", "S. ")
SP_COL = lambda g: UNASSIG if g == "unassigned" else (OTHER if g == "Other species" else sp_color(g))
for j, g in enumerate(groups):
    axl.add_patch(Rectangle((HX0 + j * CW + 0.4, B_Y0 - 3.0), CW - 0.8, 2.2, fc=SP_COL(g), ec="none"))
    axl.text(HX0 + j * CW + CW / 2.0 - 0.3, B_Y0 - 3.8, SP_NAME(g), fontsize=vs.FS, rotation=45, ha="left", va="bottom", rotation_mode="anchor", style="italic" if g.startswith("Shewanella") else "normal")
# 边际条 1: 基因组数(对数)
BX1, BW1 = HX0 + CW * len(groups) + 2.2, 14.0
ax1 = ax_mm(fig, BX1, B_Y0, BW1, RHB * len(rows_order))
tot = {rw: (st["n_rest_genomes"] if rw == "__OTHER__" else int(info[rw]["n"])) for rw in rows_order}
assert sum(tot.values()) == st["n_land"]
for i, rw in enumerate(rows_order):
    ax1.add_patch(Rectangle((0.7, i + 0.16), tot[rw] - 0.7, 0.68, fc=vs.COUNT_BAR, ec="none", lw=0))
    ax1.text(tot[rw] * 1.12, i + 0.5, "%d" % tot[rw], fontsize=vs.FS, ha="left", va="center")
ax1.set_xscale("log")
ax1.set_xlim(0.7, 9000)
ax1.set_ylim(len(rows_order), 0)
ax1.set_yticks([])
ax1.set_xticks([1, 100])
ax1.set_xticklabels(["1", "100"])
vs.clean(ax1, left=False)
ax1.tick_params(axis="x", length=1.6, pad=1.0)
ax1.set_xlabel("Genomes", labelpad=1.0)
vs.declare("b_count", "log-scale count bar per row")
# 边际条 2: 国家命名物种数 vs 随机抽样带(v23: 去掉「最大 BioProject 占比」一列)
crich = {r["country"]: r for r in tsv(R + "/country_richness.tsv")}
assert set(crich) == {rw for rw in rows_order if rw != "__OTHER__"} and all(int(crich[k]["n"]) == tot[k] for k in crich), "国家物种数表与 b 的行不是同一批"
BX3, BW3 = BX1 + BW1 + 4.2, 14.5
ax3 = ax_mm(fig, BX3, B_Y0, BW3, RHB * len(rows_order))
for i, rw in enumerate(rows_order):
    if rw == "__OTHER__":
        continue
    cr_ = crich[rw]
    vs.band_tick_h(ax3, i + 0.5, float(cr_["expected_lo"]), float(cr_["expected_hi"]), float(cr_["species_observed"]), vs.EFFECT_DARK, h=0.62, tick_h=0.9, alpha=0.40, lw=1.1)
RICH_XMAX = int(math.ceil(max(max(float(c_["expected_hi"]), float(c_["species_observed"])) for c_ in crich.values()))) + 1      # v29: 轴上限由数据定(原写死 72, China 的随机抽样带上端 75 被轴框裁掉 3 个物种)
assert RICH_XMAX >= 70 and all(float(c_["expected_hi"]) <= RICH_XMAX and float(c_["species_observed"]) <= RICH_XMAX for c_ in crich.values()), "物种数带被轴框裁掉"
ax3.set_xlim(0, RICH_XMAX)
ax3.set_ylim(len(rows_order), 0)
ax3.set_yticks([])
ax3.set_xticks([0, 35, 70])
vs.clean(ax3, left=False)
ax3.tick_params(axis="x", length=1.6, pad=1.0)
ax3.set_xlabel("Named species", labelpad=1.0)
vs.declare("b_richness", "pale band plus saturated tick per row")
axh._mm = (HX0, B_Y0, CW * len(groups), RHB * len(rows_order))
letter(axh, "b", dx=-HX0 + 2.0, dy=17.0)
# 热图色标(对数)
cbx2, cby2 = HX0, B_Y0 + RHB * len(rows_order) + 6.0
for k_ in range(60):
    v = 10 ** (math.log10(1) + (math.log10(norm.vmax) - 0) * k_ / 59.0)
    axl.add_patch(Rectangle((cbx2 + 26.0 * k_ / 60.0, cby2), 26.0 / 60.0 + 0.05, 2.0, fc=vs.SEQ_CMAP(norm(v)), ec="none"))
axl.text(cbx2 - 1.2, cby2 + 1.0, "Genomes", fontsize=vs.FS, ha="right", va="center")
for v in (1, 10, 100):
    xx = cbx2 + 26.0 * math.log10(v) / math.log10(norm.vmax)
    axl.text(xx, cby2 + 2.4, str(v), fontsize=vs.FS, ha="center", va="top")
B_END = cby2 + 5.2

# ═════════════════════════ c · 样本来源 × 物种组(横向堆叠条) ═════════════════════════
SRC = st["source_order"]
sm = {(r["source"], r["group"]): int(r["n"]) for r in srcs}
assert sum(sm.values()) == st["N"] and set(k[0] for k in sm) == set(SRC) and set(k[1] for k in sm) == set(groups)
C_X0, C_W = 123.0, 43.0
C_RH = 4.7
GMAX_C = int(math.ceil(max(sum(sm[(s_, g)] for g in groups) for s_ in SRC) / 50.0) * 50)
axc = ax_mm(fig, C_X0, B_Y0, C_W, C_RH * len(SRC))
n_seg = 0
for i, s_ in enumerate(SRC):
    x = 0.0
    for g in groups:
        v = sm[(s_, g)]
        if v:
            axc.add_patch(Rectangle((x, i + 0.14), v, 0.72, fc=SP_COL(g), ec="none", lw=0, zorder=3))
            x += v
            n_seg += 1
    axl.text(C_X0 - 1.2, B_Y0 + (i + 0.5) * C_RH, s_, fontsize=vs.FS, ha="right", va="center")
axc.set_xlim(0, GMAX_C)
axc.set_ylim(len(SRC), 0)
vs.clean(axc, left=False)
axc.set_yticks([])
axc.set_xticks(list(range(0, GMAX_C + 1, 100)))
axc.tick_params(axis="x", length=1.6, pad=1.0)
axc.set_xlabel("Genomes", labelpad=1.0)
vs.declare("c", "horizontal stacked bars, one per sample source")
vs.declare("c_enc", "bar length = genomes, coloured segment = species group")
axc._mm = (C_X0, B_Y0, C_W, C_RH * len(SRC))
letter(axc, "c", dx=-C_X0 + 100.0, dy=17.0)
print("F1 c: %d 个来源 × %d 个物种组, 画出 %d 个色段; b: %d 行; 页内最低 %.1f mm (页高 %.1f)" % (len(SRC), len(groups), n_seg, len(rows_order), max(B_END, B_Y0 + C_RH * len(SRC) + 8.0), H_MM))
assert max(B_END, B_Y0 + C_RH * len(SRC) + 8.0) <= H_MM + 0.01

out = vs.save(fig, "F1")
vs.write_stats("F1")
print("saved", out, "地图高 %.1f mm" % A_H)
