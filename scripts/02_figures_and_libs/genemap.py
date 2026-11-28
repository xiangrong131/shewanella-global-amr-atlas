# -*- coding: utf-8 -*-
"""
线性基因图面板(F5 d 耐药岛代表结构 · F6 c 接合元件比较): 多行基因箭头 + 相邻行同源带, 耐药基因按药物类着色并上下交替标名。
INPUT : F6: 03_results/f5ice/{ice_rows, ice_genes, ice_links}.tsv(prep_ice_maps.py) · F5: 03_results/f4fig/{isl_rows, isl_genes, isl_links}.tsv(prep_f4_acq.py)
形态出处: 多行线性基因图 + 相邻行同源带(同线性)← 40675954 Fig. 3 c; 登记见 PANEL_REFS.tsv。
行内容: 整合酶(int)· 松弛酶(MOB)· T4SS 基因簇(括号)· 耐药基因(药物类着色, 上下交替标名)· IS(箭头下细条)· 整合子 intI · 消毒剂/金属抗性。
v20: plan / draw 加可选的 min_pitch(行距下限)与 label_once —— 同源带连着的同名基因只在上一行标一次、名字都写在箭头上方(F5 d 用; 缺省 False = 原来的上下交替, S17 c 不变)。
"""
import collections, csv
from matplotlib.patches import Rectangle, Polygon, Circle
import matplotlib.patheffects as pe
import vstyle as vs
from vstyle import INK, INK2, UNKNOWN, NA, CONTEXT_COLOR, DRUG_COLOR, DRUG_ORDER, COMP_COLOR
from _pal import col
from isl_gallery import side_layout

PROJ, PW = vs.W, vs.W_MM
HALO = [pe.withStroke(linewidth=1.6, foreground="white")]
AH, TIER = 2.7, 2.85
T4_MIN = 5                                 # T4SS 基因少于 5 个的行不画括号(只有 2 个基因时首尾括号会横跨几十 kb, 看上去像完整接合模块)
ICE_COLOR = {"T4SS": col("cargo", "Conjugation"), "Relaxase": vs.ICE_GENE_COLOR["Relaxase"]}


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load(dirname, rows_f, genes_f, links_f, pick=None):
    """pick = 行号列表(按这个顺序出图), 缺省全部"""
    D = PROJ + "/03_results/" + dirname
    rows, genes, links = tsv(D + "/" + rows_f), tsv(D + "/" + genes_f), tsv(D + "/" + links_f)
    if pick is not None:
        by_id = {int(r["row"]): r for r in rows}
        rows = [by_id[k] for k in pick]
    gby = collections.defaultdict(list)
    for g in genes:
        gby[int(g["row"])].append(g)
    return rows, gby, links


def _named_above(rows, gby, links, i, g, min_link, min_pid):
    """第 i 行的基因 g 是否落在与上一行同源带的本行一侧、且上一行同带的对侧区间里有同名基因 —— 是 → 名字已在上一行标过, 本行不再重复"""
    if i == 0 or not links:
        return False
    ka, kb = int(rows[i - 1]["row"]), int(rows[i]["row"])
    mid = (float(g["start"]) + float(g["end"])) / 2.0
    for l in links:
        la, lb = int(l["row_a"]), int(l["row_b"])
        if {la, lb} != {ka, kb} or int(l["length"]) < min_link or float(l["pid"]) < min_pid:
            continue
        if la == ka:
            lo_p, hi_p = sorted((float(l["a0"]), float(l["a1"])))
            lo_c, hi_c = sorted((float(l["b0"]), float(l["b1"])))
        else:
            lo_p, hi_p = sorted((float(l["b0"]), float(l["b1"])))
            lo_c, hi_c = sorted((float(l["a0"]), float(l["a1"])))
        if lo_c <= mid <= hi_c and any(h["label"] == g["label"] and lo_p <= (float(h["start"]) + float(h["end"])) / 2.0 <= hi_p for h in gby[ka]):
            return True
    return False


def plan(rows, gby, x0, x1, lab_w, top=6.0, bp_scale=None, up_extra=2.2, label_once=False, links=None, min_link=1500, min_pid=90.0, min_pitch=None, x_hi=None):
    """先排版(几何与文字位置): 每行的上下文字层数 → 行高 → 纵坐标。bp_scale = 共用的比例尺上限(bp), 缺省取最长行。"""
    x_hi = PW - 0.8 if x_hi is None else x_hi                  # v23: 标签右界(缺省 = 页宽 − 0.8; 面板不从页左缘起时由调用方给)
    bp_max = (bp_scale or max(int(r["length"]) for r in rows)) * 1.01
    sc = (x1 - x0) / bp_max
    lay, y, prev_yc = {}, top, None
    for ri, r in enumerate(rows):
        k = int(r["row"])
        items = []
        for g in gby[k]:
            if g["typ"] == "IS":
                continue
            nm = g["label"]
            if (g["cls"].startswith("ARG:") and nm) or g["cls"] == "intI":
                if label_once and _named_above(rows, gby, links, ri, g, min_link, min_pid):
                    continue
                items.append(((float(g["start"]) + float(g["end"])) / 2.0 * sc + x0, nm))
        items.sort()
        seen, uniq = set(), []
        for x, l_ in items:
            key = (l_, round(x, 1))
            if key in seen:
                continue
            seen.add(key)
            uniq.append((x, l_))
        if label_once:                                       # 名字都写在箭头上方(多层), 下方不写
            up, nu = side_layout(uniq, lab_w + 1.0, x_hi) if uniq else ([], 0)
            dn, nd = [], 0
        else:
            up, nu = side_layout(uniq[0::2], lab_w + 1.0, x_hi)
            dn, nd = side_layout(uniq[1::2], lab_w + 1.0, x_hi)
        has_t4 = sum(1 for g in gby[k] if g["cls"] == "T4SS") >= T4_MIN
        above = (up_extra if has_t4 else 1.0) + TIER * nu
        below = 1.4 + TIER * nd
        yc = y + above + AH / 2.0
        if min_pitch and prev_yc is not None and yc - prev_yc < min_pitch:     # min_pitch: 相邻两行基因线之间的距离下限(两行行标签与同源带要的高度); 缺省 None = 原来
            y += min_pitch - (yc - prev_yc)
            yc = y + above + AH / 2.0
        prev_yc = yc
        lay[k] = dict(yc=yc, up=up, dn=dn, has_t4=has_t4)
        y += above + AH + below + 0.4
    return dict(sc=sc, bp_max=bp_max, lay=lay, y_end=y, x0=x0, x1=x1)


def draw(ax, rows, gby, links, pl, row_label, decl_prefix="c", min_link=1500, min_pid=90.0, replicon_style="color", label_once=False):
    """在 axes(xlim 0..PW, ylim H..0 的毫米坐标)里画。row_label(r) → (第一行, 第二行) 行标签文字。"""
    sc, lay, X0 = pl["sc"], pl["lay"], pl["x0"]
    MGE_COLOR = col("cargo", "MGE")
    METAL_COLOR = col("cargo", "Metal")
    ARGC = {k: DRUG_COLOR[k] for k in DRUG_ORDER}
    idx = {int(r["row"]): i for i, r in enumerate(rows)}
    for l in links:
        a, b = int(l["row_a"]), int(l["row_b"])
        if a not in lay or b not in lay or int(l["length"]) < min_link or float(l["pid"]) < min_pid:
            continue
        if abs(idx[a] - idx[b]) != 1:
            continue
        if idx[a] < idx[b]:
            ya, yb = lay[a]["yc"] + AH / 2.0, lay[b]["yc"] - AH / 2.0
        else:
            ya, yb = lay[a]["yc"] - AH / 2.0, lay[b]["yc"] + AH / 2.0
        ax.add_patch(Polygon([(X0 + float(l["a0"]) * sc, ya), (X0 + float(l["a1"]) * sc, ya), (X0 + float(l["b1"]) * sc, yb), (X0 + float(l["b0"]) * sc, yb)], closed=True, fc=vs.ribbon_rgb(l["pid"]),
                             ec="none", alpha=0.95, zorder=1, lw=0))
    vs.declare(decl_prefix + "_ribbon", "pale-blue homology ribbons between adjacent rows")
    for r in rows:
        k = int(r["row"])
        yc, L = lay[k]["yc"], int(r["length"])
        ax.plot([X0, X0 + L * sc], [yc, yc], color=UNKNOWN, lw=0.25, zorder=1)
        t4 = []
        for g in sorted(gby[k], key=lambda g: g["typ"] == "IS"):
            x0, x1 = X0 + float(g["start"]) * sc, X0 + float(g["end"]) * sc
            if g["typ"] == "IS":
                ax.add_patch(Rectangle((x0, yc + AH / 2.0 + 0.15), x1 - x0, 0.55, fc=MGE_COLOR, ec="none", zorder=2))
                continue
            cls = g["cls"]
            if cls.startswith("ARG:"):
                c = ARGC.get(cls[4:], ARGC["Other drug classes"])
            elif cls == "T4SS":
                c = ICE_COLOR["T4SS"]
                t4.append((x0, x1))
            elif cls == "Relaxase":
                c = ICE_COLOR["Relaxase"]
            elif cls == "Integrase":
                c = INK
            elif cls == "intI":
                c = CONTEXT_COLOR["integron"]
            elif cls == "MGE":
                c = MGE_COLOR
            elif cls == "STRESS":
                c = METAL_COLOR
            else:
                c = NA
            hl = min(0.9, 0.6 * (x1 - x0))
            if g["strand"] == "+":
                pts = [(x0, yc - AH / 2), (x1 - hl, yc - AH / 2), (x1, yc), (x1 - hl, yc + AH / 2), (x0, yc + AH / 2)]
            else:
                pts = [(x1, yc - AH / 2), (x0 + hl, yc - AH / 2), (x0, yc), (x0 + hl, yc + AH / 2), (x1, yc + AH / 2)]
            ax.add_patch(Polygon(pts, closed=True, fc=c, ec="none", zorder=3, lw=0))
        if len(t4) >= T4_MIN:
            xa, xb = min(a for a, _ in t4), max(b for _, b in t4)
            yb_ = yc - AH / 2.0 - 0.9
            ax.plot([xa, xa, xb, xb], [yb_ + 0.5, yb_, yb_, yb_ + 0.5], color=ICE_COLOR["T4SS"], lw=0.6, zorder=4)
        base_up = yc - AH / 2.0 - (1.9 if lay[k]["has_t4"] else 0.9)
        for xg, xt, name, t in lay[k]["up"]:
            ytxt = base_up - TIER * t
            if t or abs(xt - xg) > 0.5:
                ax.plot([xg, xt], [yc - AH / 2.0 - 0.1, ytxt + 0.1], color=UNKNOWN, lw=0.25, zorder=2)
            ax.text(xt, ytxt, name, fontsize=vs.FS, ha="center", va="bottom", color=INK, style="italic", path_effects=HALO, zorder=6)
        for xg, xt, name, t in lay[k]["dn"]:
            ytxt = yc + AH / 2.0 + 1.5 + TIER * t
            if t or abs(xt - xg) > 0.5:
                ax.plot([xg, xt], [yc + AH / 2.0 + 0.1, ytxt - 0.1], color=UNKNOWN, lw=0.25, zorder=2)
            ax.text(xt, ytxt, name, fontsize=vs.FS, ha="center", va="top", color=INK, style="italic", path_effects=HALO, zorder=6)
        l1, l2 = row_label(r)
        if replicon_style == "strip":                      # v23: 与 F5 a 左缘『复制子』色带同色同形(质粒 = 深石板灰, 染色体 = 浅灰), 不另造图例
            ax.add_patch(Rectangle((1.2, yc - 1.2 - 0.95), 1.9, 1.9, fc=(INK2 if r["location"] == "plasmid" else UNKNOWN), ec="none"))
        elif replicon_style == "shape":                      # 质粒 = 圆, 染色体 = 方块(与 F5 a 的节点形状一致, 中性墨色, 不占颜色)
            if r["location"] == "plasmid":
                ax.add_patch(Circle((2.15, yc - 1.2), 1.0, fc=INK2, ec="none"))
            else:
                ax.add_patch(Rectangle((1.2, yc - 1.2 - 0.95), 1.9, 1.9, fc=INK2, ec="none"))
        else:
            ax.add_patch(Rectangle((1.2, yc - 0.95 - 1.2), 1.9, 1.9, fc=COMP_COLOR[r["location"]], ec="none"))
        ax.text(4.4, yc - 1.2 if l2 else yc, l1, fontsize=vs.FS, ha="left", va="center", color=INK, style="italic")
        if l2:
            ax.text(4.4, yc + 1.9, l2, fontsize=vs.FS, ha="left", va="center", color=INK2)
    vs.declare(decl_prefix + "_arrow", "gene-arrow rows coloured by gene class")
    if any(p["has_t4"] for p in lay.values()):
        vs.declare(decl_prefix + "_t4ss", "bracket over the T4SS gene cluster; system type in the row label")
    vs.declare(decl_prefix + "_names", "resistance gene names above the arrows, once per ribbon-linked gene" if label_once else "resistance gene names alternating above and below the arrows")
    vs.declare(decl_prefix + "_is", "ISEScan insertion sequences as thin bars under the arrows")
    ybar = pl["y_end"] + 0.6
    kb = 10 if pl["bp_max"] > 60000 else 5
    ax.plot([X0, X0 + kb * 1000 * sc], [ybar, ybar], color=INK, lw=0.8, solid_capstyle="butt")
    ax.text(X0 + kb * 500 * sc, ybar + 0.8, "%d kb" % kb, fontsize=vs.FS, ha="center", va="top")
    return ybar + 4.0
