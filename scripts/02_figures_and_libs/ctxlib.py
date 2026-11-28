# -*- coding: utf-8 -*-
"""
ctxlib · 基因座与可动元件关系的公共函数(prep_oxa_elements.py 与 prep_arg_elements.py 共用)。
坐标一律 1-based 闭区间; 环形复制子的距离取绕回较小者; 跨原点的元件区间在读入时拆成两段。
"""
import csv, os
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"
V10 = G + "/GigaScience_revision_v10_20260930"


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# 看家基因锚点(核心基因对照用): Bakta 注释里产物名属于核糖体蛋白 · RNA 聚合酶 α/β/β' · DNA 促旋酶 A/B · 延伸因子 Tu/G · ATP 合酶亚基 · 翻译起始因子 · DnaK/DnaJ · 60 kDa 伴侣蛋白 · NusA/NusG
import re
HK_RE = re.compile(r"^(30S|50S) ribosomal protein |^DNA-directed RNA polymerase subunit (alpha|beta|beta')$|^DNA gyrase subunit [AB]$|^Elongation factor (Tu|G)$|^ATP synthase subunit |"
                   r"^Translation initiation factor IF-[123]$|^Chaperone protein (DnaK|DnaJ)$|^60 kDa chaperonin$|^Transcription (termination/antitermination|termination) (protein|factor) Nus[AG]$")


def has_annot(acc):
    return os.path.exists("%s/annot/%s/%s.fna" % (G, acc, acc)) and os.path.exists("%s/annot/%s/%s.gff3" % (G, acc, acc))


def load_trna(acc):
    """{原 contig 名: [(起, 止)]}: Bakta 注释里的 tRNA 特征"""
    import collections
    reps = [l.rstrip("\n").split("\t") for l in open("%s/ice/replicon/%s.tsv" % (G, acc))]
    bm = {"contig_%d" % (i + 1): r[0] for i, r in enumerate(reps)}
    out = collections.defaultdict(list)
    for line in open("%s/annot/%s/%s.gff3" % (G, acc, acc)):
        if line.startswith("#") or line.startswith(">"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) >= 9 and f[2] == "tRNA":
            out[bm[f[0]]].append((int(f[3]), int(f[4])))
    return out


def load_core_anchors(acc):
    """[(原 contig 名, 起, 止)]: 该基因组 Bakta 注释里的看家基因 CDS(contig_N 按 ice/replicon 顺序映射回原名)"""
    reps = [l.rstrip("\n").split("\t") for l in open("%s/ice/replicon/%s.tsv" % (G, acc))]
    bm = {"contig_%d" % (i + 1): r[0] for i, r in enumerate(reps)}
    out = []
    for line in open("%s/annot/%s/%s.gff3" % (G, acc, acc)):
        if line.startswith("#") or line.startswith(">"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS":
            continue
        m = re.search(r"(?:^|;)product=([^;]*)", f[8])
        if m and HK_RE.search(m.group(1)):
            out.append((bm[f[0]], int(f[3]), int(f[4])))
    return out


def split_wrap(a, b, L):
    return [(a, b)] if a <= b else [(a, L), (1, b)]


def load_elements():
    """ICE / IME / dCONJ 边界(v10 的 99 个有边界区域) → {(acc, replicon): [(a, b, id, type, location)]}"""
    import collections
    regions = tsv(V10 + "/evidence/mobile/bounded_regions_99.tsv")
    assert len(regions) == 99
    out = collections.defaultdict(list)
    for r in regions:
        L = int(r["replicon_bp"])
        for a, b in split_wrap(int(r["bound_start"]), int(r["bound_stop"]), L):
            out[(r["accession"], r["replicon"])].append((a, b, r["system_id"], r["type"], r["location"]))
    return out


def load_proviruses_is(accs):
    """geNomad provirus 与 ISEScan IS 区间; 返回 (PROV, IS, 缺 geNomad 的 acc 列表, 缺 ISEScan 的 acc 列表)"""
    import collections
    PROV, IS = collections.defaultdict(list), collections.defaultdict(list)
    no_geno, no_is = [], []
    for acc in accs:
        pp = "%s/gi/genomad/%s/%s_find_proviruses/%s_provirus.tsv" % (G, acc, acc, acc)
        if os.path.exists(pp):
            for r in tsv(pp):
                PROV[(acc, r["source_seq"])].append((int(r["start"]), int(r["end"]), r["seq_name"], "provirus", ""))
        else:
            no_geno.append(acc)
        ip = "%s/gi/isescan/%s/fna/%s.fna.tsv" % (G, acc, acc)
        if os.path.exists(ip):
            for r in tsv(ip):
                a, b = sorted((int(r["isBegin"]), int(r["isEnd"])))
                IS[(acc, r["seqID"])].append((a, b, r["cluster"], r["family"], ""))
        else:
            no_is.append(acc)
    return PROV, IS, no_geno, no_is


def load_replicons(accs):
    rep = {}
    for acc in accs:
        for line in open("%s/ice/replicon/%s.tsv" % (G, acc)):
            f = line.rstrip("\n").split("\t")
            rep[(acc, f[0])] = (int(f[1]), f[2])
    return rep


def circ_gap(a, b, s, e, L, circular=True):
    """区间 [a,b] 与 [s,e] 的最小间隙(重叠 = 0); 环形则取绕回的较小者。"""
    def lin(a, b, s, e):
        if b < s:
            return s - b
        if a > e:
            return a - e
        return 0
    g = lin(a, b, s, e)
    if circular and g > 0:
        g = min(g, lin(a + L, b + L, s, e), lin(a - L, b - L, s, e))
    return g


def nearest(intervals, a, b, L, circular):
    best = (None, None)
    for (s, e, ident, kind, loc) in intervals:
        g = circ_gap(a, b, s, e, L, circular)
        if best[0] is None or g < best[0]:
            best = (g, (ident, kind, loc))
    return best


def cover_fraction(intervals, L, g, d, circular):
    """随机放一个长度 g 的基因(起点均匀), 它与某元件的间隙 <= d 的概率(精确; 用布尔数组)。"""
    arr = np.zeros(L, dtype=bool)
    for (s, e, *_r) in intervals:
        lo, hi = s - d - g + 1, e + d
        n = hi - lo + 1
        if n >= L:
            arr[:] = True
            continue
        if circular:
            lo0 = (lo - 1) % L
            if lo0 + n <= L:
                arr[lo0:lo0 + n] = True
            else:
                arr[lo0:] = True
                arr[:lo0 + n - L] = True
        else:
            arr[max(lo, 1) - 1:min(hi, L)] = True
    return float(arr.mean())


def poisson_binomial(ps):
    dist = np.array([1.0])
    for p in ps:
        dist = np.convolve(dist, [1 - p, p])
    return dist


def circular_span(ivs, L):
    """同一个结构(如一个整合子)的各元件 [(a,b)] 在环形复制子上的最短覆盖弧, 以线性片段返回。
    不能直接取 min/max: 跨原点的结构会被误算成覆盖整条复制子(IntegronFinder 的 GCF_023159095.1 就因此得到 4.66 Mb 的假跨度)。"""
    pts = sorted(ivs)
    n = len(pts)
    if n == 1:
        return [pts[0]]
    ends_max = []
    m = pts[0][1]
    for a, b in pts:
        m = max(m, b)
        ends_max.append(m)
    gaps = [pts[i + 1][0] - ends_max[i] for i in range(n - 1)]
    wrap = pts[0][0] + L - ends_max[-1]
    k = max(range(n - 1), key=lambda i: gaps[i]) if n > 1 else 0
    if n == 1 or (n > 1 and wrap >= gaps[k]):
        return [(pts[0][0], ends_max[-1])]
    return [(pts[k + 1][0], L), (1, ends_max[k])]
