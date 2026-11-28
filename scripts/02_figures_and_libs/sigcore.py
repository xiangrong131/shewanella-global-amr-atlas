# -*- coding: utf-8 -*-
"""
sigcore · 基因组签名(Karlin 二核苷酸相对丰度差 δ)与 Bakta 注释读取的公共函数(prep_signature.py · prep_locus_oxa_extra.py · prep_packing_acq.py 共用)。
坐标 1-based 闭区间。Bakta 的输出一律把 contig 改名成 contig_N, 这里按 ice/replicon/<acc>.tsv 的顺序映射回原名并逐条核对长度。
"""
import collections
import numpy as np

G = "${SHEWANELLA_DATA_DIR:-./data}"

LUT = np.full(256, 255, dtype=np.uint8)
for _i, _c in enumerate("ACGT"):
    LUT[ord(_c)] = _i
    LUT[ord(_c.lower())] = _i
_COMP = [3, 2, 1, 0]
PERM = np.array([_COMP[k % 4] * 4 + _COMP[k // 4] for k in range(16)])         # 对 (x,y) 在反向互补链上是 (comp y, comp x)


def counts(seq):
    """16 种二核苷酸的计数, 序列 + 反向互补合并(与链无关)"""
    a = LUT[np.frombuffer(seq.encode(), dtype=np.uint8)]
    ok = (a[:-1] < 4) & (a[1:] < 4)
    c = np.bincount(a[:-1][ok].astype(np.int64) * 4 + a[1:][ok], minlength=16).astype(float)
    sym = c.copy()
    np.add.at(sym, PERM, c)
    return sym


def rho(sym):
    p = sym / sym.sum()
    m = p.reshape(4, 4).sum(axis=1) + p.reshape(4, 4).sum(axis=0)
    m = m / m.sum()
    return p / np.outer(m, m).reshape(16)


def delta(sym, rg):
    return float(np.mean(np.abs(rho(sym) - rg)))


def gc_frac(seq):
    s = seq.upper()
    n = sum(s.count(c) for c in "ACGT")
    return (s.count("G") + s.count("C")) / n if n else float("nan")


def read_fasta(p, with_header=False):
    d, h, name, buf = {}, {}, None, []
    for line in open(p):
        if line.startswith(">"):
            if name:
                d[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
            h[name] = line.strip()
        else:
            buf.append(line.strip())
    if name:
        d[name] = "".join(buf)
    return (d, h) if with_header else d


def has_annot(acc):
    import os
    return os.path.exists("%s/annot/%s/%s.fna" % (G, acc, acc)) and os.path.exists("%s/annot/%s/%s.gff3" % (G, acc, acc))


def bakta_map(acc):
    """{contig_N: (原 contig 名, 长度, 复制子类型)}"""
    reps = [l.rstrip("\n").split("\t") for l in open("%s/ice/replicon/%s.tsv" % (G, acc))]
    return {"contig_%d" % (i + 1): (r[0], int(r[1]), r[2]) for i, r in enumerate(reps)}


class Annot:
    """一个基因组的 Bakta 注释: 序列(原 contig 名)· CDS 区间 · 拓扑 · 复制子类型"""

    def __init__(self, acc):
        bm = bakta_map(acc)
        seqb, hdr = read_fasta("%s/annot/%s/%s.fna" % (G, acc, acc), with_header=True)
        self.acc, self.seq, self.type, self.topology, self.cds = acc, {}, {}, {}, collections.defaultdict(list)
        for k, v in seqb.items():
            orig, L, typ = bm[k]
            assert len(v) == L, (acc, k, orig, len(v), L)
            self.seq[orig], self.type[orig] = v, typ
            self.topology[orig] = "circular" if "[topology=circular]" in hdr[k] else "linear"
        for line in open("%s/annot/%s/%s.gff3" % (G, acc, acc)):
            if line.startswith("#") or line.startswith(">"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 9 and f[2] == "CDS":
                self.cds[bm[f[0]][0]].append((int(f[3]), int(f[4])))
        for o in self.cds:
            self.cds[o].sort()


def pct(dl, lens, base, L, d, widths=(0.2, 0.4, 0.7), need=50, floor=30):
    """同一参照集里长度相近(±20%, 不够 need 个就放宽到 ±40%、±70%, 再不够用整个参照集, 参照集不足 floor 个就放弃)的 CDS 中 δ 不大于该基因的比例"""
    for w in widths:
        m = base & (lens >= (1 - w) * L) & (lens <= (1 + w) * L)
        if m.sum() >= need:
            return float((dl[m] <= d).mean()), int(m.sum())
    if base.sum() >= floor:
        return float((dl[base] <= d).mean()), int(base.sum())
    return None, int(base.sum())


class GenomeSig:
    """一个基因组的签名参照: 每个复制子自己的 ρ 与 CDS δ 分布 + 全基因组的 ρ 与 CDS δ 分布"""

    def __init__(self, acc, min_cds=150):
        self.a = Annot(acc)
        cnt = {o: counts(s) for o, s in self.a.seq.items()}
        self.rho_rep = {o: rho(c) for o, c in cnt.items()}
        self.rho_gen = rho(sum(cnt.values()))
        o_, ln, dr, dg, gcs = [], [], [], [], []
        for o, ivs in self.a.cds.items():
            for s, e in ivs:
                sub = self.a.seq[o][s - 1:e]
                if len(sub) < min_cds:
                    continue
                c = counts(sub)
                o_.append(o)
                ln.append(len(sub))
                dr.append(delta(c, self.rho_rep[o]))
                dg.append(delta(c, self.rho_gen))
                gcs.append(gc_frac(sub))
        self.cds_o, self.lens, self.d_rep, self.d_gen, self.gc = np.array(o_), np.array(ln), np.array(dr), np.array(dg), np.array(gcs)

    def gene(self, contig, s0, s1):
        s, e = min(s0, s1), max(s0, s1)
        sub = self.a.seq[contig][s - 1:e]
        L = len(sub)
        c = counts(sub)
        dr, dg = delta(c, self.rho_rep[contig]), delta(c, self.rho_gen)
        pr, nr = pct(self.d_rep, self.lens, self.cds_o == contig, L, dr)
        pg, ng = pct(self.d_gen, self.lens, np.ones(len(self.lens), dtype=bool), L, dg)
        g = gc_frac(sub)
        return dict(length=L, delta_rep=dr, pctile_rep=pr, n_ref_rep=nr, delta_gen=dg, pctile_gen=pg, n_ref_gen=ng, gc=g, gc_pctile=float((self.gc <= g).mean()))
