#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT : v12 03_results/f3sv/{rows,genes}.tsv + inputs.faa(11 个物种×谱系代表座位的邻域蛋白) · v10 source_data/F2_unique_membership.tsv
        genomes/<acc>.fna.gz(全部 1,431 个基因组) · backbone/cohort_qc.tsv
OUTPUT: 03_results/f3locus/{queries.faa, blast/<acc>.tsv, scan_summary.json}

D 类酶座位占据扫描 · 第 1 步 = 对每个基因组做 tblastn。
座位: 肽酶 C15(pcp, OXA 左邻) —— [D 类酶] —— 下游调控因子(OXA 右邻, 与 pcp 同向); 11 个代表座位里基因顺序完全相同(gshB-rsmE-endA-sprT-pcp-OXA-调控因子)。
查询 = 3 个谱系代表(OXA-55-like: H0057 S. algae · OXA-48-like: H0123 S. xiamenensis · OXA-548-like: H0087 S. baltica)的 pcp、调控因子与 OXA 蛋白
        + 1 个 OXA-900-like(S. putrefaciens)代表 OXA 蛋白(其座位是否同一座位本身是问题, 不预设)。
每个基因组一次 tblastn(多进程), 结果缓存; 第 2 步(prep_locus_states.py)判状态。
"""
import collections, csv, gzip, os, subprocess, sys, json
from multiprocessing import Pool

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
V10 = G + "/GigaScience_revision_v10_20260930"
OUT = V + "/03_results/f3locus"
BL = OUT + "/blast"
TMP = OUT + "/tmp"
os.makedirs(BL, exist_ok=True)
os.makedirs(TMP, exist_ok=True)
TBLASTN = "${CONDA_PREFIX:-/opt/conda}/bin/tblastn"
NPROC = 12


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_faa(p):
    d, name, buf = {}, None, []
    for line in open(p):
        if line.startswith(">"):
            if name:
                d[name] = "".join(buf)
            name, buf = line[1:].strip().split()[0], []
        else:
            buf.append(line.strip())
    if name:
        d[name] = "".join(buf)
    return d


def build_queries():
    rows = {r["seq_id"]: r for r in tsv(V + "/03_results/f3sv/rows.tsv")}
    genes = tsv(V + "/03_results/f3sv/genes.tsv")
    faa = read_faa(V + "/03_results/f3sv/inputs.faa")
    by = collections.defaultdict(list)
    for g in genes:
        by[g["seq_id"]].append(g)
    q = {}
    plan = [("H0057", "OXA55"), ("H0123", "OXA48"), ("H0087", "OXA548")]
    for sid, tag in plan:
        gs = sorted(by[sid], key=lambda g: int(g["start"]))
        fi = [i for i, g in enumerate(gs) if g["focal"] == "1"]
        assert len(fi) == 1
        i = fi[0]
        pcp = gs[i - 1]
        reg = gs[i + 1]
        assert "Peptidase C15" in pcp["product"], (sid, pcp["product"])
        assert reg["strand"] == "-" and reg["cog_group"] == "Transcription", (sid, reg["product"], reg["strand"], reg["cog_group"])
        for role, g in (("pcp", pcp), ("reg", reg), ("oxa", gs[i])):
            q["%s_%s" % (role, tag)] = faa[g["feat_id"]]
    # OXA-900-like 代表(S. putrefaciens): 取 v10 membership 里 symbol=blaOXA 且物种为 putrefaciens 的代表蛋白 —— 蛋白序列由 classd_refs/combined.faa 给出
    comb = read_faa(V + "/03_results/classd_refs/combined.faa")
    tips = tsv(V + "/03_results/f3/tips.tsv")
    c900 = [t for t in tips if t["kind"] == "S" and t["lineage"] == "OXA-900-like"]
    assert c900
    rep900 = max(c900, key=lambda t: int(t["n_sequences"]))
    key = [k for k in comb if k.endswith(rep900["id"]) or rep900["id"] in k]
    assert key, rep900["id"]
    q["oxa_OXA900"] = comb[key[0]]
    return q, rep900["id"]


def write_queries():
    q, rep900 = build_queries()
    with open(OUT + "/queries.faa", "w") as fh:
        for k, v in q.items():
            fh.write(">%s\n%s\n" % (k, v))
    return q, rep900


def run_one(acc):
    out = "%s/%s.tsv" % (BL, acc)
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return acc, 0
    fna = "%s/%s.fna" % (TMP, acc)
    with gzip.open("%s/genomes/%s.fna.gz" % (G, acc), "rb") as fi, open(fna, "wb") as fo:
        fo.write(fi.read())
    cmd = [TBLASTN, "-query", OUT + "/queries.faa", "-subject", fna, "-evalue", "1e-8", "-max_hsps", "6", "-seg", "no",
           "-outfmt", "6 qseqid sseqid pident length qlen qstart qend sstart send evalue bitscore", "-out", out + ".part"]
    rc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE).returncode
    os.remove(fna)
    if rc == 0:
        with open(out + ".part") as fi, open(out, "w") as fo:
            txt = fi.read()
            fo.write(txt if txt else "# no hits\n")
        os.remove(out + ".part")
    return acc, rc


if __name__ == "__main__":
    q, rep900 = write_queries()
    print("queries:", {k: len(v) for k, v in q.items()}, "OXA-900-like rep:", rep900)
    qc = tsv(G + "/backbone/cohort_qc.tsv")
    accs = [r["accession"] for r in qc]
    only = sys.argv[1] if len(sys.argv) > 1 else "all"
    if only == "complete":
        cset = set(l.strip() for l in open(G + "/ice/complete.txt") if l.strip())
        accs = [a for a in accs if a in cset]
    print("genomes:", len(accs))
    with Pool(NPROC) as pool:
        res = pool.map(run_one, accs, chunksize=4)
    bad = [a for a, rc in res if rc != 0]
    json.dump(dict(n_genomes=len(accs), failed=bad, queries={k: len(v) for k, v in q.items()}, oxa900_rep=rep900), open(OUT + "/scan_summary.json", "w"), indent=1)
    print("done; failed:", bad)
