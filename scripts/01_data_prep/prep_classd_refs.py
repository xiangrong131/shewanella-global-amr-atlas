#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
INPUT  : AMRFinderPlus 2026-05-15.1 AMRProt.fa(NCBI 参考蛋白, 表头第 4 段=等位名, 第 5 段=NCBI 家族名)
         —— 与给队列做 AMR 注释的是**同一个库版本**(amrfinder 的 latest → 2026-05-15.1; 2026-03-24.1 缺 13 条已被
            v10 membership 引用的 OXA-548 家族新等位, 用它挑参考会让参考集与注释口径错位)
         tree/classD.faa(876 条) · v10 source_data/V10_F2_protein_representatives.tsv(248 个完全相同代表)
OUTPUT : 03_results/classd_refs/{combined.faa, ref_set.tsv, rep_set.tsv, SELECTION.json}

为什么: 现在的 D 类酶树只有本属序列, 且 IQ-TREE 的根是任意的 —— 读者问「这些酶与已知 OXA 家族是什么关系」时图上答不出来。
给树加**已知家族的参考序列**, 参考集按 NCBI 的家族标签**客观**选, 不凭我记忆挑:
  ① 每个 NCBI 家族(*_fam)取创始等位(等位名 == 家族名去掉 _fam); 缺创始等位则取编号最小者
  ② OXA-48 家族加已知变体(含本属来源的 OXA-54/-199/-547/-1435), OXA-55 家族与 OXA-548 家族取全部成员
  ③ 每个本属代表的**最近已收录等位**(AMRFinderPlus 报告的 closest reference accession, v10 membership 里
     representative 自己那一行), 不论其家族名是什么 —— 这是上一版漏掉 OXA-900(泛类 blaOXA, 12 个 S. putrefaciens
     代表的最近等位)的原因: 旧规则只收 *_fam 家族
  ④ 蛋白序列完全相同的参考只留一条; 与 248 个本属代表完全相同的参考也标注(不删, 作锚)
不按家族整体选: 家族名不是 *_fam 的泛类(blaOXA / blaOXA-PR / -var / VL06); 它们只经 ③ 以"某代表的最近等位"入选。
"""
import collections, csv, json, re, os

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/GigaScience_revision_v10_20260930"
W = G + "/v12_pipeline/03_results/classd_refs"
DBVER = "2026-05-15.1"
AMR = "${CONDA_PREFIX:-/opt/conda}/envs/amrfinder/share/amrfinderplus/data/%s/AMRProt.fa" % DBVER
OXA48_NAMED = {"blaOXA-%d" % n for n in (48, 54, 162, 163, 181, 199, 204, 232, 244, 370, 405, 436, 535, 547, 1435)}
FULL_FAMILIES = {"blaOXA-55_fam", "blaOXA-548_fam"}


def fasta(p):
    d, h, k = collections.OrderedDict(), None, None
    for ln in open(p):
        ln = ln.rstrip("\n")
        if ln.startswith(">"):
            h = ln[1:]
            d[h] = []
        elif h:
            d[h].append(ln.strip())
    return collections.OrderedDict((a, "".join(b)) for a, b in d.items())


allref = []
for h, s in fasta(AMR).items():
    f = h.split("|")
    if len(f) > 5 and f[3].startswith("blaOXA"):
        allref.append(dict(acc=f[0], symbol=f[3], family=f[4], seq=s.replace("*", "")))
fams = collections.defaultdict(list)
for r in allref:
    if r["family"].endswith("_fam"):
        fams[r["family"]].append(r)


def num(sym):
    m = re.search(r"(\d+)", sym)
    return int(m.group(1)) if m else 10 ** 9


sel, why = collections.OrderedDict(), {}
for fam, mem in sorted(fams.items(), key=lambda kv: num(kv[0])):
    founder = [m for m in mem if m["symbol"] == fam[:-4]]
    pick = founder[0] if founder else min(mem, key=lambda m: num(m["symbol"]))
    sel[pick["acc"]] = pick
    why[pick["acc"]] = "family founder" if founder else "family lowest-numbered allele (no founder entry)"
_have = {r["symbol"] for r in fams["blaOXA-48_fam"]}
assert OXA48_NAMED <= _have, "OXA-48 家族里缺: %s" % sorted(OXA48_NAMED - _have)
for r in fams["blaOXA-48_fam"]:
    if r["symbol"] in OXA48_NAMED and r["acc"] not in sel:
        sel[r["acc"]] = r; why[r["acc"]] = "named OXA-48-family variant"
for fam in FULL_FAMILIES:
    for r in fams[fam]:
        if r["acc"] not in sel:
            sel[r["acc"]] = r; why[r["acc"]] = "all members of " + fam
# ③ 每个代表的最近已收录等位(v10 membership 中 representative==seq_id 的行)
byacc = {r["acc"]: r for r in allref}
mem = list(csv.DictReader(open(V + "/source_data/F2_unique_membership.tsv"), delimiter="\t"))
closest = collections.defaultdict(list)
for m in mem:
    if m["representative"] == m["seq_id"]:
        closest[m["closest_ref"]].append(m["representative"])
assert sum(len(v) for v in closest.values()) == 248, "代表行数不是 248"
absent = sorted(set(closest) - set(byacc))
assert not absent, "closest_ref 不在 %s 的 AMRProt: %s" % (DBVER, absent)
n_closest_new = 0
for acc, reps_ in closest.items():
    if acc not in sel:
        sel[acc] = byacc[acc]; why[acc] = "closest catalogued allele of %d representatives" % len(reps_); n_closest_new += 1
    else:
        why[acc] += " (also closest allele of %d representatives)" % len(reps_)
seen, ref = {}, []
for acc, r in sel.items():
    if r["seq"] in seen:
        why[seen[r["seq"]]] += " (also identical: %s)" % r["symbol"]
        continue
    seen[r["seq"]] = acc
    ref.append(r)

rep_rows = list(csv.DictReader(open(V + "/source_data/V10_F2_protein_representatives.tsv"), delimiter="\t"))
rep_ids = {r["seq_id"] for r in rep_rows}
tree_seq = {h.split("|")[0]: s for h, s in fasta(G + "/tree/classD.faa").items()}
missing = rep_ids - set(tree_seq)
assert not missing, "代表序列不在 tree/classD.faa: %s" % sorted(missing)[:5]
assert len(rep_rows) == 248

seqs = {}
with open(W + "/combined.faa", "w") as fh:
    for r in rep_rows:
        nm = "S|%s" % r["seq_id"]
        fh.write(">%s\n%s\n" % (nm, tree_seq[r["seq_id"]])); seqs[nm] = tree_seq[r["seq_id"]]
    for r in ref:
        nm = "REF|%s|%s|%s" % (r["acc"], r["symbol"], r["family"])
        fh.write(">%s\n%s\n" % (nm, r["seq"])); seqs[nm] = r["seq"]
with open(W + "/ref_set.tsv", "w") as fh:
    fh.write("acc\tsymbol\tfamily\tn_family_members\twhy\n")
    for r in ref:
        fh.write("%s\t%s\t%s\t%d\t%s\n" % (r["acc"], r["symbol"], r["family"], len(fams[r["family"]]), why[r["acc"]]))
with open(W + "/rep_set.tsv", "w") as fh:
    fh.write("seq_id\tn_sequences\tn_hosts\tn_species\tn_projects\tspecies\tsymbols\tfamily_label\tgroup\n")
    for r in rep_rows:
        fh.write("\t".join(r[k] for k in ("seq_id", "n_sequences", "n_hosts", "n_species", "n_projects", "species", "symbols", "family_label", "group")) + "\n")
info = dict(amrfinder_db=DBVER, n_closest_alleles=len(closest), n_closest_alleles_added_beyond_rules_1_2=n_closest_new, n_ref_pool=len(allref), n_families=len(fams), n_ref_selected=len(ref), n_reps=len(rep_rows), n_total=len(seqs),
            ref_by_reason=dict(collections.Counter(w.split(" (")[0] for w in why.values())))
json.dump(info, open(W + "/SELECTION.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(info, ensure_ascii=False))
