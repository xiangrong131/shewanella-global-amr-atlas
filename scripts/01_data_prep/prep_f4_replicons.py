#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v25 · F4 c 的数据: 完整基因组里 blaNDM-1 所在的 10 条复制子上的特征(耐药基因 · 插入序列 · 质粒骨架模块), 坐标 = 把环状复制子以 blaNDM-1 为 0 展开后的位置(kb)。
INPUT : 03_results/f_ndm1/panels/{replicon.tsv, replicon_topology.tsv}(前者 prep_f4_panels.py; 后者 prep_f4_topology.py, NCBI 记录的 topology)· 03_results/f4ctx/arg_context.tsv ·
        03_results/mobrecon/out/<acc>/{contig_report.txt, biomarkers.blast.txt}(MOB-suite mob_recon)· <G>/gi/isescan/<acc>/fna/<acc>.fna.tsv(ISEScan)
OUTPUT: 03_results/f_ndm1/panels/{replicon_features.tsv, replicon_rows.tsv, replicon_stats.json}

坐标: 复制子长 L、blaNDM-1 的中点 p, 特征中点 c → x = ((c - p + L/2) mod L) - L/2, 落在 (-L/2, L/2]; 与 blaNDM-1 相对的一点是两端(只对环状成立, 10 条在 NCBI 记录里都是 circular, 见 replicon_topology.tsv;
      前置断言)。跨过这个切点的特征拆成两段。染色体(4.7 Mb)只取 blaNDM-1 两侧各 VIEW_HALF_KB 的一段。
特征: arg = arg_context.tsv 里这条复制子上的全部 AMRFinderPlus 命中; is = ISEScan 的全部命中(完整 c 与部分 p 都画); backbone = MOB-suite 的 biomarkers.blast.txt
      (replicon 复制 · relaxase 松弛酶 · mate-pair-formation T4SS 的 MPF 基因 · oriT); 没有 biomarkers 文件 = MOB-suite 没检出任何骨架标记(三条复制子), 不是没跑。
最近的已知质粒 = mob_recon contig_report 的 mash_nearest_neighbor(MOB-suite 参考库里 Mash 距离最近且在其截断值内的质粒); 宿主目由它的物种名映射, '-' = 无。
"""
import collections, csv, json, os

G = "${SHEWANELLA_DATA_DIR:-./data}"
V = G + "/v12_pipeline"
R = V + "/03_results"
P = R + "/f_ndm1/panels"
VIEW_HALF_KB = 130.0
HOST_OF = {"Shewanella": "Shewanella", "Escherichia": "Enterobacterales", "Klebsiella": "Enterobacterales", "Salmonella": "Enterobacterales", "Enterobacter": "Enterobacterales",
           "Citrobacter": "Enterobacterales", "Providencia": "Enterobacterales", "Proteus": "Enterobacterales", "Serratia": "Enterobacterales"}
HOST_RANK = {"Enterobacterales": 0, "Shewanella": 1, "none": 2}
BB_KIND = {"replicon": "rep", "relaxase": "relaxase", "mate-pair-formation": "mpf", "oriT": "orit"}


def tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


rep = tsv(P + "/replicon.tsv")
topo = {r["accession"]: r for r in tsv(P + "/replicon_topology.tsv")}
assert len(rep) == 10 and set(topo) == {r["accession"] for r in rep}
for r in rep:
    assert topo[r["accession"]]["contig"] == r["contig"] and int(topo[r["accession"]]["slen"]) == int(r["replicon_bp"]), r
    assert topo[r["accession"]]["topology"] == "circular", ("复制子不是环状, 展开不成立", r["accession"], topo[r["accession"]]["topology"])
argc = collections.defaultdict(list)
for r in tsv(R + "/f4ctx/arg_context.tsv"):
    argc[(r["accession"], r["contig"])].append(r)
feats, rows = [], []


def unroll(s, e, p, L):
    """特征 [s, e](1 基, 闭区间)→ 以 blaNDM-1 中点 p 为 0 的环状展开坐标段列表 [(x0, x1)](bp; 跨切点则两段)。"""
    def w(c):
        return ((c - p + L / 2.0) % L) - L / 2.0
    a, b = w(s), w(e)
    if b >= a - 1e-9 and (e - s) < L / 2.0:
        return [(a, b)]
    half = L / 2.0                                                    # 跨切点: 拆成 [a, half] 与 [-half, b]
    return [(a, half), (-half, b)]


for r in rep:
    a, c, L = r["accession"], r["contig"], int(r["replicon_bp"])
    ndm = [x for x in argc[(a, c)] if x["symbol"] == "blaNDM-1"]
    assert len(ndm) == 1, (a, c, len(ndm))
    p = (int(ndm[0]["start"]) + int(ndm[0]["stop"])) / 2.0
    half_kb = min(L / 2000.0, VIEW_HALF_KB)
    cr = [x for x in tsv(R + "/mobrecon/out/%s/contig_report.txt" % a) if x["contig_id"].split()[0] == c]
    assert len(cr) == 1, (a, c, len(cr))
    cr = cr[0]

    def add(kind, name, cls, s, e):
        for k, (x0, x1) in enumerate(unroll(s, e, p, L)):
            feats.append(dict(accession=a, contig=c, kind=kind, name=name, cls=cls, start=s, end=e, x0=x0 / 1000.0, x1=x1 / 1000.0, part=k))

    for x in argc[(a, c)]:
        add("arg", x["symbol"], x["drug_class"], int(x["start"]), int(x["stop"]))
    isf = V + "/../gi/isescan/%s/fna/%s.fna.tsv" % (a, a)
    for x in tsv(isf):
        if x["seqID"] == c:
            add("is", x["family"], x["type"], int(x["isBegin"]), int(x["isEnd"]))
    bmf = R + "/mobrecon/out/%s/biomarkers.blast.txt" % a
    has_bm = os.path.exists(bmf)
    if has_bm:
        for x in tsv(bmf):
            if x["sseqid"].split()[0] == c:
                s_, e_ = sorted((int(x["sstart"]), int(x["send"])))
                add(BB_KIND[x["biomarker"]], x["qseqid"].split("|")[-1], x["biomarker"], s_, e_)
    nn_name = cr["mash_neighbor_identification"]
    nn_genus = nn_name.split()[0] if nn_name != "-" else "-"
    assert nn_genus == "-" or nn_genus in HOST_OF, ("最近质粒的属没有宿主目映射", a, nn_name)
    host = HOST_OF.get(nn_genus, "none")
    rows.append(dict(accession=a, group=r["group"], contig=c, location=r["location"], replicon_bp=L, topology=topo[a]["topology"], ndm_mid=p, view_half_kb=half_kb,
                     mob_molecule=cr["molecule_type"], mob_cluster=cr["primary_cluster_id"], rep_types=cr["rep_type(s)"], relaxase=cr["relaxase_type(s)"], mpf=cr["mpf_type"], orit=cr["orit_type(s)"],
                     mobility=cr["predicted_mobility"], has_biomarkers=int(has_bm), nn_acc=cr["mash_nearest_neighbor"], nn_dist=cr["mash_neighbor_distance"], nn_name=nn_name, nn_host=host))
rows.sort(key=lambda r: (r["location"] == "chromosome", HOST_RANK[r["nn_host"]], r["replicon_bp"], r["accession"]))
for i, r in enumerate(rows):
    r["order"] = i
cnt = collections.Counter()
for f in feats:
    cnt[(f["accession"], f["kind"])] += 1
fcols = ["accession", "contig", "kind", "name", "cls", "start", "end", "x0", "x1", "part"]
with open(P + "/replicon_features.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\t".join(fcols) + "\n")
    for f in sorted(feats, key=lambda f: (f["accession"], f["kind"], f["start"], f["part"], f["name"])):
        fh.write("\t".join(("%.4f" % f[k]) if k in ("x0", "x1") else str(f[k]) for k in fcols) + "\n")
rcols = ["order", "accession", "group", "contig", "location", "replicon_bp", "topology", "ndm_mid", "view_half_kb", "mob_molecule", "mob_cluster", "rep_types", "relaxase", "mpf", "orit", "mobility",
         "has_biomarkers", "nn_acc", "nn_dist", "nn_name", "nn_host", "n_arg", "n_arg_view", "n_is_view", "n_backbone_view"]
for r in rows:
    mine = [f for f in feats if f["accession"] == r["accession"]]
    inview = lambda f: min(abs(f["x0"]), abs(f["x1"])) <= r["view_half_kb"] or (f["x0"] <= 0.0 <= f["x1"])
    r["n_arg"] = sum(1 for f in mine if f["kind"] == "arg" and f["part"] == 0)
    r["n_arg_view"] = sum(1 for f in mine if f["kind"] == "arg" and inview(f))
    r["n_is_view"] = sum(1 for f in mine if f["kind"] == "is" and inview(f))
    r["n_backbone_view"] = sum(1 for f in mine if f["kind"] in ("rep", "relaxase", "mpf", "orit") and inview(f))
with open(P + "/replicon_rows.tsv", "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\t".join(rcols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[k]) for k in rcols) + "\n")
plas = [r for r in rows if r["location"] == "plasmid"]
stats = dict(n=len(rows), n_plasmid=len(plas), n_circular=sum(1 for r in rows if r["topology"] == "circular"), view_half_kb=VIEW_HALF_KB,
             n_arg_min_max=[min(r["n_arg"] for r in rows), max(r["n_arg"] for r in rows)], n_arg_plasmid_min_max=[min(r["n_arg"] for r in plas), max(r["n_arg"] for r in plas)],
             hosts=dict(collections.Counter(r["nn_host"] for r in rows)), n_incc=sum(1 for r in rows if "IncC" in r["rep_types"]),
             nn_dist_by_host={h: [float(r["nn_dist"]) for r in rows if r["nn_host"] == h] for h in ("Enterobacterales", "Shewanella")},
             n_with_backbone_marker=sum(1 for r in rows if r["has_biomarkers"] and r["n_backbone_view"] > 0), n_no_biomarker_file=sum(1 for r in rows if not r["has_biomarkers"]),
             n_split_features=sum(1 for f in feats if f["part"] == 1), feature_counts={k: sum(1 for f in feats if f["kind"] == k and f["part"] == 0) for k in ("arg", "is", "rep", "relaxase", "mpf", "orit")})
json.dump(stats, open(P + "/replicon_stats.json", "w"), ensure_ascii=False, indent=1)
print(json.dumps(stats, ensure_ascii=False))
for r in rows:
    print(r["order"], r["accession"], r["location"], r["replicon_bp"], r["nn_host"], r["nn_dist"], r["rep_types"], "arg", r["n_arg"], r["n_arg_view"], "is", r["n_is_view"], "bb", r["n_backbone_view"])
