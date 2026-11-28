#!/bin/bash
# 物种级 panRGP: 逐物种建泛基因组(PPanGGOLiN 2.3.0 默认 80% identity / 80% coverage)→ 预测 RGP 与插入热点 spot → 导出表。
# 为什么不是属级: 191 个基因组横跨 40 多个种, persistent 只剩 912 个家族(核心基因被按种拆开), RGP 吞掉 87.7% 的 CDS, 预测没有解释力 → 改用种内泛基因组。
# INPUT : 03_results/panrgp/genomes.tsv(191 个有 Bakta 注释的完整/染色体级基因组)· backbone/cohort_qc.tsv(ani_species)
# OUTPUT: 03_results/panrgp_sp/<sp>/{genomes.tsv, result/shew.h5, out/*.tsv}
G=${SHEWANELLA_DATA_DIR:-./data}
V=$G/v12_pipeline
E=${CONDA_PREFIX:-/opt/conda}/envs/atlas_ppanggolin/bin
PY=${CONDA_PREFIX:-/opt/conda}/envs/figplot/bin/python
export PATH=$E:$PATH
P=$V/03_results/panrgp_sp
mkdir -p $P
$PY - <<EOF
import csv, os
G="$G"; P="$P"
sp={r["accession"]:r["ani_species"] for r in csv.DictReader(open(G+"/backbone/cohort_qc.tsv"),delimiter="\t")}
want={"algae":"Shewanella algae","baltica":"Shewanella baltica","putrefaciens":"Shewanella putrefaciens","xiamenensis":"Shewanella xiamenensis"}
rows=[l.rstrip("\n").split("\t") for l in open("$V/03_results/panrgp/genomes.tsv") if l.strip()]
for k,name in want.items():
    os.makedirs(P+"/"+k+"/tmp",exist_ok=True)
    sel=[r for r in rows if sp.get(r[0])==name]
    with open(P+"/"+k+"/genomes.tsv","w") as fh:
        for r in sel:
            fh.write("\t".join(r)+"\n")
    print(k,len(sel))
EOF
for k in algae baltica putrefaciens xiamenensis; do
  cd $P/$k
  if [ ! -s result/shew.h5 ]; then
    ppanggolin panrgp --anno genomes.tsv -o result -c 12 --basename shew -f --tmpdir $P/$k/tmp --no_flat_files --disable_prog_bar > panrgp.out 2>&1
    echo "$k panrgp rc=$?" >> $P/run.log
  fi
  if [ -s result/shew.h5 ] && [ ! -s out/spots.tsv ]; then
    ppanggolin write_pangenome -p result/shew.h5 -o out --regions --regions_families --spots --borders --families_tsv --stats --partitions -c 8 -f --disable_prog_bar > write.log 2>&1
    echo "$k write rc=$?" >> $P/run.log
  fi
done
echo "ALL DONE" >> $P/run.log
