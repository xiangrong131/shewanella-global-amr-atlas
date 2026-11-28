#!/bin/bash
# 全队列(QC PASS 1,319 个基因组)的 PubMLST Shewanella 方案分型(mlst 2.32.2, 离线库 2025-12-29 版, 8 位点: 16S_rRNA adk atpB guaA gyrB mdh recA rpoS; 92 个 ST)。
# 为什么要有: 用户问「什么重要的 ST 型」—— 项目里从没跑过 MLST。官方方案存在(Martín-Rodríguez 2019, FEMS Microbiol Ecol), 但只为 S. algae 支系做的,
#   所以先在整队列上量出「多少个基因组出得了 ST、失败的原因是什么」, 再决定怎么用(见 prep_lineage.py)。不自建等位编号冒充 ST。
# 产物: 03_results/f_lineage/{mlst_raw.tsv, mlst_novel.fa, mlst.log}  —— 长任务(几分钟), 不进 run_all_v12.sh, 产物视为输入。
V12=${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline
G=${SHEWANELLA_DATA_DIR:-./data}
OUT=$V12/03_results/f_lineage
mkdir -p $OUT
cd $OUT
export PATH=${CONDA_PREFIX:-/opt/conda}/envs/mlst32/bin:$PATH
n=$(wc -l < $V12/03_results/phylo_cohort/pass_accessions.txt)
[ "$n" = "1319" ] || { echo "PASS 数不是 1319, 停"; exit 1; }
FILES=$(awk -v g=$G '{print g"/genomes/"$1".fna.gz"}' $V12/03_results/phylo_cohort/pass_accessions.txt)
nice -n 10 mlst --scheme shewanella --threads 8 --novel mlst_novel.fa $FILES > mlst_raw.tsv 2> mlst.log; rc=$?
echo "mlst rc=$rc  lines=$(wc -l < mlst_raw.tsv)"
echo "MLST DONE"
