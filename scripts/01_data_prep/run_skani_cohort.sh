#!/bin/bash
# 全队列(QC PASS 1,319 个基因组)两两 ANI(skani 0.3.1 triangle, --medium 适合 N50 较小的草图装配; --no-learned-ani 关掉 MAG 回归校正, 克隆级 ANI 要原值), 稀疏输出只留 AF >= 50% 的基因组对。
# 为什么要有: 种内谱系(克隆群)的定义 —— MLST 方案只覆盖 S. algae 支系, 其余 100 多个种没有 ST; 用统一的全基因组 ANI 单连接聚类给每个基因组一个谱系号,
#   阈值用 MLST 的同 ST / 异 ST 基因组对校准(prep_lineage.py)。长任务, 不进 run_all_v12.sh, 产物视为输入。
# 产物: 03_results/f_lineage/{genome_list.txt, ani_sparse.tsv, skani.log}
V12=${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline
G=${SHEWANELLA_DATA_DIR:-./data}
OUT=$V12/03_results/f_lineage
mkdir -p $OUT
cd $OUT
n=$(wc -l < $V12/03_results/phylo_cohort/pass_accessions.txt)
[ "$n" = "1319" ] || { echo "PASS 数不是 1319, 停"; exit 1; }
awk -v g=$G '{print g"/genomes/"$1".fna.gz"}' $V12/03_results/phylo_cohort/pass_accessions.txt > genome_list.txt
nice -n 10 ${CONDA_PREFIX:-/opt/conda}/envs/b01_search/bin/skani triangle -l genome_list.txt -t 8 -E --min-af 50 --medium --no-learned-ani -o ani_sparse.tsv > skani.log 2>&1; rc=$?
echo "skani rc=$rc  lines=$(wc -l < ani_sparse.tsv)"
echo "SKANI DONE"
