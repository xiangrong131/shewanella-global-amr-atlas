#!/bin/bash
# MOB-suite mob_recon: 192 个完整/染色体级基因组 → 每条复制子的 replicon/relaxase/MPF/oriT 类型、预测可动性、质粒簇号与最近的参考质粒。
# 为什么要有: 质粒骨架的类型(Inc/MOB/可动性)v12 只有 v10 的 MOB/T4SS 区域调用, 没有对质粒本身分型; F4/F5 的「质粒」是按 contig 拓扑与长度判的。
# 长任务(约 20–30 min), 不进 run_all_v12.sh: 产物视为输入。
V12=${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline
G=${SHEWANELLA_DATA_DIR:-./data}
OUT=$V12/03_results/mobrecon
E=${CONDA_PREFIX:-/opt/conda}/envs/mob_suite/bin
mkdir -p $OUT/out $OUT/bin
ln -sf ${CONDA_PREFIX:-/opt/conda}/envs/drep/bin/mash $OUT/bin/mash       # mob_recon 做质粒聚类要调 mash, 它自己的 env 里没有
export PATH=$OUT/bin:$PATH
cd $OUT
run_one() {
  a=$1
  [ -s $OUT/out/$a/contig_report.txt ] && return 0
  nice -n 10 $E/mob_recon --infile $G/gi/fna/$a.fna --outdir $OUT/out/$a --num_threads 4 --force > $OUT/out/$a.log 2>&1
}
export -f run_one; export OUT G E
cat $G/ice/complete.txt | xargs -P 12 -I{} bash -c 'run_one {}'
n=$(ls $OUT/out/*/contig_report.txt 2>/dev/null | wc -l)
echo "mob_recon 完成 $n / 192"
echo "MOBRECON DONE"
