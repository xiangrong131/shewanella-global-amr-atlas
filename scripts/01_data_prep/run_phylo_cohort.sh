#!/bin/bash
# 全队列(QC PASS 1,319 个基因组)的 bac120 标记基因树 —— 与 phylo/bac120_193(192 个完整/染色体级宿主)同一套做法: GTDB-Tk identify → align(--skip_gtdb_refs) → 近似 ML 树。
# 为什么要有: v12 的 F1 只有 192 个宿主; F3 的座位等位/OXA 谱系要铺在整个队列上才能看出垂直遗传(1,319 vs 192)。
# 产物: 03_results/phylo_cohort/{in/, identify/, align/, cohort.treefile(VeryFastTree, LG+Γ), cohort_iqtree_fast.treefile(IQ-TREE2 --fast, 对照)}
# 长任务(约 30–60 min), 不进 run_all_v12.sh: 产物视为输入, 与 classd_refs / f3locus 同类。
V12=${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline
G=${SHEWANELLA_DATA_DIR:-./data}
OUT=$V12/03_results/phylo_cohort
GT=${CONDA_PREFIX:-/opt/conda}/envs/gtdbtk2/bin
IQ=${CONDA_PREFIX:-/opt/conda}/envs/b01_search/bin/iqtree2
VFT=${CONDA_PREFIX:-/opt/conda}/envs/gubbins/bin/VeryFastTree
export GTDBTK_DATA_PATH=${HOME}/database/gtdb/release220
export PATH=$GT:${CONDA_PREFIX:-/opt/conda}/envs/gtdbtk2/bin:$PATH
mkdir -p $OUT/in
cd $OUT
# 1) 队列: backbone/cohort_qc.tsv 里 qc_status == PASS 的全部基因组
awk -F'\t' 'NR>1 && $NF=="PASS"{print $1}' $G/backbone/cohort_qc.tsv > pass_accessions.txt
n=$(wc -l < pass_accessions.txt); echo "PASS 基因组 $n"
[ "$n" = "1319" ] || { echo "PASS 数不是 1319, 停"; exit 1; }
while read a; do ln -sf $G/genomes/$a.fna.gz in/$a.fna.gz; done < pass_accessions.txt
ls in | wc -l
# 2) identify(24 线程, 193 个基因组 3 分钟)
nice -n 10 gtdbtk identify --genome_dir in --extension gz --out_dir identify --cpus 24 > identify.out 2>&1; rc=$?
echo "identify rc=$rc"; [ $rc -eq 0 ] || exit $rc
# 3) align: 只比对用户基因组(与 193 版一致)
nice -n 10 gtdbtk align --identify_dir identify --out_dir align --skip_gtdb_refs --cpus 24 > align.out 2>&1; rc=$?
echo "align rc=$rc"; [ $rc -eq 0 ] || exit $rc
gunzip -c align/align/gtdbtk.bac120.user_msa.fasta.gz > cohort_msa.faa
grep -c ">" cohort_msa.faa
# 4) 树: VeryFastTree(LG+Γ; 近似最大似然, 局部支持值), 再用 IQ-TREE2 --fast 做一棵对照
nice -n 10 $VFT -lg -gamma -threads 24 -spr 4 -mlacc 2 -slownni cohort_msa.faa > cohort.treefile 2> vft.log; rc=$?
echo "veryfasttree rc=$rc"; [ $rc -eq 0 ] || exit $rc
nice -n 10 $IQ -s cohort_msa.faa -m LG+G4 --fast -T 24 --prefix cohort_iqtree_fast > iqtree_fast.out 2>&1; rc=$?
echo "iqtree fast rc=$rc"
echo "PHYLO COHORT DONE"
