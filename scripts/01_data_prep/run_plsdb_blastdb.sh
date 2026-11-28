#!/bin/bash
# PLSDB 2025(72,556 条质粒, 7.4 GB)的 BLAST 库, 建在项目目录里(不往共享数据库目录里写)。
# 为什么要有: v12 的耐药岛/质粒只和自己比; 要回答「这些岛在别的属的质粒里有没有一样的」(HGT 弦图/岛网络的外部节点)必须搜一个质粒库。
V12=${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline
OUT=$V12/03_results/plsdb_blast
mkdir -p $OUT
cd $OUT
nice -n 10 ${CONDA_PREFIX:-/opt/conda}/bin/makeblastdb -in ${HOME}/database/plasmid_db/01_plsdb/sequences.fasta -dbtype nucl -out plsdb2025 -title plsdb2025 > makeblastdb.out 2>&1; rc=$?
echo "makeblastdb rc=$rc"
echo "PLSDB BLASTDB DONE"
