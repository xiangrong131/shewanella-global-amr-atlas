#!/bin/bash
# 每类 blaNDM 结构的代表窗口所对应的共识 PLSDB 质粒区段(v24: 共识质粒; v20–v23: 代表窗口的并列第一个质粒)(03_results/f_ndm1/sv/ref_regions.fna)的 Bakta 注释 + ISEScan —— 长任务(几十秒), 不进 run_all_v12.sh, 产物视为输入。
export PATH=${CONDA_PREFIX:-/opt/conda}/envs/bakta/bin:$PATH
cd ${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline/03_results/f_ndm1/sv
md5sum ref_regions.fna | cut -d' ' -f1 > ref_annotation_input.md5      # v24: prep_ndm1_maps.py 核对产物是对当前 ref_regions.fna 跑的(缓存的长任务产物会静默过期)
nice -n 10 bakta --db ${HOME}/database/bakta_db/db-light --threads 8 --skip-plot --skip-crispr --force --output bakta_ref --prefix ref --locus-tag REF ref_regions.fna > bakta_ref.log 2>&1
echo "bakta rc=$?" >> bakta_ref.log
export PATH=${CONDA_PREFIX:-/opt/conda}/envs/isescan/bin:$PATH
nice -n 10 isescan.py --seqfile ref_regions.fna --output isescan_ref --nthread 4 > isescan_ref.log 2>&1
echo "isescan rc=$?" >> isescan_ref.log
# v24: AMRFinderPlus(与 Shewanella 行同一把尺: -n --plus), 原先单独跑、没写进脚本
export PATH=${CONDA_PREFIX:-/opt/conda}/envs/amrfinder/bin:$PATH
nice -n 10 amrfinder -n ref_regions.fna --plus --threads 4 --name ref -o amr_ref.tsv > amr_ref.log 2>&1
echo "amrfinder rc=$?" >> amr_ref.log
echo "NDM1 REF REGIONS ANNOTATION DONE"
