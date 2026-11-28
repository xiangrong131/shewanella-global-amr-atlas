#!/bin/bash
# blaNDM 窗口(86 个, 03_results/f_ndm1/windows/ids.fna)的 Bakta 注释 + ISEScan —— 长任务(几分钟), 不进 run_all_v12.sh, 产物视为输入; 与 f3locus/windows 同一做法。
export PATH=${CONDA_PREFIX:-/opt/conda}/envs/bakta/bin:$PATH
cd ${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline/03_results/f_ndm1/windows
nice -n 10 bakta --db ${HOME}/database/bakta_db/db-light --threads 8 --skip-plot --skip-crispr --force --output bakta --prefix win --locus-tag NDM ids.fna > bakta.log 2>&1
echo "bakta rc=$?" >> bakta.log
export PATH=${CONDA_PREFIX:-/opt/conda}/envs/isescan/bin:$PATH
nice -n 10 isescan.py --seqfile ids.fna --output isescan --nthread 4 > isescan.log 2>&1
echo "isescan rc=$?" >> isescan.log
echo "NDM1 WINDOWS ANNOTATION DONE"
