#!/bin/bash
# 临床 blaOXA-48 质粒窗口的 ISEScan(长任务, 产物视为输入): 先跑 prep_clinical_census.py 写出 census/windows.fna
export PATH=${CONDA_PREFIX:-/opt/conda}/envs/isescan/bin:$PATH
cd ${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline/03_results/f3ctx/ref_tn1999/census
isescan.py --seqfile windows.fna --output isescan --nthread 8 > isescan.log 2>&1
echo "rc=$?" >> isescan.log
