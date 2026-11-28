#!/bin/bash
# v23: 7 个延长的代表窗口(03_results/f3locus/ext/ext_windows.fna, prep_f3_ext.py windows 写)的 Bakta 注释。长任务, 产物视为输入。
export PATH=${CONDA_PREFIX:-/opt/conda}/envs/bakta/bin:$PATH
cd ${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline/03_results/f3locus/ext
bakta --db ${HOME}/database/bakta_db/db-light --threads 8 --skip-plot --skip-crispr --force --output bakta --prefix ext --locus-tag EXT ext_windows.fna > bakta.log 2>&1
echo "rc=$?" >> bakta.log
