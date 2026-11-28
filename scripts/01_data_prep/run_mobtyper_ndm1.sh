#!/bin/bash
# blaNDM 窗口的 18 条最近 PLSDB 质粒(03_results/f_ndm1/best_plasmids.fna, prep_ndm1_plsdb.py 写)的 MOB-typer 分型: replicon / relaxase / MPF / 可动性。
# 长任务(几十秒), 不进 run_all_v12.sh, 产物视为输入(mob_typer 需要 mash 在 PATH 里: 用 drep 环境的那份, 与 run_mobrecon.sh 同一做法)。
W=${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline/03_results/f_ndm1
E=${CONDA_PREFIX:-/opt/conda}/envs/mob_suite/bin
mkdir -p $W/mobtyper_bin
ln -sf ${CONDA_PREFIX:-/opt/conda}/envs/drep/bin/mash $W/mobtyper_bin/mash
cd $W
PATH=$W/mobtyper_bin:$PATH nice -n 10 $E/mob_typer --infile best_plasmids.fna --out_file mobtyper.tsv --multi --num_threads 4 > mobtyper.log 2>&1
echo "mob_typer rc=$?"
echo "NDM1 MOBTYPER DONE"
