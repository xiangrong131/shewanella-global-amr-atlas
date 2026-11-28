#!/bin/bash
# v12 一键重跑: 备料(prep) → 出图(fig) → 图注 → 机检门 → 形态出处台账与门 R → 溯源页 → 台账 → README。
# 每一步显式判 rc, 失败即停(本工具里 set -e 不可靠, 所以不靠它)。
#
# 不含的长任务(产物视为输入, 各自的脚本在对应目录里):
#   · 参考锚定的 D 类酶蛋白 ML 树(IQ-TREE)      03_results/classd_refs/run_tree.sh
#   · eggNOG-mapper 注释(区域 CDS 的 COG)         03_results/cog/ 与 03_results/f3sv/run_emapper.sh
#   · 座位窗口与临床质粒窗口的 Bakta 注释 + ISEScan  03_results/f3locus/windows/(run_bakta.sh · run_isescan.sh)· 03_results/f3ctx/ref_tn1999/
#   · PLSDB 全部 blaOXA-48 质粒窗口的 ISEScan       05_scripts/run_isescan_census.sh(先由 prep_clinical_census.py 写窗口)
#   · 192 个完整基因组的 IntegronFinder             03_results/f4ctx/integron/
#   · v26 的长任务(产物视为输入): F4 c 的 16 条 blaNDM-1 序列对 PLSDB 2025 的 blastn 05_scripts/run_f4_origin_blast.py → 03_results/f_ndm1/origin_blast/(prep_f4_origin.py 核对 STAMP 与当前 windows.tsv 一致; 重跑约 5–10 分钟)
#   · v25 的联网一步(产物视为输入): F4 c 的复制子拓扑 05_scripts/prep_f4_topology.py(NCBI esummary; 写 03_results/f_ndm1/panels/replicon_topology.tsv; prep_f4_replicons.py 逐行核对它)
#   · 上游: prep_classd_refs.py · prep_cog_inputs.py(它们喂给上面的长任务, 重跑没有意义)
#   · v12b 的长任务(产物视为输入): 全队列 bac120 标记基因树 05_scripts/run_phylo_cohort.sh → 03_results/phylo_cohort/ · 种内泛基因组与岛预测 05_scripts/run_panrgp_species.sh → 03_results/panrgp_sp/
#     · 192 个基因组的 MOB-suite 质粒分型 05_scripts/run_mobrecon.sh → 03_results/mobrecon/ · PLSDB 2025 的 BLAST 库 05_scripts/run_plsdb_blastdb.sh → 03_results/plsdb_blast/
#   · v20 的长任务(产物视为输入): 全队列 PubMLST Shewanella 方案分型 05_scripts/run_mlst_cohort.sh → 03_results/f_lineage/mlst_raw.tsv · 全队列两两 ANI 05_scripts/run_skani_cohort.sh → 03_results/f_lineage/ani_sparse.tsv
#     · blaNDM 窗口的 Bakta + ISEScan 05_scripts/run_bakta_ndm1.sh → 03_results/f_ndm1/windows/ · 每类结构的最近 PLSDB 质粒区段的 Bakta + ISEScan(+ AMRFinderPlus -n --plus 写 sv/amr_ref.tsv)05_scripts/run_bakta_ndm1_ref.sh → 03_results/f_ndm1/sv/
#   · v23 的长任务(产物视为输入): F3 c 的延长窗口 05_scripts/prep_f3_ext.py windows(写 03_results/f3locus/ext/ext_windows.fna)→ 05_scripts/run_bakta_f3ext.sh(Bakta db-light)→ 03_results/f3locus/ext/bakta/;
#     之后 prep_f3_ext.py genes(下面的备料, 在 prep_f3_locus 之前)把延长注释并进原注释
#
# 用法: bash run_all_v12.sh            全流程(备料 + 出图 + 门 + 台账 + README)
#       bash run_all_v12.sh figs        只重画 + 门 + 溯源页 + README(不重做备料与台账)
# 环境: PYTHONHASHSEED 默认 0; 做确定性对照时第二次换一个值(PYTHONHASHSEED=7 bash run_all_v12.sh)
V12=${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline
cd $V12/05_scripts || exit 1
PY=${CONDA_PREFIX:-/opt/conda}/envs/figplot/bin/python
PA=${CONDA_PREFIX:-/opt/conda}/envs/annotation/bin/python
PB=${CONDA_PREFIX:-/opt/conda}/envs/bgc_post/bin/python           # 需要 yaml + PIL + fitz
export MPLCONFIGDIR=$(mktemp -d)
export PYTHONHASHSEED=${PYTHONHASHSEED:-0}
LOG=$V12/03_results/run_all_v12.log
: > $LOG
T0=$(date +%s)
step() {
  local name=$1; shift
  local t1=$(date +%s)
  echo "── $name" | tee -a $LOG
  "$@" >> $LOG 2>&1
  local rc=$?
  echo "   rc=$rc ($(( $(date +%s) - t1 )) s)" | tee -a $LOG
  if [ $rc -ne 0 ]; then echo "FAILED: $name (见 $LOG)"; exit $rc; fi
}
MODE=${1:-all}
echo "PYTHONHASHSEED=$PYTHONHASHSEED MODE=$MODE" | tee -a $LOG
if [ "$MODE" = "all" ]; then
  # 沿用 v11 的备料(S1–S4 与 F1/F2 的输入)
  for f in prep_f1 prep_f2 prep_f4 prep_f5 prep_f5d prep_f6 prep_f7 prep_f3 prep_f3sv; do step $f nice -n 10 $PY $f.py; done
  # v12 备料: D 类酶的元件上下文 → 座位普查与结构变体 → IS 密度 · 基因树对宿主树 · 临床对照 → 耐药基因的元件上下文与岛 → 出图用表
  for f in prep_oxa_elements prep_locus_scan prep_locus_states prep_locus_windows prep_locus_sv prep_is_density prep_congruence prep_clinical_ref prep_clinical_census \
           prep_arg_elements prep_signature prep_locus_oxa_extra prep_packing_acq prep_is_ecdf prep_region_cargo prep_arg_islands; do
    step $f nice -n 10 $PY $f.py
  done
  step prep_f3_ext_genes nice -n 10 $PY prep_f3_ext.py genes          # v23: 延长窗口的 Bakta 注释并进原注释(接缝 = 调控因子外端); 须在 prep_f3_locus 之前
  for f in prep_f3_locus prep_f3_genemap prep_f4_acq prep_f5_maps; do
    step $f nice -n 10 $PY $f.py
  done
  # v12b 备料(主图 F3–F5 重做): 全队列树上的等位演化 → 基因树对宿主树 → 耐药岛相似网络 → PLSDB 匹配 → 载体 → 质粒网络与特征 → 接合元件基因图 → 种内泛基因组解析
  step prep_cohort_asr nice -n 10 $PY prep_cohort_asr.py
  step prep_locus_cophylo nice -n 10 $PY prep_locus_cophylo.py
  step prep_cophylo_tangle nice -n 10 $PY prep_cophylo_tangle.py
  step prep_island_net nice -n 10 $PA prep_island_net.py
  step prep_island_plsdb nice -n 10 $PA prep_island_plsdb.py
  step prep_island_plsdb_ctrl nice -n 10 $PA prep_island_plsdb_ctrl.py
  step prep_arg_vectors nice -n 10 $PY prep_arg_vectors.py
  step prep_plasmid_net nice -n 10 $PA prep_plasmid_net.py
  step prep_plasmid_features nice -n 10 $PY prep_plasmid_features.py
  step prep_ice_maps nice -n 10 $PY prep_ice_maps.py
  step prep_panrgp_parse nice -n 10 $PY prep_panrgp_parse.py
  # v13 备料(主图 F1/F2/F3/F5 重做): 耐药组按物种·来源·BioProject 的逐基因组汇总与来源检验 → D 类酶等位最小生成树 → 112 个完整基因组的对接图 → IncC 质粒树
  step prep_resistome_landscape nice -n 10 $PY prep_resistome_landscape.py
  step prep_f2_cooccur nice -n 10 $PY prep_f2_cooccur.py            # v23: F2 c 的获得性决定子两两共现(读 f1r 的表)
  step prep_allele_mst nice -n 10 $PY prep_allele_mst.py
  step prep_tangle_complete nice -n 10 $PY prep_tangle_complete.py
  step prep_incc_tree nice -n 10 $PY prep_incc_tree.py
  step scan_cache_check nice -n 10 $PY check_scan_cache.py   # prep_locus_scan 的 tblastn 结果是缓存: 抽 24 个基因组重跑并逐字节比较
  # v20 备料(两层对照 + NDM-1 主角): 树上状态改变数(内源 vs 获得性)→ 谱系 / ST 层 → blaNDM 窗口 → PLSDB → 结构类型 → 线性基因图数据 → 骨架屏蔽对照 → 三联表
  step prep_gains nice -n 10 $PY prep_gains.py
  step prep_lineage nice -n 10 $PY prep_lineage.py
  step prep_ndm1_windows nice -n 10 $PY prep_ndm1_windows.py
  step prep_ndm1_plsdb nice -n 10 $PA prep_ndm1_plsdb.py
  step prep_ndm1_sv nice -n 10 $PY prep_ndm1_sv.py
  step prep_ndm1_maps nice -n 10 $PY prep_ndm1_maps.py
  step prep_f4_panels nice -n 10 $PY prep_f4_panels.py             # v24: F4 b / c 的『携带者谱系 × 结构类型』表与 d 的完整基因组复制子表(读 sv · lineage · f1r · f4ctx)
  step prep_f4_tree nice -n 10 $PY prep_f4_tree.py                 # v25: F4 b 的携带者子树(全队列树剪枝, 真枝长)与对齐轨道(读 f3asr 树 · sv · lineage · f1r)
  step prep_f4_replicons nice -n 10 $PY prep_f4_replicons.py       # v25: F4 c 的复制子特征(耐药基因 · IS · 骨架模块; 读 replicon_topology.tsv · arg_context · mobrecon · isescan); v26 起 c 不再画它们, 表仍生成(IncC 型 · 拓扑进 prep_f4_origin 与台账); v27: c 撤出图面, 本表仍生成(台账 N4 核对), 图不读
  step prep_f4_origin nice -n 10 $PY prep_f4_origin.py             # v26: F4 c 的逐段着色(16 条 blaNDM-1 序列 × PLSDB 2025: 与别的属的质粒一致 / 只与别的 Shewanella 质粒一致 / 没有; 读 origin_blast/ · windows · amrfinder_all); v27: c 撤出图面, 本表仍生成(台账核对 · 正文引用), 图不读
  step prep_island_masked nice -n 10 $PA prep_island_masked.py
  step triad_v20 nice -n 10 $PY triad_v20.py
fi
for n in f1 f2 f3 f4 f5 s1 s2 s3 s4 s5 s6 s7 s8 s9 s10; do step fig_$n $PY fig_$n.py; done      # v30: 补充图 17 → 10 张(新旧对照见 README 第 23 条); 主图不再依赖补充图的先后
step captions $PY make_captions.py
step gates_selftest $PA gates_v12.py --selftest          # 每道门先在已知坏样本上证明抓得到
step gates $PA gates_v12.py
step panel_refs_selftest $PB make_panel_refs.py --selftest
step panel_refs $PB make_panel_refs.py                   # 台账: 逐行对 atlas 真图库核实
step panel_refs_roundtrip $PB make_panel_refs.py --roundtrip
step panel_ref_gate_selftest $PB f_panel_ref_gate.py --selftest
step panel_ref_gate $PB f_panel_ref_gate.py              # 门 R: 各图声明的逐元素核对
step provenance_sheets $PB f_provenance_sheet.py
if [ "$MODE" = "all" ]; then step ledger $PY prep_results_ledger.py; fi
step readme $PA make_readme_v12.py
echo "ALL DONE ($(( $(date +%s) - T0 )) s)" | tee -a $LOG
