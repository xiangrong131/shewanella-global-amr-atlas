#!/bin/bash
# PPanGGOLiN panRGP: 191 个有 Bakta 注释的完整/染色体级基因组 → 泛基因组分区(persistent/shell/cloud) + 可塑性区域 RGP + 插入热点 spot。
# 为什么要有: v12 没跑专门的基因岛预测器(审阅 #3 与 README §5 的未决项)。panRGP 是目前基于泛基因组的 RGP/spot 预测标准做法:
# 「OXA 座位是不是基因岛 / 插入热点」从常规的 GC·签名·IS 旁证, 升级成一个独立预测器的直接回答。
# 长任务(约 20–40 min), 不进 run_all_v12.sh: 产物视为输入。
V12=${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline
G=${SHEWANELLA_DATA_DIR:-./data}
OUT=$V12/03_results/panrgp
E=${CONDA_PREFIX:-/opt/conda}/envs/atlas_ppanggolin/bin
export PATH=$E:$PATH            # mmseqs / aragorn / cmsearch 在这个 env 的 bin 里, 不 activate 时要手动进 PATH
mkdir -p $OUT $OUT/tmp
cd $OUT
: > genomes.tsv
for a in $(cat $G/ice/complete.txt); do
  f=$G/annot/$a/$a.gbff
  [ -s "$f" ] && printf "%s\t%s\n" "$a" "$f" >> genomes.tsv
done
echo "有注释的完整/染色体级基因组: $(wc -l < genomes.tsv)"
nice -n 10 $E/ppanggolin panrgp --anno genomes.tsv -o result -c 24 --basename shew -f --tmpdir $OUT/tmp > panrgp.out 2>&1; rc=$?
echo "panrgp rc=$rc"
echo "PANRGP DONE"
