#!/usr/bin/env python3
"""v18 文献检索: Europe PMC 搜 Shewanella / 染色体 D 类酶 / 抗性基因起源 / 同类公共基因组调研, 列出有 PMC 全文的候选(只列, 不下载)。
INPUT  : 内置查询表
OUTPUT : 04_figures/_lit_fetch/search_results.tsv(query · pmid · pmcid · year · journal · isOA · cited · title)
"""
import json, sys, time, urllib.parse, urllib.request
OUT = '${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline/04_figures/_lit_fetch/search_results.tsv'
UA = {'User-Agent': 'Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 Chrome/124 Safari/537.36'}
QS = [
 ('L1_oxa48_origin', 'Shewanella AND (OXA-48 OR OXA-181 OR OXA-199 OR "OXA-48-like" OR oxacillinase) AND (chromosom* OR progenitor OR origin)'),
 ('L1_xiamenensis', '"Shewanella xiamenensis" AND (resistance OR genome OR carbapenem*)'),
 ('L1_algae', '"Shewanella algae" AND (genome OR resistance OR qnrA OR "OXA-55")'),
 ('L1_genus_amr', 'Shewanella AND ("antimicrobial resistance" OR resistome OR "antibiotic resistance genes") AND (genom* OR "whole genome")'),
 ('L1_mge', 'Shewanella AND ("integrative conjugative element" OR "genomic island" OR transposon OR "insertion sequence") AND resistance'),
 ('L1_classD', '"class D" AND (beta-lactamase OR carbapenemase) AND (phylogen* OR evolution OR "intrinsic") AND (Shewanella OR Acinetobacter OR environmental)'),
 ('L2_progenitor', '(progenitor OR "origin of" OR "environmental origin") AND ("mobile resistance genes" OR "acquired resistance genes" OR "carbapenemase genes") AND (genom* OR phylogen*)'),
 ('L2_intrinsic', '("intrinsic resistome" OR "intrinsic resistance genes" OR "chromosomal beta-lactamase") AND (genus OR species) AND ("public genomes" OR "genomes" OR comparative)'),
 ('L2_oxa51', '"OXA-51" AND (Acinetobacter) AND (genomic OR phylogen* OR "insertion sequence" OR ISAba1) AND (genomes OR variants)'),
 ('L2_congruence', '("gene tree" OR "phylogenetic congruence" OR cophylogeny OR tanglegram) AND ("resistance gene" OR "beta-lactamase") AND ("species tree" OR host OR vertical)'),
 ('L2_mst', '("minimum spanning tree" OR GrapeTree OR "allele") AND (OXA-48 OR carbapenemase) AND (variants OR alleles OR phylogeny)'),
 ('L2_public_genomes', '("public genomes" OR "publicly available genomes" OR "NCBI genomes") AND ("antimicrobial resistance genes") AND (genus OR "environmental" OR "aquatic") AND (prevalence OR distribution)'),
]
def get(url):
    last = None
    for i in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60) as r:
                return r.read().decode('utf-8', 'replace')
        except Exception as e:
            last = e; time.sleep(2 + 2 * i)
    raise RuntimeError(f'{url}: {last}')
rows, seen = [], set()
for name, q in QS:
    p = urllib.parse.urlencode({'query': f'({q}) AND OPEN_ACCESS:y AND (SRC:MED)', 'format': 'json', 'resultType': 'lite', 'pageSize': 25, 'sort': 'CITED desc'})
    d = json.loads(get('https://www.ebi.ac.uk/europepmc/webservices/rest/search?' + p))
    res = d['resultList']['result']
    print(f'== {name}: {d.get("hitCount")} hits (show {len(res)})')
    for r in res:
        pm = r.get('pmid') or r.get('id')
        rows.append((name, pm, r.get('pmcid', ''), r.get('pubYear', ''), (r.get('journalTitle') or '')[:40], r.get('isOpenAccess', ''), r.get('citedByCount', ''), (r.get('title') or '').replace('\t', ' ')))
        if pm in seen: continue
        seen.add(pm)
        print(f'  {pm}\t{r.get("pmcid","")}\t{r.get("pubYear","")}\t{(r.get("journalTitle") or "")[:28]}\tcited={r.get("citedByCount","")}\t{(r.get("title") or "")[:110]}')
with open(OUT, 'w', encoding='utf-8') as fh:
    fh.write('query\tpmid\tpmcid\tyear\tjournal\tisOA\tcited\ttitle\n')
    for r in rows:
        fh.write('\t'.join(str(x) for x in r) + '\n')
print('rows', len(rows), 'unique', len(seen))
