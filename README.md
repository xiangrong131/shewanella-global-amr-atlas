# Species-associated class D β-lactamases and cross-genus resistance island sharing in 1,431 public *Shewanella* genomes

Code, parameter configurations, and key derived audit datasets accompanying the *BMC Microbiology* Research manuscript:

> **Species-associated class D β-lactamases and cross-genus resistance island sharing in 1,431 public *Shewanella* genomes**  
> Senhong Ying†, Lanxin Zhang†, Xuan Wu, Zhirong Zhang, Rongzhong Huang‡, and Rong Xiang‡  
> The Second Affiliated Hospital of Chongqing Medical University, Chongqing, China  
> Corresponding authors: `rzhuang@hospital.cqmu.edu.cn`, `xiangrong@hospital.cqmu.edu.cn`  
> Repository: https://github.com/xiangrong131/shewanella-global-amr-atlas

## Repository Structure (v1.0.0)

| Directory / File | Files | Description |
|---|---:|---|
| `scripts/01_data_prep/` | 81 | Core bioinformatic workflows and data preparation scripts (QC, skani ANI, AMRFinderPlus resistome classification, phylogenetic parsimony & held-out BioProject prediction, class D protein phylogeny, conserved *pcp*–regulator locus scan, *bla*NDM-1 windows, resistance island network, PLSDB 2025 searches, IncC Mash network, PPanGGOLiN/panRGP). |
| `scripts/02_figures_and_libs/` | 22 | Main figure (`fig_f1.py`–`fig_f5_new.py`), supplementary figure (`fig_s1.py`–`fig_s10.py`), and shared plotting/layout helper libraries plus locked palette `PALETTE_V12.tsv`. |
| `scripts/03_revision_r1_audits/` | 8 | Revision R1 harmonization (`run_r1_harmonize_figs.py`, excluding 8 named intrinsic OXA-548-like symbols from acquired totals), multi-criterion & sampling-unit sensitivity (`rev1_core_audits.py`), island parameter sensitivity & masked clustering (`rev2_island_sensitivity.py`), replicon-stratified PLSDB 2025 mobile/plasmid controls & AMR/IS-masked IncC backbone validation (`rev3_plsdb_controls_and_incc.py`), and submission QA scripts. |
| `scripts/04_typography_and_qa/` | 5 | R/Cairo vector typography overlay (`format_figure_typography.R`), PDF container operator verifier (`pdf_typography_container.py`), and stroke-width invariance verifier (`technical_figure_fix.py`). |
| `derived_results/` | 7 | Harmonized genome-level carrier tables (`227/1,319` PASS; `235/1,431` all assemblies), sampling-unit audit table across 28 traits, and JSON summaries underlying Additional file 1 (Tables S2 and S8–S13). |
| `environment.yml` | 1 | Conda/Bioconda software manifest matching Additional file 1: Table S7. |
| `SHA256SUMS.json` | 1 | SHA-256 cryptographic manifest of all files in release `v1.0.0`. |

## Reproducibility Quick Start

1. Download the 1,431 public *Shewanella* genome assemblies listed by NCBI accession in `Additional_file_1.xlsx` (`S1_assemblies`) via NCBI Datasets (`datasets download genome accession`).
2. Install dependencies from `environment.yml` (exact tool and database versions in `Additional_file_1.xlsx: S7_software`).
3. Run the core pipeline and Revision R1 harmonization/sensitivity audits:
   ```bash
   export SHEWANELLA_DATA_DIR=/path/to/shewanella_data
   bash scripts/01_data_prep/run_all_v12.sh
   python3 scripts/03_revision_r1_audits/run_r1_harmonize_figs.py
   python3 scripts/03_revision_r1_audits/rev1_core_audits.py
   python3 scripts/03_revision_r1_audits/rev2_island_sensitivity.py
   python3 scripts/03_revision_r1_audits/rev3_plsdb_controls_and_incc.py
   ```

## License

Released under the [MIT License](LICENSE).
