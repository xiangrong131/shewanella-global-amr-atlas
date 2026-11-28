#!/usr/bin/env python3
"""Assemble Additional_file_1.xlsx (R1: harmonized Tables S1-S7 + new Tables S8-S13 + README + Dictionary).

Strictly read-only on ${SHEWANELLA_DATA_DIR:-./data}/;
writes strictly inside ${SHEWANELLA_R1_DIR:-./r1_work}/04_manuscript/.
"""
import csv
import hashlib
from collections import Counter
from pathlib import Path

import openpyxl
from openpyxl.styles import Alignment, Border, Font, Side
from openpyxl.utils import get_column_letter

V18_XLSX = Path(
    "${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline/"
    "submission_bundle/00_UPLOAD_ONLY/Additional_file_1.xlsx"
)
AG = Path("${SHEWANELLA_R1_DIR:-./r1_work}")
HARM_GENOMES = AG / "r1_figs/shadow_v12/03_results/f1r/genomes.tsv"
VAL_XLSX = AG / "04_manuscript/Revision_Validation_Tables_R1.xlsx"
OUT_XLSX = AG / "04_manuscript/Additional_file_1.xlsx"


def md5(p: Path) -> str:
    return hashlib.md5(p.read_bytes()).hexdigest()


def main():
    wb = openpyxl.load_workbook(V18_XLSX)
    ws2 = wb["S2_determinants"]

    # Load harmonized f1r/genomes.tsv
    harm = {}
    with HARM_GENOMES.open(encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            harm[row["accession"]] = row

    assert len(harm) == 1319, len(harm)

    # Update S2_determinants cols 7..10 (1-indexed: G=7 n_acquired_gene_symbols, H=8 n_drug_classes, I=9 drug_class_bin, J=10 drug_classes)
    hdr = [ws2.cell(1, c).value for c in range(1, ws2.max_column + 1)]
    assert hdr[0] == "accession"
    assert hdr[6:10] == ["n_acquired_gene_symbols", "n_drug_classes", "drug_class_bin", "drug_classes"]

    updated = []
    bins = Counter()
    n_carriers = 0
    for r in range(2, ws2.max_row + 1):
        acc = ws2.cell(r, 1).value
        h = harm[acc]
        new_n_acq = int(h["n_acquired"])
        new_n_cls = int(h["n_classes"])
        new_bin = str(h["bin"])
        new_cls = h["classes"] if h["classes"] else None

        old_vals = (ws2.cell(r, 7).value, ws2.cell(r, 8).value, str(ws2.cell(r, 9).value), ws2.cell(r, 10).value)
        new_vals = (new_n_acq, new_n_cls, new_bin, new_cls)
        if old_vals != new_vals:
            updated.append((acc, old_vals, new_vals))
            ws2.cell(r, 7).value = new_n_acq
            ws2.cell(r, 8).value = new_n_cls
            ws2.cell(r, 9).value = new_bin
            ws2.cell(r, 10).value = new_cls

        bins[new_bin] += 1
        if new_n_acq > 0:
            n_carriers += 1

    assert len(updated) == 14, f"Expected 14 OXA-548-named rows updated, got {len(updated)}"
    assert n_carriers == 227, f"Expected 227 carriers, got {n_carriers}"
    assert dict(bins) == {"0": 1092, "1-2": 83, "3+": 144}, f"Unexpected bins: {bins}"
    print(f"Harmonized S2_determinants: {len(updated)} rows updated -> {n_carriers}/1319 carriers, bins={dict(bins)}")

    # Append S8..S13 from Revision_Validation_Tables_R1.xlsx right before Dictionary
    val_wb = openpyxl.load_workbook(VAL_XLSX, data_only=True)
    sheet_map = [
        ("Table_S8_Classification", "S8_classification_audit"),
        ("Table_S9_Representativeness", "S9_subset_representativeness"),
        ("Table_S10_Island_Sensitivity", "S10_island_sensitivity"),
        ("Table_S11_PLSDB_Controls", "S11_plsdb_controls"),
        ("Table_S12_NDM1_IncC", "S12_ndm1_incc_sensitivity"),
        ("Table_S13_Units_Vectors_IS", "S13_units_vectors_is"),
    ]

    thin = Side(style="thin", color="888888")
    med = Side(style="medium", color="222222")
    font_title = Font(name="Arial", size=11, bold=True)
    font_sub = Font(name="Arial", size=10, bold=True)
    font_hdr = Font(name="Arial", size=9.5, bold=True)
    font_body = Font(name="Arial", size=9.5, bold=False)

    dict_idx = wb.sheetnames.index("Dictionary")
    added_counts = []
    for offset, (src_name, dst_name) in enumerate(sheet_map):
        src_ws = val_wb[src_name]
        dst_ws = wb.create_sheet(title=dst_name, index=dict_idx + offset)
        dst_ws.views.sheetView[0].showGridLines = True

        max_c = src_ws.max_column
        non_empty_rows = 0
        for ri in range(1, src_ws.max_row + 1):
            row_vals = [src_ws.cell(ri, ci).value for ci in range(1, max_c + 1)]
            if any(v is not None for v in row_vals):
                non_empty_rows += 1
            for ci, val in enumerate(row_vals, start=1):
                cell = dst_ws.cell(ri, ci, value=val)
                cell.font = font_body
                cell.alignment = Alignment(vertical="center", wrap_text=(ri == 1))

            # Style title / section headers / column headers cleanly without colored fills
            first = row_vals[0]
            filled_count = sum(v is not None and str(v).strip() != "" for v in row_vals)
            if ri == 1 and isinstance(first, str):
                dst_ws.cell(ri, 1).font = font_title
                dst_ws.row_dimensions[ri].height = 24
            elif filled_count == 1 and isinstance(first, str) and (
                first.startswith("Section ") or first.startswith("Part ") or first.startswith("Panel ")
            ):
                dst_ws.cell(ri, 1).font = font_sub
                dst_ws.row_dimensions[ri].height = 20
            elif filled_count >= 2 and ri >= 3:
                # Detect table header rows: previous row was blank or a section header
                prev_vals = [src_ws.cell(ri - 1, ci).value for ci in range(1, max_c + 1)]
                prev_filled = sum(v is not None and str(v).strip() != "" for v in prev_vals)
                if prev_filled <= 1:
                    for ci in range(1, max_c + 1):
                        if row_vals[ci - 1] is not None:
                            c = dst_ws.cell(ri, ci)
                            c.font = font_hdr
                            c.border = Border(top=med, bottom=thin)
                else:
                    for ci in range(1, max_c + 1):
                        if row_vals[ci - 1] is not None:
                            dst_ws.cell(ri, ci).border = Border(bottom=Side(style="hair", color="CCCCCC"))

        # Auto-fit column widths safely (excluding row 1 merged/long title)
        for ci in range(1, max_c + 1):
            col_len = 10
            for ri in range(2, src_ws.max_row + 1):
                v = dst_ws.cell(ri, ci).value
                if v is not None:
                    s = str(v)
                    if ci == 1 and (s.startswith("Section ") or s.startswith("Part ")):
                        continue
                    col_len = max(col_len, min(len(s) + 3, 46))
            dst_ws.column_dimensions[get_column_letter(ci)].width = col_len
        added_counts.append((dst_name, non_empty_rows))

    # Update README
    ws_rm = wb["README"]
    ws_rm.cell(1, 1).value = "Additional file 1: Supplementary Tables S1–S13"
    ws_rm.cell(4, 2).value = (
        "S1_assemblies (1431 rows) | S2_determinants (1319 rows, R1 harmonized) | "
        "S3_NDM_windows (86 rows) | S4_islands (72 rows) | S5_classD_proteins (248 rows) | "
        "S6_recurrence_rule (28 rows) | S7_software (21 rows) | "
        "S8_classification_audit | S9_subset_representativeness | S10_island_sensitivity | "
        "S11_plsdb_controls | S12_ndm1_incc_sensitivity | S13_units_vectors_is | Dictionary"
    )
    ws_rm.cell(5, 2).value = (
        "Tables S1–S6 are exported from the project result tables listed below; Table S2 reflects "
        "the Revision R1 harmonization excluding 8 named intrinsic OXA-548-like symbols from acquired "
        "totals (14 genomes; 227/1,319 PASS carriers). Tables S8–S13 provide Revision R1 sensitivity, "
        "representativeness, mobile-background control, and methodological validation audits."
    )

    # Update genomes.tsv md5 row in README & append R1 provenance rows
    harm_md5 = md5(HARM_GENOMES)
    for r in range(1, ws_rm.max_row + 1):
        if ws_rm.cell(r, 1).value == "genomes.tsv":
            ws_rm.cell(r, 2).value = harm_md5
            ws_rm.cell(r, 3).value = "r1_harmonized/f1r/genomes.tsv (OXA-548-like excluded from acquired totals)"
    next_r = ws_rm.max_row + 1
    for fn, rel in [
        ("rev1_summary.json", "02_analysis/rev1/rev1_summary.json"),
        ("rev2_island_sensitivity.json", "02_analysis/rev2/rev2_island_sensitivity.json"),
        ("rev3_plsdb_and_incc.json", "02_analysis/rev3/rev3_plsdb_and_incc.json"),
    ]:
        p = AG / rel
        ws_rm.cell(next_r, 1).value = fn
        ws_rm.cell(next_r, 2).value = md5(p)
        ws_rm.cell(next_r, 3).value = rel
        next_r += 1

    # Append Dictionary documentation for Tables S8-S13
    ws_dict = wb["Dictionary"]
    d_row = ws_dict.max_row + 1
    new_dict_rows = [
        ("S8_classification_audit", "Multi-part audit", "Part A: multi-criterion intrinsic vs acquired validation (OXA-900-like, chromosomal vs mobilized qnrA, acquired-type class D); Part B: classification sensitivity (S1 harmonized, S2 exclude all class D, S3 reclassify mobilized non-S. algae-clade qnrA); Part C: cross-layer acquired carriage and blaNDM-1 overlap across intrinsic OXA backgrounds."),
        ("S9_subset_representativeness", "Multi-part audit", "Part A: 192 complete/chromosome-level vs 1,127 draft PASS comparison across species, source, BioProject concentration, acquired carriage, MDR, and 23 determinant prevalences; Part B: draft-cohort gene-repertoire coverage (81.5% in Family 1+2 genes) and same-contig <=10 kb co-localization checks."),
        ("S10_island_sensitivity", "Multi-part audit", "Part A: island clustering distance sensitivity (5, 10, 15, 20, 25 kb); Part B: alignment identity (90-98%), edge length (1.0-5.0 kb), relative coverage (10-50%), symmetric Jaccard, Louvain resolution (0.5-1.5), and 50 random seeds; Part C: masked-sequence clustering (ARI = 0.449) and non-redundant dominance (unique structures and BioProjects)."),
        ("S11_plsdb_controls", "Multi-part audit", "Part A: replicon-stratified PLSDB 2025 cross-genus sharing for chromosomal (n=35) and plasmid (n=37) islands against mobile/accessory controls (C1 chromosomal ICE/IME/dCONJ n=50, C2 chromosomal RGPs n=100, C3 10x35 random chromosomal n=350, P1 non-AMR segments on AMR plasmids n=36, P2 AMR-free native plasmids n=53); Part B: representative shared boundaries."),
        ("S12_ndm1_incc_sensitivity", "Multi-part audit", "Part A: leave-one-BioProject-out (19 drops) and leave-top-two-BioProjects-out sensitivity for blaNDM-1; Part B: intact (n=13) vs contig-truncated (n=73) windows and one-sided 'end' flank coding; Part C: IncC community modularity structure, cohort-only network, Mash threshold (0.03-0.10), AMR/IS-masked conserved backbone alignment, and cluster-mean NJ sensitivity."),
        ("S13_units_vectors_is", "Multi-part audit", "Part A: sampling-unit representative mismatch across 28 traits; Part B: 5-method phylogenetic sensitivity (Primary, Carrier-first, Representative-only, Majority >=50%, Singleton-only, plus 50 random draws); Part C: non-exclusive vector co-occurrence for 340 acquired CDS; Part D: strictly matched n=180 PASS complete-genome IS density in OXA locus vs core and random windows."),
    ]
    for s_name, col_name, meaning in new_dict_rows:
        ws_dict.cell(d_row, 1).value = s_name
        ws_dict.cell(d_row, 2).value = col_name
        ws_dict.cell(d_row, 3).value = meaning
        for ci in (1, 2, 3):
            ws_dict.cell(d_row, ci).font = font_body
        d_row += 1

    OUT_XLSX.parent.mkdir(parents=True, exist_ok=True)
    wb.save(OUT_XLSX)
    print(f"Wrote {OUT_XLSX} ({OUT_XLSX.stat().st_size / 1024:.1f} KB), sheets={wb.sheetnames}")
    print("Added sheets row counts:", added_counts)


if __name__ == "__main__":
    main()
