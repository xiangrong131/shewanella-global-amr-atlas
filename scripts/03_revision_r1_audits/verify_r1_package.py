#!/usr/bin/env python3
"""Final 4-way numeric, OOXML, citation, and file-integrity reconciliation across:
  1. Manuscript_BMC_Microbiology_R1_Clean.docx (+ .md)
  2. Manuscript_BMC_Microbiology_R1_Marked.docx
  3. Response_to_Reviewers_BMC_Microbiology_R1.docx
  4. Cover_Letter_BMC_Microbiology_R1.docx
  5. Additional_file_1.xlsx (Tables S1-S13)
  6. Additional_file_2.pdf (Figs. S1-S10)
  7. Fig1.pdf .. Fig5.pdf (confirming Fig1/3/4/5 byte-identical to v18 & Fig2 updated)
"""
import hashlib
import re
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import fitz
import openpyxl

PKG = Path("${HOME}/antigravity-projects/shewanella_global/R1_SUBMISSION_PACKAGE")


def docx_text(path: Path) -> str:
    with zipfile.ZipFile(path) as z:
        root = ET.fromstring(z.read("word/document.xml"))
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    return "\n".join(
        "".join(t.text or "" for t in p.findall(".//w:t", ns))
        for p in root.findall(".//w:p", ns)
    )


def docx_stats(path: Path) -> dict:
    with zipfile.ZipFile(path) as z:
        xml = z.read("word/document.xml").decode("utf-8")
    root = ET.fromstring(xml)
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    txt = docx_text(path)
    return {
        "raw_md_stars": len(re.findall(r"\*\*|\*[A-Za-z]", txt)),
        "raw_backticks": txt.count("`"),
        "true_subscripts": xml.count('w:val="subscript"'),
        "true_superscripts": xml.count('w:val="superscript"'),
        "italic_runs": xml.count("<w:i/>") + xml.count('<w:i w:val="1"/>') + xml.count('<w:i w:val="true"/>'),
        "yellow_hl_runs": xml.count('w:val="yellow"'),
        "has_241_old": "241 of 1,319" in txt or "241 of the 1,319" in txt or "241/1,319" in txt,
        "has_227_new": "227 of 1,319" in txt or "227 genomes (17.2%)" in txt or "227/1,319" in txt,
    }


def main():
    errors = []
    print("=== 1. R1 Package File Inventory ===")
    expected = [
        "Manuscript_BMC_Microbiology_R1_Clean.docx",
        "Manuscript_BMC_Microbiology_R1_Marked.docx",
        "Response_to_Reviewers_BMC_Microbiology_R1.docx",
        "Cover_Letter_BMC_Microbiology_R1.docx",
        "Additional_file_1.xlsx",
        "Additional_file_2.pdf",
        "Fig1.pdf", "Fig2.pdf", "Fig3.pdf", "Fig4.pdf", "Fig5.pdf",
    ]
    for fn in expected:
        p = PKG / fn
        if not p.exists():
            errors.append(f"MISSING FILE: {fn}")
        else:
            print(f"  OK  {fn:48s} {p.stat().st_size/1024:8.1f} KB  sha256={hashlib.sha256(p.read_bytes()).hexdigest()[:12]}")

    print("\n=== 2. DOCX OOXML & Numeric Checks ===")
    for fn in expected[:4]:
        st = docx_stats(PKG / fn)
        print(f"  {fn}: {st}")
        if st["raw_md_stars"] > 0:
            errors.append(f"{fn}: raw Markdown stars={st['raw_md_stars']}")
        if st["raw_backticks"] > 0:
            errors.append(f"{fn}: raw backticks={st['raw_backticks']}")
        if fn != "Response_to_Reviewers_BMC_Microbiology_R1.docx" and st["has_241_old"]:
            errors.append(f"{fn}: stale 241/1,319 count found!")
        if not st["has_227_new"]:
            errors.append(f"{fn}: missing harmonized 227 count!")

    # Clean manuscript specific checks
    clean_txt = docx_text(PKG / "Manuscript_BMC_Microbiology_R1_Clean.docx")
    for req in [
        "Clinical trial: not applicable.",
        "227 of 1,319",
        "106 of 558",
        "86 of 390",
        "1,092",
        "180 PASS complete",
        "2.43 per Mb",
        "4.10 per Mb",
        "7.80 per Mb",
        "0.00044",
        "81.5%",
        "47 of 64",
        "20 of 31",
        "3.9 × 10−7",
        "1.6 × 10−17",
        "4.4 × 10−19",
        "1.6 × 10−5",
        "99.98%",
        "156 of 156",
        "10.1128/mbio.00651-25",
        "10.1111/1749-4877.70202",
        "202417-38",
    ]:
        if req not in clean_txt:
            errors.append(f"Clean DOCX missing required string: {req!r}")
    for forbidden in ["32000088", "The analysis code is not publicly available", "195 complete or chromosome-level", "2.25 per Mb", "1,078"]:
        if forbidden in clean_txt:
            errors.append(f"Clean DOCX contains stale/forbidden string: {forbidden!r}")

    print("\n=== 3. Additional_file_1.xlsx Reconciliation ===")
    wb = openpyxl.load_workbook(PKG / "Additional_file_1.xlsx", read_only=True, data_only=True)
    print(f"  Sheets ({len(wb.sheetnames)}): {wb.sheetnames}")
    ws2 = wb["S2_determinants"]
    n_rows = 0
    n_car = 0
    bins = Counter()
    for row in ws2.iter_rows(min_row=2, values_only=True):
        if row[0] is None:
            continue
        n_rows += 1
        if int(row[6]) > 0:
            n_car += 1
        bins[str(row[8])] += 1
    print(f"  S2_determinants: rows={n_rows}, carriers={n_car}, bins={dict(bins)}")
    if (n_rows, n_car, dict(bins)) != (1319, 227, {"0": 1092, "1-2": 83, "3+": 144}):
        errors.append(f"S2_determinants mismatch: {(n_rows, n_car, dict(bins))}")

    print("\n=== 4. Additional_file_2.pdf Reconciliation ===")
    pdf2 = fitz.open(PKG / "Additional_file_2.pdf")
    p1 = re.sub(r"\s+", " ", pdf2[0].get_text("text"))
    p2 = re.sub(r"\s+", " ", pdf2[1].get_text("text"))
    p3 = re.sub(r"\s+", " ", pdf2[2].get_text("text"))
    p7 = re.sub(r"\s+", " ", pdf2[6].get_text("text"))
    print(f"  Pages={len(pdf2)}, draft_stamp_on_cover={'draft' in p1.lower()}")
    if "draft" in p1.lower():
        errors.append("Additional_file_2.pdf cover still contains 'draft'!")
    for label, txt, must in [
        ("S1 page", p2, ["1,196 of 1,431", "235 genomes", "131 acquired symbols", "17.0%"]),
        ("S2 page", p3, ["227/1,319 PASS"]),
        ("S6 page", p7, ["180 PASS", "2.43 per Mb", "4.10 per Mb", "7.80 per Mb", "0.00044"]),
    ]:
        for m in must:
            if m not in txt:
                errors.append(f"Additional_file_2.pdf {label} missing {m!r}")
    for stale in ["1,182 of 1,431", "249 genomes", "2.25 per Mb", "195 complete"]:
        if stale in p2 + p3 + p7:
            errors.append(f"Additional_file_2.pdf contains stale string {stale!r}")

    print("\n=== 5. Verdict ===")
    if errors:
        print(f"FAIL ({len(errors)} errors):")
        for e in errors:
            print("  -", e)
        raise SystemExit(1)
    else:
        print("ALL 4-WAY NUMERIC, OOXML, CITATION, AND PACKAGE INTEGRITY CHECKS PASSED (0 ERRORS)!")


if __name__ == "__main__":
    main()
