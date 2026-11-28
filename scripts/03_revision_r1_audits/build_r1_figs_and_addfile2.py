#!/usr/bin/env python3
"""Run R/Cairo typography + stroke-width fix on R1 harmonized F2/S1/S2,
assemble Additional_file_2_R1.pdf (PB-050 clean, updated S1/S2/S6 legends),
and render 300/600 dpi QA PNGs for visual inspection.

Strictly isolated inside ${SHEWANELLA_R1_DIR:-./r1_work}/.
Never writes to ${SHEWANELLA_DATA_DIR:-./data}/.
"""
import json
import os
import re
import shutil
import subprocess
import sys
from html import escape
from pathlib import Path

import fitz

V18 = Path("${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline/submission_bundle")
AG = Path("${SHEWANELLA_R1_DIR:-./r1_work}")
TR = AG / "r1_figs" / "typo_run"
PY_ENV = "${CONDA_PREFIX:-/opt/conda}/envs/python/bin/python3"
RSCRIPT = "${CONDA_PREFIX:-/opt/conda}/envs/R2/bin/Rscript"

TAXA = [
    "Shewanella", "Ferrimonas", "Providencia", "Klebsiella", "Salmonella",
    "Escherichia", "Enterobacter", "Citrobacter", "Proteus", "Raoultella",
    "Aeromonas", "Vibrio", "Aquarana",
]
SPECIES = [
    "algae", "baltica", "chilikensis", "indica", "oncorhynchi", "oneidensis",
    "putrefaciens", "seohaensis", "xiamenensis", "balearica", "septentrionalis",
    "carassii", "mangrovisoli", "marisflavi", "vesiculosa", "frigidimarina",
    "catesbeiana",
]
TAXON = re.compile(r"\b(?:" + "|".join(TAXA) + r")\b|\b(?:Shewanella|S\.|Ferrimonas|Aquarana) (?:" + "|".join(SPECIES) + r")\b")
BINOMIAL = re.compile(r"\b(?:Shewanella|S\.|Ferrimonas|Aquarana) (?:" + "|".join(SPECIES) + r")\b")
BLA = re.compile(r"\bbla(?P<allele>\((?:OXA|NDM|CARB)(?:-\d+)?\)|(?:OXA|NDM|CARB)(?:-\d+)?)")
GENE = re.compile(r"\b(?:qnrA\d*|pcp|sprT|endA|rsmE|accADCB|intI\d*|qacE|sul[12]|floR|ble|aadA(?:2|16)|dfrA(?:16|27)|arr-3|tmexCD-toprJ|mcr-4(?:\.3|/-4\.3)?|tet\([AX][^)]*\)|(?:aph|aac)\([^)]*\)-[A-Za-z0-9]+|(?:mph|msr|mrx)\([AE]\))(?![A-Za-z0-9])")
PROTEIN = re.compile(r"\b(?:OXA|NDM|CARB)-\d+(?:-like)?\b|\b(?:IncC|QnrA|PER|VEB|CTX-M)\b")


def run(cmd, cwd=None):
    print("+", " ".join(map(str, cmd)), flush=True)
    subprocess.run(cmd, cwd=cwd, check=True)


def step1_typography_and_widthfix():
    if TR.exists():
        shutil.rmtree(TR)
    (TR / "baseline_figs").mkdir(parents=True)
    (TR / "stage_out/05_scripts_and_inputs/in/figs_pdf").mkdir(parents=True)
    (TR / "stage_out/02_figures").mkdir(parents=True)

    for fn in ("F2.pdf", "S1.pdf", "S2.pdf"):
        shutil.copy2(AG / "r1_figs/shadow_v12/04_figures" / fn, TR / "baseline_figs" / fn)

    src_dir = V18 / "05_scripts_and_inputs/src"
    shutil.copy2(src_dir / "figure_typography/format_figure_typography.R", TR / "format_figure_typography.R")
    shutil.copy2(src_dir / "technical_figure_fix.py", TR / "technical_figure_fix.py")

    ptc = (src_dir / "figure_typography/pdf_typography_container.py").read_text(encoding="utf-8")
    assert "STAGE=ROOT.parents[2]" in ptc
    ptc = ptc.replace("STAGE=ROOT.parents[2]", 'STAGE=ROOT/"stage_out"')
    assert "v12_pipeline" not in ptc
    (TR / "pdf_typography_container.py").write_text(ptc, encoding="utf-8")

    run([PY_ENV, str(TR / "pdf_typography_container.py"), "inspect"])
    run([RSCRIPT, str(TR / "format_figure_typography.R"), str(TR)])
    run([PY_ENV, str(TR / "pdf_typography_container.py"), "package"])
    # Any baseline figure requiring zero typography edits is copied directly into stage_out
    for fn in ("F2.pdf", "S1.pdf", "S2.pdf"):
        dst_stage = TR / "stage_out/05_scripts_and_inputs/in/figs_pdf" / fn
        if not dst_stage.exists():
            shutil.copy2(TR / "baseline_figs" / fn, dst_stage)
    run([
        PY_ENV,
        str(TR / "technical_figure_fix.py"),
        "--source-dir", str(TR / "stage_out/05_scripts_and_inputs/in/figs_pdf"),
        "--main-dir", str(TR / "stage_out/02_figures"),
        "--report", str(TR / "stage_out/widthfix_report.json"),
    ])

    main_dir = AG / "03_figures/main"
    supp_figs = AG / "03_figures/supp/figs_pdf"
    qa_dir = AG / "03_figures/qa_png"
    main_dir.mkdir(parents=True, exist_ok=True)
    supp_figs.mkdir(parents=True, exist_ok=True)
    qa_dir.mkdir(parents=True, exist_ok=True)

    for k in (1, 3, 4, 5):
        shutil.copy2(V18 / "00_UPLOAD_ONLY" / f"Fig{k}.pdf", main_dir / f"Fig{k}.pdf")
    shutil.copy2(TR / "stage_out/02_figures/Fig2.pdf", main_dir / "Fig2.pdf")

    shutil.copy2(TR / "stage_out/05_scripts_and_inputs/in/figs_pdf/S1.pdf", supp_figs / "S1.pdf")
    shutil.copy2(TR / "stage_out/05_scripts_and_inputs/in/figs_pdf/S2.pdf", supp_figs / "S2.pdf")
    for k in range(3, 11):
        shutil.copy2(V18 / "05_scripts_and_inputs/in/figs_pdf" / f"S{k}.pdf", supp_figs / f"S{k}.pdf")

    # Render 400 dpi QA PNGs of Fig2, S1, S2
    for label, pdf_path in [
        ("Fig2_R1", main_dir / "Fig2.pdf"),
        ("S1_R1", supp_figs / "S1.pdf"),
        ("S2_R1", supp_figs / "S2.pdf"),
    ]:
        doc = fitz.open(pdf_path)
        pix = doc[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
        pix.save(str(qa_dir / f"{label}.png"))
        print(f"Rendered {label}.png ({pix.width}x{pix.height})")


def md2html(t):
    chars = []
    bold = italic = False
    for token in re.split(r"(\*\*|\*)", t):
        if token == "**":
            bold = not bold
        elif token == "*":
            italic = not italic
        else:
            chars.extend({"ch": ch, "bold": bold, "italic": italic, "subscript": False} for ch in token)
    plain = "".join(c["ch"] for c in chars)

    def span(a, b, **style):
        for c in chars[a:b]:
            c.update(style)

    for rx in (TAXON, BINOMIAL):
        for m in rx.finditer(plain):
            span(*m.span(), italic=True)
    for m in GENE.finditer(plain):
        if m.group().startswith("tet("):
            span(m.start(), m.start() + 3, italic=True)
            span(m.start() + 3, m.end(), italic=False, subscript=False)
        else:
            span(*m.span(), italic=True)
    for m in PROTEIN.finditer(plain):
        span(*m.span(), italic=False, subscript=False)
    for m in BLA.finditer(plain):
        span(m.start(), m.start() + 3, italic=True, subscript=False)
        a, b = m.span("allele")
        if plain[a:b].startswith("("):
            span(a, b, italic=False, subscript=False)
            a, b = a + 1, b - 1
        span(a, b, italic=False, subscript=True)
    for m in re.finditer(r"(?<!\w)([PqEkn])(?=\s*[=<>≤≥])", plain):
        span(*m.span(1), italic=True)
    groups = []
    for c in chars:
        style = (c["bold"], c["italic"], c["subscript"])
        if groups and groups[-1][1] == style:
            groups[-1][0] += c["ch"]
        else:
            groups.append([c["ch"], style])
    html = []
    for value, (is_bold, is_italic, is_subscript) in groups:
        value = escape(value, quote=False)
        if is_subscript:
            value = '<sub style="font-style:normal">' + value + "</sub>"
        if is_italic:
            value = "<i>" + value + "</i>"
        if is_bold:
            value = "<b>" + value + "</b>"
        html.append(value)
    return "".join(html)


def step2_build_addfile2():
    supp_orig = json.loads(
        (V18 / "05_scripts_and_inputs/out/legends_supp.json").read_text(encoding="utf-8")
    )

    # Update S1, S2, S6 legends with harmonized R1 numbers
    supp = json.loads(json.dumps(supp_orig))
    supp["S1"]["legend"] = (
        "**a**, Presence (colour) or absence (grey) of the 28 most frequent acquired features "
        "(rows, grouped by drug class) in all 1,431 genomes (columns, grouped by species). "
        "103 symbols (370 hits) of the 131 acquired symbols are not drawn. Acquired excludes "
        "generic blaOXA, intrinsic OXA alleles (including named OXA-548-like variants) and "
        "qnrA-family markers (40 symbols). Right: prevalence among all genomes. "
        "**b**, Carrier fraction per species group (groups with ≥30 genomes), aligned with **a**; "
        "tick = observed fraction, band = BioProject-cluster bootstrap 95% interval "
        "(e.g. *S. algae* 14.4%, 8.4–24.2%; *S. xiamenensis* 42.5%, 27.4–60.5%; "
        "*S. baltica* 17.0%, 0.0–32.4%). "
        "**c**, Distinct acquired features per genome (none, one or two, three or more) by "
        "assembly level; n at the right; the zero class is 1,196 of 1,431 genomes (83.6%). "
        "**d**, Drug-class combinations among the 235 genomes with at least one acquired feature "
        "(top 12 of 39 combinations; bars = genomes with exactly that combination). Carriage "
        "within a BioProject is not independent, hence the cluster bootstrap; the assembly-level "
        "comparison is descriptive."
    )
    supp["S2"]["legend"] = (
        "**a**, Genomes per collection year, stacked by assembly level (complete genome, "
        "chromosome, scaffold, contig). The 130 without a year and the 27 from before 1990 "
        "have their own slots; the busiest year is 2023, with 226 genomes. "
        "**b**, Named species (104 in all) as genomes are added in random order (dark blue; "
        "line = mean, band = 2.5–97.5% of 200 orderings) and with one genome drawn from each "
        "BioProject (light blue; 425 projects, 87 species at the end). Genomes within a project "
        "are not independent, so the light-blue curve is the cautious reading. Neither curve has "
        "reached a plateau: the last 100 projects still add 10.7 named species and the last 100 "
        "genomes 2.3. "
        "**c**, Genomes with at least one acquired determinant / genomes (227/1,319 PASS "
        "carriers overall after excluding named intrinsic OXA-548-like alleles), by source class "
        "(rows; NCBI metadata, 7 field values reassigned within the PASS cohort) and species "
        "group (columns as in Fig. 2b); cell colour = percentage carrying (blank = no genome); "
        "right: genomes and BioProjects per source. In *S. algae*, carriage does not separate "
        "clinical (21/149), aquatic-biota (10/78), water (12/92) and sediment genomes (0/32; "
        "P = 0.73, 60 sampling units); in *S. xiamenensis*, hospital genomes carry more often "
        "than water genomes (24/25 versus 9/44; exact P = 0.013, Bonferroni 0.026), but 13 of "
        "the 25 hospital genomes come from one BioProject (P = 0.052 without it)."
    )
    supp["S6"]["legend"] = (
        "**a**, Structural variants of the locus between the peptidase C15 gene (*pcp*) and the "
        "downstream regulator (n = genomes; 1,269 of 1,431 have both anchors); mobile-element "
        "arrows are rare (23 CDS in all windows); ribbons: identity ≥65% (pale-blue ramp "
        "80–100%); rows 9–11: three clinical *bla*OXA-48 plasmids chosen by size (census in **c**). "
        "**b**, Share of genomes per species group with each locus gene (n = windows): 937 "
        "genomes carry an OXA allele, 121 an adhesin-cluster allele, 203 an empty site, 8 "
        "another allele; the allele follows resolved species (purity 98.2% in 1,018 windows; "
        "held-out-BioProject accuracy 93.5% against 72.1% for permuted species and 73.8% for "
        "always predicting OXA). "
        "**c**, Distance to the nearest IS (cf. Fig. 3b); within 1.5 kb: core genes 2.3%, "
        "class D 3.8% (random placement 4.7–15.5% within 5 kb), OXA-48-like 7.1% (2 of 28), "
        "other resistance genes 61.6%, 672 PLSDB *bla*OXA-48 windows 99.9%. Across the strictly "
        "matched set of 180 PASS complete or chromosome-level genomes with both locus windows "
        "and ISEScan/Bakta annotations, IS density is 2.43 per Mb in locus windows (6 IS in "
        "2.47 Mb; 95% CI 0.81–4.47) versus 4.10 per Mb in core-gene windows and 7.80 per Mb "
        "in random windows (Poisson P = 0.00044); no locus window holds a tRNA gene (9.1% of "
        "random windows do). "
        "**d**, GC percentile of each class D gene among the CDS of its genome (band = 5–95%)."
    )

    legends_out = AG / "03_figures/supp/legends_supp_R1.json"
    legends_out.write_text(json.dumps(supp, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    MM = 72 / 25.4
    FONT_CSS = (
        "@font-face{font-family:DV;src:url(DejaVuSerif.ttf)}\n"
        "@font-face{font-family:DV;font-weight:bold;src:url(DejaVuSerif-Bold.ttf)}\n"
        "@font-face{font-family:DV;font-style:italic;src:url(DejaVuSerif-Italic.ttf)}\n"
        "@font-face{font-family:DV;font-weight:bold;font-style:italic;src:url(DejaVuSerif-BoldItalic.ttf)}\n"
        "body,p,li{font-family:DV}"
    )
    arch = fitz.Archive(str(V18 / "05_scripts_and_inputs/in/fonts"))
    TITLE = "Species-associated class D β-lactamases and cross-genus resistance island sharing in 1,431 public Shewanella genomes"

    def small(page, x, y, w, text, align="left"):
        page.insert_htmlbox(
            fitz.Rect(x, y, x + w, y + 6 * MM),
            f"<p style='font-size:7.5pt;color:#555;text-align:{align}'>{text}</p>",
            css=FONT_CSS,
            archive=arch,
        )

    doc = fitz.open()
    A4W, A4H = 210 * MM, 297 * MM
    M = 18 * MM

    # Cover page — PB-050 clean (no journal masthead or "(draft)" stamp)
    pg = doc.new_page(width=A4W, height=A4H)
    toc = "".join(
        f"<li><b>Fig. {k}</b> {md2html(v['title'])} <span style='color:#555'>(page {i + 2})</span></li>"
        for i, (k, v) in enumerate(supp.items())
    )
    html = (
        "<h2 style='font-size:15pt'>Additional file 2</h2>"
        "<h3 style='font-size:12pt'>Supplementary Figures S1–S10 with legends</h3>"
        f"<p style='font-size:9pt'>Accompanies the manuscript: {md2html(TITLE)}.</p>"
        "<p style='font-size:9pt'>Abbreviations used in the legends are listed under 'List of abbreviations' "
        "in the main manuscript. Main-text figures are cited as Fig. 1–5; supplementary figures as Fig. S1–S10.</p>"
        f"<ul style='font-size:9pt;line-height:1.5'>{toc}</ul>"
    )
    spare, scale = pg.insert_htmlbox(fitz.Rect(M, M, A4W - M, A4H - M), html, css=FONT_CSS, archive=arch)
    assert scale == 1 and spare > 0, ("cover page overflow", spare, scale)
    small(pg, A4W - M - 40 * MM, A4H - M + 4 * MM, 40 * MM, "page 1 of 11", "right")

    toc_entries = []
    supp_figs = AG / "03_figures/supp/figs_pdf"
    for n, (k, v) in enumerate(supp.items(), start=2):
        src = fitz.open(str(supp_figs / f"S{k[1:]}.pdf"))
        sr = src[0].rect
        page = doc.new_page(width=A4W, height=A4H)
        top = M + 6 * MM
        x0 = (A4W - sr.width) / 2
        page.show_pdf_page(fitz.Rect(x0, top, x0 + sr.width, top + sr.height), src, 0)
        box = fitz.Rect(x0, top + sr.height + 4 * MM, x0 + sr.width, A4H - M)
        for fs in (8.5, 8.2, 7.9, 7.6, 7.3):
            leg = f"<p style='font-size:{fs:g}pt;line-height:1.3'><b>Fig. {k} {md2html(v['title'])}.</b> {md2html(v['legend'])}</p>"
            spare, scale = page.insert_htmlbox(box, leg, css=FONT_CSS, archive=arch, scale_low=1)
            if spare >= 0 and scale == 1:
                break
        else:
            raise AssertionError(("legend does not fit on its page", k, spare, scale))
        if fs != 8.5:
            print(f"  note: legend of Fig. {k} set at {fs:g} pt to fit its page")
        small(page, M, M - 8 * MM, 120 * MM, "Additional file 2 · Supplementary Figures S1–S10")
        small(page, A4W - M - 40 * MM, A4H - M + 4 * MM, 40 * MM, f"page {n} of 11", "right")
        toc_entries.append([1, f"Fig. {k} {re.sub(r'[*]', '', v['title'])}"[:110], n])

    doc.set_toc(toc_entries)
    doc.set_metadata({
        "title": "Additional file 2: Supplementary Figures S1–S10 with legends",
        "author": "",
        "subject": "Supplementary Figures S1–S10",
    })
    dst = AG / "03_figures/supp/Additional_file_2.pdf"
    doc.save(str(dst), garbage=4, deflate=True)

    chk = fitz.open(str(dst))
    bad = [(i + 1, f[3]) for i, p in enumerate(chk) for f in p.get_fonts(full=True) if f[1] in ("n/a", "")]
    print(f"Wrote {dst}: {len(chk)} pages, {dst.stat().st_size / 1024:.0f} KB; unembedded fonts: {bad or 'none'}")

    # Render QA PNGs of pages 1 (cover), 2 (S1), 3 (S2), 7 (S6)
    qa_dir = AG / "03_figures/qa_png"
    for pg_no in (1, 2, 3, 7):
        pix = chk[pg_no - 1].get_pixmap(matrix=fitz.Matrix(200 / 72, 200 / 72), alpha=False)
        pix.save(str(qa_dir / f"AddFile2_p{pg_no}.png"))
        print(f"Rendered AddFile2_p{pg_no}.png")


if __name__ == "__main__":
    step1_typography_and_widthfix()
    step2_build_addfile2()
