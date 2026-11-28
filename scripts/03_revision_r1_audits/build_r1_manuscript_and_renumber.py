#!/usr/bin/env python3
"""1) Clean backticks & renumber references [1..57] strictly sequentially in Manuscript_BMC_Microbiology_R1.md
2) Build Manuscript_BMC_Microbiology_R1_Clean.docx (BMC Microbiology exact layout + full microbial typography)
3) Build Manuscript_BMC_Microbiology_R1_Marked.docx (same layout with sentence-level yellow highlights on all R1 changes)

Runs locally with python3 + python-docx (verified available).
"""
import difflib
import re
from collections import Counter
from copy import deepcopy
from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_COLOR_INDEX, WD_LINE_SPACING
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Mm, Pt, RGBColor

R1_MD = Path("${HOME}/antigravity-projects/shewanella_global/Manuscript_BMC_Microbiology_R1.md")
ORIG_MD = Path("${HOME}/.gemini/antigravity/brain/a8a8d129-e3ea-46e4-b5cb-ea4dab2e5944/scratch/Manuscript_BMC_Microbiology.md")
OUT_DIR = Path("${HOME}/antigravity-projects/shewanella_global")
CLEAN_DOCX = OUT_DIR / "Manuscript_BMC_Microbiology_R1_Clean.docx"
MARKED_DOCX = OUT_DIR / "Manuscript_BMC_Microbiology_R1_Marked.docx"

FONT = "Times New Roman"
PLACE = re.compile(r"(\[(?:ZENODO|GITHUB|AUTHORS)[^\]]*\])")

# Expanded scientific typography regexes covering all R1 taxa, species, genes, and proteins
TAXA = [
    "Shewanella", "Ferrimonas", "Providencia", "Klebsiella", "Salmonella",
    "Escherichia", "Enterobacter", "Citrobacter", "Proteus", "Raoultella",
    "Aeromonas", "Vibrio", "Aquarana",
]
SPECIES = [
    "algae", "baltica", "chilikensis", "indica", "oncorhynchi", "oneidensis",
    "putrefaciens", "seohaensis", "xiamenensis", "balearica", "septentrionalis",
    "carassii", "mangrovisoli", "marisflavi", "vesiculosa", "frigidimarina",
    "catesbeiana", "coli",
]
TAXON = re.compile(
    r"\b(?:" + "|".join(TAXA) + r")\b|\b(?:Shewanella|S\.|Ferrimonas|Aquarana|Escherichia|E\.) (?:"
    + "|".join(SPECIES) + r")\b"
)
BINOMIAL = re.compile(
    r"\b(?:Shewanella|S\.|Ferrimonas|Aquarana|Escherichia|E\.) (?:" + "|".join(SPECIES) + r")\b"
)
BLA = re.compile(r"\bbla(?P<allele>\((?:OXA|NDM|CARB|TEM|CMY)(?:-\d+)?\)|(?:OXA|NDM|CARB|TEM|CMY)(?:-\d+)?)")
GENE = re.compile(
    r"\b(?:qnrA\d*|qnrVC\d*|pcp|sprT|endA|rsmE|accADCB|intI\d*|qacE|sul[12]|floR|ble|trpF|"
    r"aadA(?:1|2|16)|dfrA(?:15|16|27)|arr-3|tmexCD-toprJ|mcr-4(?:\.3|/-4\.3)?|tet\([AX][^)]*\)|"
    r"(?:aph|aac)\([^)]*\)-[A-Za-z0-9]+|(?:mph|msr|mrx)\([AE]\))(?![A-Za-z0-9])"
)
IS_ITALIC_SUFFIX = re.compile(r"\bIS(?P<suf>CR1|Shes2|Shes13|Sod4)\b")
PROTEIN = re.compile(r"\b(?:OXA|NDM|CARB)-\d+(?:-like)?\b|\b(?:IncC|QnrA|PER|VEB|CTX-M)\b")
SUP_TRANS = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹", "0123456789")


def clean_and_renumber_md(md_path: Path) -> str:
    txt = md_path.read_text(encoding="utf-8")

    # 1. Remove raw Markdown backticks while preserving text cleanly
    txt = txt.replace("`--plus`", "--plus")
    txt = txt.replace("`ordered_replicon`", "ordered_replicon")
    txt = txt.replace("`--local-max --circ`", "--local-max --circ")
    txt = txt.replace("`mob_recon`", "mob_recon")
    txt = txt.replace("`tRNA(A37)-N6-methyltransferase`", "tRNA(A37)-N6-methyltransferase")
    txt = txt.replace("`solute-binding protein`", "solute-binding protein")
    txt = txt.replace('`"end"`', '"end"')
    txt = txt.replace("`end | trpF module`", "end | *trpF* module")
    txt = txt.replace("`aph(3')-VI | end`", "*aph(3')-VI* | end")
    txt = txt.replace("`ARG/integron | end`", "ARG/integron | end")
    txt = txt.replace("`(b + 1)/(B + 1)`", "(b + 1)/(B + 1)")
    assert "`" not in txt, f"Remaining backticks found: {[m.group(0) for m in re.finditer(r'`[^`]*`', txt)]}"

    # 2. Trim abstract slightly (~12 words) to sit comfortably under 350 words
    txt = txt.replace(
        "and significantly exceeded replicon-matched mobile-element and native-plasmid sharing controls",
        "and exceeded replicon-matched mobile-element and native-plasmid controls",
    )
    txt = txt.replace(
        "Connecting species-associated intrinsic carriage with the modular organisation of acquired genes across the genus requires a project-aware comparative framework that accounts for repeated sampling and mobile-DNA background sharing.",
        "Connecting species-associated intrinsic carriage with acquired-gene organisation across the genus requires a project-aware framework accounting for repeated sampling and mobile-DNA background sharing.",
    )
    txt = txt.replace(
        "Reporting resistance calls jointly with species identity, intrinsic locus context and recurrent acquired module structure provides an actionable basis for genomic surveillance.",
        "Pairing resistance calls with species identity, intrinsic locus context and recurrent acquired modules provides an actionable surveillance framework.",
    )

    # 3. Parse existing references block
    i_ref = txt.index("## References\n")
    i_tab = txt.index("\n**Table 1.")
    pre_refs = txt[:i_ref]
    ref_block = txt[i_ref:i_tab]
    post_refs = txt[i_tab:]

    ref_map = {}
    for line in ref_block.splitlines():
        m = re.match(r"^(\d+)\.\s+(.*)$", line.strip())
        if m:
            ref_map[int(m.group(1))] = m.group(2)
    assert len(ref_map) == 57, f"Expected 57 references, got {len(ref_map)}"

    # 4. Find all citation brackets in Background..Additional files in order of first appearance
    i_bg = pre_refs.index("## Background")
    before_bg = pre_refs[:i_bg]
    body = pre_refs[i_bg:]

    cite_pat = re.compile(r"\[(\d+(?:[–,-]\s*\d+)*(?:,\s*\d+(?:[–-]\s*\d+)?)*)\]")
    order = []

    def expand_cluster(inner: str):
        nums = []
        for part in inner.split(","):
            part = part.strip()
            if "–" in part or "-" in part:
                a, b = map(int, re.split(r"[–-]", part))
                nums.extend(range(a, b + 1))
            else:
                nums.append(int(part))
        return nums

    for m in cite_pat.finditer(body):
        for n in expand_cluster(m.group(1)):
            if n not in order:
                order.append(n)

    assert len(order) == 57 and set(order) == set(range(1, 58)), f"Missing/extra refs: {set(range(1,58)) - set(order)}"
    old_to_new = {old: new for new, old in enumerate(order, start=1)}

    def fmt_nums(ns):
        ns = sorted(set(ns))
        parts, i = [], 0
        while i < len(ns):
            j = i
            while j + 1 < len(ns) and ns[j + 1] == ns[j] + 1:
                j += 1
            if j == i:
                parts.append(str(ns[i]))
            elif j == i + 1:
                parts.append(f"{ns[i]}, {ns[j]}")
            else:
                parts.append(f"{ns[i]}–{ns[j]}")
            i = j + 1
        return "[" + ", ".join(parts) + "]"

    new_body = cite_pat.sub(lambda m: fmt_nums([old_to_new[n] for n in expand_cluster(m.group(1))]), body)

    # Verify strict sequential first appearance 1..57
    check_order = []
    for m in cite_pat.finditer(new_body):
        for n in expand_cluster(m.group(1)):
            if n not in check_order:
                check_order.append(n)
    assert check_order == list(range(1, 58)), f"Not sequential after renumber: {check_order}"

    new_ref_lines = ["## References", ""]
    for new_idx, old_idx in enumerate(order, start=1):
        new_ref_lines.append(f"{new_idx}. {ref_map[old_idx]}")
    new_ref_block = "\n".join(new_ref_lines) + "\n"

    final_txt = before_bg + new_body + new_ref_block + post_refs
    md_path.write_text(final_txt, encoding="utf-8")

    # Report remapped numbers for transparency
    moved = [(old, new) for old, new in old_to_new.items() if old != new]
    print(f"Cleaned & renumbered {md_path.name}: 57 refs strictly 1..57; {len(moved)} refs shifted order.")
    # Check Abstract word count
    abs_m = re.search(r"## Abstract\n+(.*?)\n+(?:\*\*)?Keywords:", final_txt, re.S)
    abs_wc = len(re.sub(r"\*\*|\*", "", abs_m.group(1)).split())
    print(f"Abstract word count: {abs_wc} (<=350 OK)")
    assert abs_wc <= 350
    return final_txt


def split_sentences(text: str):
    # Protect abbreviations like S. algae, e.g., i.e., Fig. 1, et al.
    protected = text
    for pat in [r"\bS\.", r"\bE\.", r"\bFig\.", r"\bFigs\.", r"\bNo\.", r"\bno\.", r"\be\.g\.", r"\bi\.e\.", r"\bal\.", r"\bvs\.", r"\bspp\."]:
        protected = re.sub(pat, lambda m: m.group(0).replace(".", "\u0000"), protected)
    parts = re.split(r"(?<=[.!?])\s+(?=[A-Z*0-9])", protected)
    return [p.replace("\u0000", ".") for p in parts]


def build_orig_sentence_set(orig_text: str):
    sents = set()
    for block in re.split(r"\n\s*\n", orig_text):
        block = block.strip()
        if not block or block.startswith("#") or block.startswith("|"):
            continue
        for s in split_sentences(block):
            norm = re.sub(r"\[\d+(?:[–,-]\s*\d+)*(?:,\s*\d+(?:[–-]\s*\d+)?)*\]", "", s)
            norm = re.sub(r"\s+", " ", norm.strip().lower())
            sents.add(norm)
    return sents


R1_FORCE_HIGHLIGHT_TOKENS = (
    "227", "17.2%", "106 of 558", "86 of 390", "1,092", "83 (6.3%)", "14.5%", "38.3%", "52.9%",
    "1,196", "83.6%", "235", "1,778", "131 acquired",
    "table s8", "table s9", "table s10", "table s11", "table s12", "table s13", "tables s1–s13",
    "bipartite", "cross-layer", "dual-carbapenemase", "dual oxa-48-like",
    "representativeness", "1,127 draft", "81.5%", "1,143 of 1,402", "spearman ρ = 0.485",
    "multi-criterion", "oxa-552", "oxa-1405", "biological bifurcation", "iscr1", "347 cds",
    "representative-tip", "singleton-only", "50 random", "five sensitivity",
    "180 pass", "180 matched", "2.43", "4.10", "7.80", "0.00044",
    "912 gene families", "89.7%", "8,526 rgps",
    "post-hoc exploratory", "leave-one-bioproject-out", "leave-top-two", "coded \"end\"", "intact 20,810-bp", "zero multi-genus ties",
    "ari =", "47 of 64", "20 of 31", "modular resistance-island ecosystems",
    "control c1", "control c2", "control c3", "control p1", "control p2", "replicon-stratified", "3.9 × 10", "1.6 × 10", "4.4 × 10",
    "non-exclusive", "60 of 76", "78.9%",
    "complete clique", "12,090", "cohort-only", "conserved-backbone", "156 of 156", "99.98%", "cluster-mean", "0.00109",
    "bullfrog", "aquarana", "[56]", "[57]", "clinical trial: not applicable", "zenodo", "github",
)


def is_revised_sentence(sent: str, orig_sents: set) -> bool:
    norm = re.sub(r"\[\d+(?:[–,-]\s*\d+)*(?:,\s*\d+(?:[–-]\s*\d+)?)*\]", "", sent)
    norm = re.sub(r"\s+", " ", norm.strip().lower())
    low_raw = sent.lower()
    if any(tok in low_raw for tok in R1_FORCE_HIGHLIGHT_TOKENS):
        return True
    if norm in orig_sents:
        return False
    best = 0.0
    for osent in orig_sents:
        if abs(len(osent) - len(norm)) > max(60, int(0.45 * len(norm))):
            continue
        ratio = difflib.SequenceMatcher(None, norm, osent).ratio()
        if ratio > best:
            best = ratio
        if best >= 0.68:
            return False
    return True


def all_paragraphs(doc):
    yield from doc.paragraphs
    for table in doc.tables:
        for row in table.rows:
            for cell in row.cells:
                yield from cell.paragraphs


def apply_scientific_typography(doc):
    counts = Counter()
    for p in all_paragraphs(doc):
        original = p.text
        if not original:
            continue
        chars = []
        for run in p.runs:
            for ch in run.text:
                chars.append({"ch": ch, "source": run, "style": {}})
        if "".join(c["ch"] for c in chars) != original:
            continue

        def cur_text():
            return "".join(c["ch"] for c in chars)

        def style_span(a, b, kind, **kw):
            for c in chars[a:b]:
                c["style"].update(kw)
            counts[kind] += 1

        # Native Word superscript for 10^-N (Unicode superscript minus/digits)
        for m in reversed(list(re.finditer(r"10([⁻−-][⁰¹²³⁴⁵⁶⁷⁸⁹]+)", cur_text()))):
            source = chars[m.start()]["source"]
            exp_raw = m.group(1).translate(str.maketrans("⁻⁰¹²³⁴⁵⁶⁷⁸⁹", "−0123456789")).replace("-", "−")
            replacement = [{"ch": x, "source": source, "style": {}} for x in "10"]
            replacement += [{"ch": x, "source": source, "style": {"superscript": True, "italic": False}} for x in exp_raw]
            chars[m.start():m.end()] = replacement
            counts["native_exp"] += 1

        # Native Word superscript for 1e-N if any
        for m in reversed(list(re.finditer(r"\b1e([−-]\d+)\b", cur_text()))):
            source = chars[m.start()]["source"]
            exp = m.group(1).replace("-", "−")
            replacement = [{"ch": x, "source": source, "style": {}} for x in "10"]
            replacement += [{"ch": x, "source": source, "style": {"superscript": True, "italic": False}} for x in exp]
            chars[m.start():m.end()] = replacement
            counts["native_exp"] += 1

        s = cur_text()
        for m in TAXON.finditer(s):
            style_span(*m.span(), "taxon_italic", italic=True)
        for m in BINOMIAL.finditer(s):
            style_span(*m.span(), "binomial_italic", italic=True)
        for m in GENE.finditer(s):
            if m.group(0).startswith("tet("):
                style_span(m.start(), m.start() + 3, "tet_italic", italic=True)
                style_span(m.start() + 3, m.end(), "tet_upright", italic=False)
            else:
                style_span(*m.span(), "gene_italic", italic=True)
        for m in IS_ITALIC_SUFFIX.finditer(s):
            style_span(m.start(), m.start() + 2, "is_upright", italic=False)
            style_span(m.start("suf"), m.end("suf"), "is_italic", italic=True)
        for m in PROTEIN.finditer(s):
            style_span(*m.span(), "protein_upright", italic=False)
        for m in BLA.finditer(s):
            style_span(m.start(), m.start() + 3, "bla_italic", italic=True)
            a, b = m.span("allele")
            if s[a:b].startswith("("):
                style_span(a, b, "bla_paren", italic=False)
                a, b = a + 1, b - 1
            style_span(a, b, "bla_sub", italic=False, subscript=True)

        # Statistical variables before operators (P, q, E, k, n, r, ρ)
        for m in re.finditer(r"(?<!\w)([PqEknr])(?=\s*[=<>≤≥])", s):
            style_span(*m.span(1), "stat_italic", italic=True)
        if s.startswith("Monte Carlo permutation probabilities"):
            for m in re.finditer(r"\b[bB]\b", s):
                style_span(*m.span(), "perm_italic", italic=True)

        # Author affiliation superscripts (Unicode digits -> true Word superscript)
        if any(ch in s for ch in "⁰¹²³⁴⁵⁶⁷⁸⁹"):
            for m in re.finditer(r"[⁰¹²³⁴⁵⁶⁷⁸⁹]+(?:,[⁰¹²³⁴⁵⁶⁷⁸⁹]+)*(?:[†‡])?", s):
                for c in chars[m.start():m.end()]:
                    c["ch"] = c["ch"].translate(SUP_TRANS)
                    c["style"].update(superscript=True, italic=False)
                counts["affil_sup"] += 1

        # Rebuild runs only if styles or text changed
        changed = False
        for c in chars:
            if c["style"]:
                changed = True
                break
        if not changed and "".join(c["ch"] for c in chars) == original:
            continue

        # Capture run properties & rebuild cleanly
        new_runs = []
        for c in chars:
            src_r = c["source"]
            key = (
                src_r.bold,
                c["style"].get("italic", src_r.italic),
                c["style"].get("subscript", False),
                c["style"].get("superscript", False),
                src_r.font.size,
                src_r.font.highlight_color,
            )
            if new_runs and new_runs[-1][0] == key:
                new_runs[-1][1] += c["ch"]
            else:
                new_runs.append([key, c["ch"]])

        # Clear existing runs
        p_el = p._p
        for r_el in list(p_el.findall(qn("w:r"))):
            p_el.remove(r_el)

        for (b, it, sub, sup, sz, hl), val in new_runs:
            r = p.add_run(val)
            r.font.name = FONT
            r._element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
            r.bold = b
            r.italic = it
            if sz:
                r.font.size = sz
            if sub:
                r.font.subscript = True
            if sup:
                r.font.superscript = True
            if hl is not None:
                r.font.highlight_color = hl

    return counts


def apply_submission_layout(doc):
    def ptext(el):
        return "".join(el.xpath(".//w:t/text()"))

    def set_flag(el, name, value=True):
        pp = el.get_or_add_pPr()
        child = pp.find(qn("w:" + name))
        if child is not None:
            pp.remove(child)
        child = getattr(pp, "get_or_add_" + name)()
        child.set(qn("w:val"), "1" if value else "0")

    body = doc.element.body
    paragraphs = [e for e in body if e.tag == qn("w:p")]
    abstract = next(e for e in paragraphs if ptext(e) == "Abstract")
    background = next(e for e in paragraphs if ptext(e) == "Background")
    legends = next(e for e in paragraphs if ptext(e) == "Figure legends")

    for n in (1, 2):
        caption = next(e for e in body if e.tag == qn("w:p") and ptext(e).startswith(f"Table {n}."))
        table = caption.getnext()
        note = table.getnext()
        assert table.tag == qn("w:tbl") and note.tag == qn("w:p")
        for e in (caption, table, note):
            body.remove(e)
            legends.addprevious(e)
        set_flag(caption, "pageBreakBefore")
        set_flag(caption, "keepNext")
        for tp in table.xpath(".//w:p"):
            set_flag(tp, "keepNext")
            set_flag(tp, "keepLines")
        set_flag(note, "keepNext", False)
        set_flag(note, "keepLines")

    for p in doc.paragraphs:
        if p._p is abstract:
            break
        p.paragraph_format.line_spacing = 1.15
        p.paragraph_format.space_before = 0
        p.paragraph_format.space_after = 0
        p.paragraph_format.keep_with_next = True
    set_flag(abstract.getprevious(), "keepNext", False)
    for e in (abstract, background, legends):
        set_flag(e, "pageBreakBefore")

    in_abstract = False
    for p in doc.paragraphs:
        if p._p is abstract:
            in_abstract = True
        if p._p is background:
            break
        if in_abstract:
            p.paragraph_format.line_spacing = 1.5
            p.paragraph_format.keep_together = True
            p.paragraph_format.keep_with_next = True
    set_flag(background.getprevious(), "keepNext", False)


def build_docx(text: str, dst: Path, marked: bool = False, orig_sents=None):
    doc = Document()
    sec = doc.sections[0]
    sec.page_width, sec.page_height = Mm(210), Mm(297)
    for side in ("left_margin", "right_margin", "top_margin", "bottom_margin"):
        setattr(sec, side, Mm(25.4))

    st = doc.styles["Normal"]
    st.font.name, st.font.size = FONT, Pt(12)
    st.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
    st.paragraph_format.line_spacing_rule = WD_LINE_SPACING.DOUBLE
    st.paragraph_format.space_after = Pt(0)
    st.paragraph_format.space_before = Pt(0)

    for style_name, size_pt in (("Title", 16), ("Heading 1", 14), ("Heading 2", 12)):
        hs = doc.styles[style_name]
        hs.font.name = FONT
        hs.font.size = Pt(size_pt)
        hs.font.color.rgb = RGBColor(0, 0, 0)
        hs.paragraph_format.space_before = Pt(0)
        hs.paragraph_format.space_after = Pt(0)
        hs.paragraph_format.line_spacing_rule = WD_LINE_SPACING.DOUBLE

    for border in list(doc.styles.element.iter(qn("w:pBdr"))):
        border.getparent().remove(border)

    ln = OxmlElement("w:lnNumType")
    ln.set(qn("w:countBy"), "1")
    ln.set(qn("w:restart"), "continuous")
    ln.set(qn("w:distance"), "360")
    sec._sectPr.find(qn("w:pgMar")).addnext(ln)

    fp = sec.footer.paragraphs[0]
    fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
    fld = OxmlElement("w:fldSimple")
    fld.set(qn("w:instr"), "PAGE")
    r_el = OxmlElement("w:r")
    t_el = OxmlElement("w:t")
    t_el.text = "1"
    r_el.append(t_el)
    fld.append(r_el)
    fp._p.append(fld)

    def add_runs(p, s, size=None, bold=False, italic=False, force_hl=False):
        for part in PLACE.split(s):
            if not part:
                continue
            hl = force_hl or bool(PLACE.fullmatch(part))
            b, i, buf = bold, italic, ""
            k = 0

            def flush():
                nonlocal buf
                if buf:
                    run = p.add_run(buf)
                    run.bold, run.italic = b, i
                    run.font.name = FONT
                    run._element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
                    if size:
                        run.font.size = Pt(size)
                    if hl:
                        run.font.highlight_color = WD_COLOR_INDEX.YELLOW
                    buf = ""

            while k < len(part):
                if part.startswith("**", k) and not PLACE.fullmatch(part):
                    flush()
                    b = not b
                    k += 2
                elif part[k] == "*" and not PLACE.fullmatch(part):
                    flush()
                    i = not i
                    k += 1
                else:
                    buf += part[k]
                    k += 1
            flush()

    def para(s, size=None, bold=False, italic=False, align=None, keep_next=False, spacing=None, indent=None, marked_sentences=False):
        p = doc.add_paragraph()
        if marked and marked_sentences and orig_sents is not None:
            sents = split_sentences(s)
            for idx, sent in enumerate(sents):
                sep = " " if idx < len(sents) - 1 else ""
                rev = is_revised_sentence(sent, orig_sents)
                add_runs(p, sent + sep, size, bold, italic, force_hl=rev)
        else:
            add_runs(p, s, size, bold, italic)
        if align:
            p.alignment = align
        if keep_next:
            p.paragraph_format.keep_with_next = True
        if spacing is not None:
            p.paragraph_format.line_spacing = spacing
        if indent:
            p.paragraph_format.left_indent = Mm(indent)
            p.paragraph_format.first_line_indent = Mm(-indent)
        return p

    def set_cell_border(cell, **kw):
        tcPr = cell._tc.get_or_add_tcPr()
        b = tcPr.find(qn("w:tcBorders"))
        if b is None:
            b = OxmlElement("w:tcBorders")
            tcPr.append(b)
        for edge, val in kw.items():
            e = OxmlElement("w:" + edge)
            e.set(qn("w:val"), val)
            e.set(qn("w:sz"), "8")
            e.set(qn("w:space"), "0")
            e.set(qn("w:color"), "000000")
            b.append(e)

    def table_block(title, rows, legend, widths_mm):
        para(re.sub(r"^(Table \d+\.)", r"**\1**", title), size=11, bold=False, keep_next=True, spacing=1.15, marked_sentences=marked)
        tb = doc.add_table(rows=len(rows), cols=len(rows[0]))
        tb.autofit = False
        for ci, width_mm in enumerate(widths_mm):
            tb.columns[ci].width = Mm(width_mm)
        for ri, row in enumerate(rows):
            tr = tb.rows[ri]
            trPr = tr._tr.get_or_add_trPr()
            trPr.append(OxmlElement("w:cantSplit"))
            if ri == 0:
                trPr.append(OxmlElement("w:tblHeader"))
            for ci, val in enumerate(row):
                c = tr.cells[ci]
                c.width = Mm(widths_mm[ci])
                p = c.paragraphs[0]
                p.paragraph_format.line_spacing = 1.0
                p.alignment = WD_ALIGN_PARAGRAPH.LEFT if ci == 0 else WD_ALIGN_PARAGRAPH.CENTER
                hl_hdr = marked and ri == 0 and "(n =" in str(val)
                add_runs(p, str(val), size=9, bold=(ri == 0), force_hl=hl_hdr)
                borders = {}
                if ri == 0:
                    borders = dict(top="single", bottom="single")
                if ri == len(rows) - 1:
                    borders["bottom"] = "single"
                if borders:
                    set_cell_border(c, **borders)
        p = para(legend, size=9, spacing=1.0, marked_sentences=marked)
        p.paragraph_format.space_before = Pt(3)
        p.paragraph_format.space_after = Pt(10)

    blocks = [b.strip("\n") for b in re.split(r"\n\s*\n", text) if b.strip()]
    sec_name, i = "", 0
    in_title_block = True
    while i < len(blocks):
        b = blocks[i]
        if b.startswith("# "):
            p = para(b[2:], size=16, bold=True, spacing=1.15)
            p.style = doc.styles["Title"]
        elif b.startswith("## "):
            if in_title_block and marked:
                note_p = doc.add_paragraph()
                r = note_p.add_run(
                    "Revision R1 Marked Copy: yellow-highlighted text indicates revisions, updated harmonized numbers, "
                    "and newly added analyses introduced in response to Editor and Reviewer comments."
                )
                r.italic = True
                r.font.name = FONT
                r.font.size = Pt(10.5)
                r.font.highlight_color = WD_COLOR_INDEX.YELLOW
            in_title_block = False
            sec_name = b[3:].strip()
            p = para(sec_name, size=14, bold=True, keep_next=True)
            p.style = doc.styles["Heading 1"]
        elif b.startswith("### "):
            hl_sub = marked and (b[4:].strip() not in ORIG_MD.read_text(encoding="utf-8"))
            p = doc.add_paragraph()
            add_runs(p, b[4:], size=12, bold=True, italic=False, force_hl=hl_sub)
            p.paragraph_format.keep_with_next = True
            p.style = doc.styles["Heading 2"]
        elif b.startswith("**Table ") and i + 2 < len(blocks) and blocks[i + 1].startswith("|"):
            title = re.sub(r"^\*\*(.*)\*\*$", r"\1", b)
            lines = [l for l in blocks[i + 1].split("\n") if l.startswith("|")]
            rows = [[c.strip() for c in l.strip().strip("|").split("|")] for l in lines if not re.match(r"^\|[-|\s]+\|$", l)]
            widths = {7: [35, 19, 22, 22, 25, 23, 13.2], 6: [40, 17, 21, 25, 23, 33.2]}[len(rows[0])]
            table_block(title, rows, blocks[i + 2], widths)
            i += 2
        elif sec_name == "References":
            for l in b.split("\n"):
                is_new_ref = marked and ("10.1128/mbio.00651-25" in l or "10.1111/1749-4877.70202" in l)
                p = doc.add_paragraph()
                add_runs(p, l, size=12, force_hl=is_new_ref)
                p.paragraph_format.left_indent = Mm(8)
                p.paragraph_format.first_line_indent = Mm(-8)
        else:
            do_mark = marked and sec_name in (
                "Abstract", "Background", "Methods", "Results", "Discussion",
                "Conclusions", "List of abbreviations", "Declarations", "Additional files", "Figure legends",
            )
            for l in b.split("\n"):
                if sec_name == "Abstract":
                    l = re.sub(r"^(Background:|Results:|Conclusions:)\s*", r"**\1** ", l)
                para(l, marked_sentences=do_mark)
        i += 1

    cp = doc.core_properties
    cp.title = "Manuscript for BMC Microbiology (Revision R1)" + (" [Marked]" if marked else "")
    cp.author = "Senhong Ying; Lanxin Zhang; Xuan Wu; Zhirong Zhang; Rongzhong Huang; Rong Xiang"

    typo_counts = apply_scientific_typography(doc)
    apply_submission_layout(doc)
    doc.save(dst)
    print(f"Wrote {dst} ({dst.stat().st_size / 1024:.1f} KB); typography spans={sum(typo_counts.values())}, details={dict(typo_counts)}")


def main():
    final_txt = clean_and_renumber_md(R1_MD)
    orig_sents = build_orig_sentence_set(ORIG_MD.read_text(encoding="utf-8"))
    build_docx(final_txt, CLEAN_DOCX, marked=False)
    build_docx(final_txt, MARKED_DOCX, marked=True, orig_sents=orig_sents)


if __name__ == "__main__":
    main()
