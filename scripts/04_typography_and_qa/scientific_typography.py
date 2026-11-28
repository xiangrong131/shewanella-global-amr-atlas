"""Apply narrowly scoped microbial manuscript typography to generated DOCX.

This changes run properties, not scientific terminology. Two equivalent plain-
text normalisations are intentional: author affiliation superscript Unicode
digits become real Word superscripts, and 1e−N becomes 10 with exponent −N.
"""
from copy import deepcopy
from collections import Counter
import json, re
from pathlib import Path
from docx.oxml.ns import qn
from docx.text.run import Run

TAXA = ['Shewanella','Ferrimonas','Providencia','Klebsiella','Salmonella',
        'Escherichia','Enterobacter','Citrobacter','Proteus','Raoultella',
        'Aeromonas','Vibrio']
SPECIES = ['algae','baltica','chilikensis','indica','oncorhynchi','oneidensis',
           'putrefaciens','seohaensis','xiamenensis','balearica']
TAXON = re.compile(r'\b(?:'+ '|'.join(TAXA) + r')\b|\b(?:Shewanella|S\.|Ferrimonas) ('+'|'.join(SPECIES)+r')\b')
BINOMIAL = re.compile(r'\b(?:Shewanella|S\.|Ferrimonas) (?:'+'|'.join(SPECIES)+r')\b')
BLA = re.compile(r'\bbla(?P<allele>\((?:OXA|NDM|CARB)(?:-\d+)?\)|(?:OXA|NDM|CARB)(?:-\d+)?)')
GENE = re.compile(r"\b(?:qnrA|pcp|sprT|endA|rsmE|accADCB|intI|qacE|sul[12]|floR|ble|aadA(?:2|16)|dfrA(?:16|27)|arr-3|tmexCD-toprJ|mcr-4(?:\.3|/-4\.3)?|tet\([AX][^)]*\)|(?:aph|aac)\([^)]*\)-[A-Za-z0-9]+|(?:mph|msr|mrx)\([AE]\))(?![A-Za-z0-9])")
PROTEIN = re.compile(r'\b(?:OXA|NDM|CARB)-\d+(?:-like)?\b|\b(?:IncC|QnrA|PER|VEB|CTX-M)\b')
SUP_TRANS = str.maketrans('⁰¹²³⁴⁵⁶⁷⁸⁹','0123456789')

def all_paragraphs(doc):
    yield from doc.paragraphs
    for table in doc.tables:
        for row in table.rows:
            for cell in row.cells:
                yield from cell.paragraphs

def format_document(doc, report_path=None):
    counts=Counter(); details=[]
    for pi,p in enumerate(all_paragraphs(doc)):
        original=p.text
        if not original: continue
        # Each character carries its source run's full rPr; split only as needed.
        chars=[]
        for run in p.runs:
            for ch in run.text:
                chars.append({'ch':ch,'source':run,'style':{}})
        if ''.join(c['ch'] for c in chars)!=original:
            raise ValueError('Unrecognised complex paragraph content; refuse to flatten fields/hyperlinks')
        def text(): return ''.join(c['ch'] for c in chars)
        local=Counter()
        def style_span(a,b,kind,**kw):
            for c in chars[a:b]: c['style'].update(kw)
            local[kind]+=1
        # Scientific notation is rendered as native Word exponent, outside URLs.
        for m in reversed(list(re.finditer(r'\b1e([−-]\d+)\b',text()))):
            source=chars[m.start()]['source']; exp=m.group(1).replace('-','−')
            replacement=[{'ch':x,'source':source,'style':{}} for x in '10']
            replacement += [{'ch':x,'source':source,'style':{'superscript':True,'italic':False}} for x in exp]
            chars[m.start():m.end()]=replacement;local['native_scientific_exponent']+=1
        s=text()
        for m in TAXON.finditer(s): style_span(*m.span(),'taxon_italic',italic=True)
        for m in BINOMIAL.finditer(s): style_span(*m.span(),'binomial_italic',italic=True)
        for m in GENE.finditer(s):
            if m.group(0).startswith('tet('):
                style_span(m.start(),m.start()+3,'tet_gene_prefix_italic',italic=True)
                style_span(m.start()+3,m.end(),'tet_class_upright',italic=False)
            else:
                style_span(*m.span(),'complete_gene_italic',italic=True)
        # Protein products and plasmid types retain upright baseline characters.
        for m in PROTEIN.finditer(s): style_span(*m.span(),'protein_or_replicon_upright',italic=False)
        for m in BLA.finditer(s):
            style_span(m.start(),m.start()+3,'bla_prefix_italic',italic=True)
            a,b=m.span('allele')
            if s[a:b].startswith('('):
                style_span(a,b,'metadata_parentheses_upright',italic=False)
                a,b=a+1,b-1
            style_span(a,b,'bla_allele_subscript',italic=False,subscript=True)
        # Only isolated statistical variables immediately preceding operators.
        for m in re.finditer(r'(?<!\w)([PqEkn])(?=\s*[=<>≤≥])',s):
            style_span(*m.span(1),'statistical_variable_italic',italic=True)
        if s.startswith('Monte Carlo permutation probabilities'):
            for m in re.finditer(r'\b[bB]\b',s):style_span(*m.span(),'permutation_variable_italic',italic=True)
        if any(ch in s for ch in '⁰¹²³⁴⁵⁶⁷⁸⁹'):
            for m in re.finditer(r'[⁰¹²³⁴⁵⁶⁷⁸⁹]+(?:,[⁰¹²³⁴⁵⁶⁷⁸⁹]+)*(?:[†‡])?',s):
                for c in chars[m.start():m.end()]:c['ch']=c['ch'].translate(SUP_TRANS)
                style_span(*m.span(),'author_affiliation_superscript',superscript=True)
        if s.startswith(('† ','‡ ')):
            style_span(0,1,'author_note_marker_superscript',superscript=True)
        if not local:continue
        # Preserve original run formatting, bookmarks, and all paragraph properties.
        groups=[]
        for c in chars:
            key=(id(c['source']),tuple(sorted(c['style'].items())))
            if groups and groups[-1][0]==key:groups[-1][1]+=c['ch']
            else:groups.append([key,c['ch'],c['source'],c['style']])
        old_runs=list(p.runs)
        insert_at=list(p._p).index(old_runs[0]._r)
        for run in old_runs:p._p.remove(run._r)
        for _,value,source,style in groups:
            r=p.add_run(value)
            if source._r.rPr is not None:r._r.insert(0,deepcopy(source._r.rPr))
            if 'italic' in style:r.italic=style['italic']
            if style.get('superscript'):r.font.superscript=True
            if style.get('subscript'):r.font.subscript=True
            p._p.remove(r._r);p._p.insert(insert_at,r._r);insert_at+=1
        counts.update(local)
        details.append({'paragraph_index_including_table_cells':pi,'types':dict(local),'before':original,'after':p.text})
    result={'status':'APPLIED','operation_counts':dict(counts),'paragraphs_processed':len(details),'details':details,
            'rules':{'taxa':'Italic genus/species; spp., strain labels and higher ranks preserved.','genes':'Italic gene symbols; bla italic plus upright allele subscript. For tet, the class designation in parentheses remains upright per the original nomenclature consensus.','proteins':'Upright baseline protein/family and IncC labels.','numbers':'True Word affiliation superscripts and scientific exponents.','statistics':'Italic P, q, E, k, n and permutation b/B in defined contexts.'}}
    if report_path:Path(report_path).write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    return result
