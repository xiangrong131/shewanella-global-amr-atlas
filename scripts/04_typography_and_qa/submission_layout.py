"""Author-requested manuscript pagination; preserve text and run formatting."""
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

def text(el):
    return ''.join(el.xpath('.//w:t/text()'))

def flag(el, name, value=True):
    pp=el.get_or_add_pPr()
    child=pp.find(qn('w:'+name))
    if child is not None: pp.remove(child)
    child=getattr(pp,'get_or_add_'+name)()
    child.set(qn('w:val'),'1' if value else '0')

def apply_layout(doc):
    body=doc.element.body
    paragraphs=[e for e in body if e.tag==qn('w:p')]
    abstract=next(e for e in paragraphs if text(e)=='Abstract')
    background=next(e for e in paragraphs if text(e)=='Background')
    legends=next(e for e in paragraphs if text(e)=='Figure legends')
    # The caption, editable table and complete footnote move as a single block.
    for n in (1,2):
        caption=next(e for e in body if e.tag==qn('w:p') and text(e).startswith(f'Table {n}.'))
        table=caption.getnext(); note=table.getnext()
        assert table.tag==qn('w:tbl') and note.tag==qn('w:p')
        for e in (caption,table,note):
            body.remove(e); legends.addprevious(e)
        flag(caption,'pageBreakBefore')
        flag(caption,'keepNext')
        for p in table.xpath('.//w:p'):
            flag(p,'keepNext'); flag(p,'keepLines')
        flag(note,'keepNext',False); flag(note,'keepLines')
    # Keep title and full author metadata on the first page.
    for p in doc.paragraphs:
        if p._p is abstract:
            break
        p.paragraph_format.line_spacing=1.15
        p.paragraph_format.space_before=0
        p.paragraph_format.space_after=0
        p.paragraph_format.keep_with_next=True
    flag(abstract.getprevious(),'keepNext',False)
    for e in (abstract,background,legends):
        flag(e,'pageBreakBefore')
    # Abstract: 12 pt, 1.5 line spacing to retain keywords on its independent page; body: double spaced.
    in_abstract=False
    for p in doc.paragraphs:
        if p._p is abstract: in_abstract=True
        if p._p is background: break
        if in_abstract:
            p.paragraph_format.line_spacing=1.5
            p.paragraph_format.keep_together=True
            p.paragraph_format.keep_with_next=True
    flag(background.getprevious(),'keepNext',False)
