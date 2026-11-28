#!/usr/bin/env python3
"""Raise positive vector strokes <=0.25 pt to 0.26 pt without redrawing.

Only PDF graphics content streams are changed; font CharProcs and images are
never entered. Raw stream bytes outside the width tokens stay byte-identical.
The parsed operation sequences, paths, text, colours, images and page boxes are
checked before publication. Zero-width settings used by fill-only patches are
left alone; a visible zero-width stroke is an error requiring source review.
"""
from pathlib import Path
import argparse, collections, hashlib, json, math, re, shutil
import numpy as np
import pymupdf as fitz
from PIL import Image, ImageDraw
from pypdf import PdfReader, PdfWriter
from pypdf.generic import ContentStream, DecodedStreamObject

NUM_WIDTH = re.compile(rb'(?<![A-Za-z0-9_.+\-])([+]?(?:\d+\.\d*|\.\d+|\d+))([ \t\r\n]+w)(?=[ \t\r\n]|$)')

def canonical(obj):
    if isinstance(obj, (str, bytes, int, bool)) or obj is None:
        return obj.hex() if isinstance(obj, bytes) else obj
    if isinstance(obj, float):
        return round(obj, 6)
    if isinstance(obj, dict):
        return {str(k): canonical(v) for k,v in obj.items()}
    if isinstance(obj, (list, tuple, fitz.Point, fitz.Rect, fitz.Quad)):
        return [canonical(v) for v in obj]
    return str(obj)

def vector_signature(page):
    # Width is the only property intentionally allowed to change.
    return [canonical({k:v for k,v in d.items() if k != 'width'}) for d in page.get_drawings()]

def graphics_streams(reader):
    streams=[]; seen=set()
    def add(obj):
        obj=obj.get_object()
        key=id(obj)
        if key not in seen:
            seen.add(key); streams.append(obj)
    def forms(resources):
        if not resources:return
        for ref in resources.get('/XObject',{}).get_object().values() if hasattr(resources.get('/XObject',{}),'get_object') else resources.get('/XObject',{}).values():
            obj=ref.get_object()
            if obj.get('/Subtype')=='/Form' and id(obj) not in seen:
                add(obj); forms(obj.get('/Resources',{}))
    for page in reader.pages:
        contents=page.get('/Contents')
        if contents:
            obj=contents.get_object()
            if isinstance(obj,list):
                for stream in obj:add(stream)
            else:add(obj)
        forms(page.get('/Resources',{}))
    return streams

def operation_check(before, after):
    a=ContentStream(DecodedStreamObject(),None);a.set_data(before)
    b=ContentStream(DecodedStreamObject(),None);b.set_data(after)
    aa,bb=a.operations,b.operations
    assert len(aa)==len(bb), 'PDF operator count changed'
    n=0
    for (av,ao),(bv,bo) in zip(aa,bb):
        assert ao==bo,'PDF operator changed'
        if av != bv:
            assert ao==b'w' and len(av)==len(bv)==1 and 0<float(av[0])<=.25 and abs(float(bv[0])-.26)<1e-12, 'A non-width operand changed'
            n+=1
    return n

def fix_pdf(source, dest):
    before=fitz.open(source)
    assert len(before)==1,'Expected single-page figure'
    visible=[d['width'] for d in before[0].get_drawings() if d['type'] in ('s','fs')]
    assert not any(w<=0 for w in visible),'Visible zero-width stroke requires manual source review'
    original_reader=PdfReader(source)
    writer=PdfWriter();writer.clone_document_from_reader(original_reader)
    n=0
    for stream in graphics_streams(writer):
        raw=stream.get_data()
        replacements=[]
        def replace(m):
            if 0<float(m.group(1))<=.25:
                replacements.append(float(m.group(1)))
                return b'0.26'+m.group(2)
            return m.group(0)
        edited=NUM_WIDTH.sub(replace,raw)
        checked=operation_check(raw,edited)
        assert checked==len(replacements),'Width-token matches do not match parsed graphics operators'
        if checked:
            stream.set_data(edited);n+=checked
    if not n:
        shutil.copy2(source,dest)
    else:
        with open(dest,'wb') as f:writer.write(f)
    after=fitz.open(dest)
    pa,pb=before[0],after[0]
    assert pa.rect==pb.rect and pa.mediabox==pb.mediabox and pa.cropbox==pb.cropbox,'Page boxes changed'
    assert canonical(pa.get_text('rawdict'))==canonical(pb.get_text('rawdict')),'Text or glyph coordinates changed'
    assert vector_signature(pa)==vector_signature(pb),'Vector paths, geometry, colour or other graphics properties changed'
    assert canonical(pa.get_image_info(hashes=True))==canonical(pb.get_image_info(hashes=True)),'Image content or placement changed'
    olddraw,newdraw=pa.get_drawings(),pb.get_drawings()
    expected=0
    for od,nd in zip(olddraw,newdraw):
        if od['width']!=nd['width']:
            assert od['type'] in ('s','fs') and 0<od['width']<=.25+1e-6 and abs(nd['width']-.26)<1e-6,'Unexpected rendered width change'
            expected+=1
    strokes=[x['width'] for x in newdraw if x['type'] in ('s','fs')]
    assert min(strokes)>.25,'A visible stroke still fails the >0.25pt requirement'
    # Pixel changes must lie near paths whose widths were changed. This check
    # supplements the exact operator/path/text/image invariance checks above.
    scale=300/72
    x=pa.get_pixmap(matrix=fitz.Matrix(scale,scale),alpha=False)
    y=pb.get_pixmap(matrix=fitz.Matrix(scale,scale),alpha=False)
    xa=np.frombuffer(x.samples,dtype=np.uint8).reshape(x.height,x.width,x.n)
    ya=np.frombuffer(y.samples,dtype=np.uint8).reshape(y.height,y.width,y.n)
    diff=np.any(xa!=ya,axis=2)
    mask=Image.new('1',(x.width,x.height)); dr=ImageDraw.Draw(mask)
    for od,nd in zip(olddraw,newdraw):
        if od['width']!=nd['width']:
            r=od['rect']+(-.5,-.5,.5,.5)
            dr.rectangle([math.floor(r.x0*scale),math.floor(r.y0*scale),math.ceil(r.x1*scale),math.ceil(r.y1*scale)],fill=1)
    outside=int(np.count_nonzero(diff & ~np.asarray(mask,dtype=bool)))
    assert outside==0,f'{outside} changed pixels fall outside changed-stroke bounds'
    return {'file':source.name,'width_operators_changed':n,'visible_strokes_changed':expected,'min_stroke_before_pt':min(visible),'min_stroke_after_pt':min(strokes),'text_and_glyph_coordinates_equal':True,'vector_paths_and_colours_equal':True,'page_boxes_equal':True,'images_equal':True,'render_dpi':300,'changed_pixels':int(diff.sum()),'total_pixels':int(diff.size),'changed_pixels_outside_changed_stroke_bounds':outside,'sha256_before':hashlib.sha256(source.read_bytes()).hexdigest(),'sha256_after':hashlib.sha256(dest.read_bytes()).hexdigest()}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--source-dir',required=True);ap.add_argument('--main-dir',required=True);ap.add_argument('--report',required=True);args=ap.parse_args()
    source=Path(args.source_dir);main_dir=Path(args.main_dir);preserved=source/'preserved_originals'
    preserved.mkdir(exist_ok=True);main_dir.mkdir(exist_ok=True)
    report=[]
    files=sorted(source.glob('*.pdf'),key=lambda p:(p.stem[0],int(p.stem[1:])))
    for path in files:
        original=preserved/path.name
        if not original.exists():shutil.copy2(path,original)
        tmp=path.with_suffix('.widthfix.tmp.pdf')
        entry=fix_pdf(original,tmp)
        tmp.replace(path)
        if path.stem.startswith('F'):
            published=main_dir/f'Fig{path.stem[1:]}.pdf';shutil.copy2(path,published)
            if entry['width_operators_changed']:
                with fitz.open(path) as pdf:
                    pix=pdf[0].get_pixmap(matrix=fitz.Matrix(300/72,300/72),alpha=False)
                    im=Image.frombytes('RGB',(pix.width,pix.height),pix.samples)
                    im.save(published.with_suffix('.png'),dpi=(300,300))
        report.append(entry)
    Path(args.report).write_text(json.dumps(report,ensure_ascii=False,indent=2))
    print(json.dumps({'figures_checked':len(report),'figures_changed':sum(x['width_operators_changed']>0 for x in report),'visible_strokes_changed':sum(x['visible_strokes_changed'] for x in report),'all_invariance_and_pixel_checks_passed':True,'report':args.report},indent=2))

if __name__=='__main__':main()
