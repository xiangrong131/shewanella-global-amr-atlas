"""Inspect PDF operators and package R-authored typography layers.

This module never draws a label or plots data. R owns the typography decisions,
modified graphics streams, and native Cairo text layers; Python only exposes the
PDF container and checks invariant scientific paths and embedded images.
"""
from pathlib import Path
import csv, hashlib, json, math, sys
import pymupdf as fitz
from pypdf import PdfReader, PdfWriter
from pypdf.generic import ContentStream, DecodedStreamObject, NameObject

ROOT=Path(__file__).parent
BASEFIG=ROOT/'baseline_figs'
STAGE=ROOT.parents[2]
assert BASEFIG.is_dir(), 'Restore the bundled immutable version12 figure inputs'
def save(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def csvwrite(p,rows,fields):
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fields);w.writeheader();w.writerows(rows)
def mul(a,b):
    a0,a1,a2,a3,a4,a5=a;b0,b1,b2,b3,b4,b5=b
    return [a0*b0+a2*b1,a1*b0+a3*b1,a0*b2+a2*b3,a1*b2+a3*b3,a0*b4+a2*b5+a4,a1*b4+a3*b5+a5]
def xy(m,x,y):return (m[0]*x+m[2]*y+m[4],m[1]*x+m[3]*y+m[5])
def inspect():
    out=ROOT/'operator_inputs';out.mkdir(exist_ok=True)
    inventory=[]
    for p in sorted(BASEFIG.glob('*.pdf')):
        key=p.stem;folder=out/key;folder.mkdir(exist_ok=True)
        reader=PdfReader(p);page=reader.pages[0];cs=ContentStream(page.get_contents(),reader);ops=cs.operations
        textdata=cs.get_data().decode('latin1').splitlines();assert len(textdata)==len(ops),(key,len(textdata),len(ops))
        (folder/'ops.txt').write_text('\n'.join(textdata)+'\n',encoding='latin1')
        doc=fitz.open(p);trace=doc[0].get_texttrace();shows=[i for i,(a,o) in enumerate(ops) if o in [b'Tj',b'TJ',b"'",b'"']];assert len(shows)==len(trace)
        btgroups=[];current=None;opgroups={}
        for i,(a,o) in enumerate(ops):
            if o==b'BT':assert current is None;current={'id':len(btgroups),'start':i,'end':None,'shows':[]};btgroups.append(current)
            if o in [b'Tj',b'TJ',b"'",b'"']:current['shows'].append(i);opgroups[i]=current['id']
            if o==b'ET':current['end']=i;current=None
        chars=[];segments=[]
        for si,(opidx,tr) in enumerate(zip(shows,trace)):
            text=''.join(chr(c[0]) for c in tr['chars'])
            segments.append({'id':si,'group':opgroups[opidx],'op':opidx,'text':text,'font':tr['font'],'size':tr['size'],'flags':tr['flags'],'x0':tr['bbox'][0],'y0':doc[0].rect.height-tr['bbox'][3],'x1':tr['bbox'][2],'y1':doc[0].rect.height-tr['bbox'][1],'dx':tr['dir'][0],'dy':-tr['dir'][1]})
            for ci,c in enumerate(tr['chars']):
                chars.append({'segment':si,'index':ci,'char':chr(c[0]),'x':c[2][0],'y':doc[0].rect.height-c[2][1],'size':tr['size'],'italic':int(bool(tr['flags']&2)),'bold':int(bool(tr['flags']&16)),'font':tr['font'],'color':'#'+''.join(f'{round(v*255):02x}' for v in tr['color'][:3]),'dx':tr['dir'][0],'dy':-tr['dir'][1]})
        csvwrite(folder/'segments.csv',segments,list(segments[0]));csvwrite(folder/'chars.csv',chars,list(chars[0]));csvwrite(folder/'bt_groups.csv',[{k:v for k,v in g.items() if k!='shows'} for g in btgroups],['id','start','end'])
        # Direct-page path inspection only. All path-effect text in the source
        # figures is emitted directly; nested marker forms are not entered.
        state={'ctm':[1,0,0,1,0,0],'fill':'','stroke':''};stack=[];pts=[];ncurves=0;nmove=0;paths=[]
        for i,(a,o) in enumerate(ops):
            if o==b'q':stack.append(dict(state,ctm=list(state['ctm'])))
            elif o==b'Q':state=stack.pop()
            elif o==b'cm':state['ctm']=mul(state['ctm'],list(map(float,a)))
            elif o in [b'rg',b'g']:state['fill']=','.join(str(float(x)) for x in a)
            elif o in [b'RG',b'G']:state['stroke']=','.join(str(float(x)) for x in a)
            elif o==b'm':pts.append(xy(state['ctm'],*map(float,a)));nmove+=1
            elif o==b'l':pts.append(xy(state['ctm'],*map(float,a)))
            elif o in [b'c',b'v',b'y']:
                aa=list(map(float,a));pts.extend(xy(state['ctm'],aa[j],aa[j+1]) for j in range(0,len(aa),2));ncurves+=1
            elif o==b're':
                x,y,w,h=map(float,a);pts.extend(xy(state['ctm'],u,v) for u,v in [(x,y),(x+w,y),(x+w,y+h),(x,y+h)])
            elif o in [b'f',b'f*',b'F',b'S',b's',b'B',b'B*',b'b',b'b*',b'n']:
                if pts and o!=b'n':
                    xx,yy=zip(*pts);paths.append({'op':i,'operator':o.decode(),'x0':min(xx),'y0':min(yy),'x1':max(xx),'y1':max(yy),'curves':ncurves,'moves':nmove,'fill':state['fill'],'stroke':state['stroke']})
                pts=[];ncurves=0;nmove=0
        csvwrite(folder/'paths.csv',paths,list(paths[0]))
        record={'key':key,'path':str(p),'sha256':sha(p),'width':float(doc[0].rect.width),'height':float(doc[0].rect.height),'operators':len(ops),'segments':len(segments),'bt_groups':len(btgroups),'direct_painted_paths':len(paths)}
        inventory.append(record);save(folder/'metadata.json',record)
    save(out/'inventory.json',inventory);csvwrite(out/'inventory.csv',inventory,list(inventory[0]));print('Inspected',len(inventory),'PDF containers; no visual output authored.')

def package():
    results=[]
    for row in csv.DictReader((ROOT/'operator_inputs/inventory.csv').open()):
        key=row['key'];folder=ROOT/'operator_inputs'/key;changes=ROOT/'r_outputs'/key
        if not (changes/'ops.txt').exists():continue
        source=BASEFIG/(key+'.pdf');reader=PdfReader(source);writer=PdfWriter();writer.clone_document_from_reader(reader)
        stream=DecodedStreamObject();stream.set_data((changes/'ops.txt').read_bytes());writer.pages[0][NameObject('/Contents')]=writer._add_object(stream)
        overlay=PdfReader(changes/'labels.pdf');assert len(overlay.pages)==1
        writer.pages[0].merge_page(overlay.pages[0],over=True,expand=False)
        dst=STAGE/'05_scripts_and_inputs/in/figs_pdf'/(key+'.pdf')
        with dst.open('wb') as f:writer.write(f)
        before=fitz.open(source);after=fitz.open(dst)
        assert before[0].rect==after[0].rect
        assert [(x['digest'],x['bbox']) for x in before[0].get_image_info(hashes=True)]==[(x['digest'],x['bbox']) for x in after[0].get_image_info(hashes=True)]
        results.append({'key':key,'source_sha256':sha(source),'dest_sha256':sha(dst),'page_boxes_equal':True,'images_and_placement_equal':True,'source':str(source),'destination':str(dst)})
        if key[0]=='F':shutil_copy(dst,STAGE/'02_figures'/('Fig'+key[1:]+'.pdf'))
    save(ROOT/'pdf_container_packaging.json',results);print('Packaged',len(results),'R-authored text layers; original page boxes and image digests unchanged.')
def shutil_copy(a,b):
    import shutil;shutil.copy2(a,b)
if __name__=='__main__':{'inspect':inspect,'package':package}[sys.argv[1]]()
