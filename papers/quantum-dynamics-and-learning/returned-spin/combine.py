# Join Letter + Supplement into one PDF. Internal links are made explicit first,
# because both files use the same anchor names (equation.1, section.1, ...).
from pypdf import PdfReader, PdfWriter
from pypdf.generic import ArrayObject, NameObject, FloatObject, NullObject
w=PdfWriter(); start=0; links=0; jobs=[]
for f,name in (('build/letter.pdf','Letter'),('build/supplement.pdf','Supplemental Material')):
    r=PdfReader(f); nd=r.named_destinations; n=len(r.pages)
    for p in r.pages: w.add_page(p)
    for k in range(n):
        for a in w.pages[start+k].get('/Annots') or []:
            a=a.get_object(); act=a.get('/A'); act=act.get_object() if act is not None else None
            d=act.get('/D') if act is not None and act.get('/S')=='/GoTo' else a.get('/Dest')
            if d is None: continue
            t=nd[str(d)]; q=r.get_destination_page_number(t)
            jobs.append((a,act,start+q,t)); links+=1
    w.add_outline_item(name,start)
    start+=n
for a,act,q,t in jobs:
    num=lambda v: FloatObject(v) if v is not None and not isinstance(v,NullObject) else NullObject()
    dest=ArrayObject([w.pages[q].indirect_reference,NameObject('/XYZ'),num(t.left),num(t.top),NullObject()])
    if act is not None: act[NameObject('/D')]=dest
    else: a[NameObject('/Dest')]=dest
w.add_metadata({'/Title':'Returned spin reveals quantum memory (Letter and Supplemental Material)','/Author':'Markus Baumann'})
w.write('paper.pdf'); print(start,'pages,',links,'internal links')
