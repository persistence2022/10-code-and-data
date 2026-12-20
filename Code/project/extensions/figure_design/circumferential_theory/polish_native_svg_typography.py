from pathlib import Path
import xml.etree.ElementTree as E
import hashlib,json,re,shutil
HERE=Path(__file__).resolve().parent;p=HERE/'Fig_C1_continuous_circumference.svg'
raw=HERE/'Fig_C1_continuous_circumference_matlab.svg'
if not raw.exists():shutil.copy2(p,raw)
E.register_namespace('','http://www.w3.org/2000/svg');E.register_namespace('xlink','http://www.w3.org/1999/xlink')
t=E.parse(raw);root=t.getroot();ns='{http://www.w3.org/2000/svg}';parents={c:n for n in root.iter() for c in n}
geometry=lambda: [(n.tag,sorted(n.attrib.items())) for n in root.iter() if n.tag in [ns+x for x in ['path','line','polygon','polyline','rect','circle','ellipse']]]
before=geometry()
def rich(group,x,y,parts,anchor='middle',size=17,rotate=None):
    z=E.SubElement(group,ns+'text',{'x':str(x),'y':str(y),'text-anchor':anchor,'font-family':'Times New Roman','font-size':str(size),'fill':'black','stroke':'none'})
    if rotate:z.set('transform',rotate)
    for text,italic,shift in parts:
        a={'font-style':'italic' if italic else 'normal'}
        if shift:a.update({'baseline-shift':shift,'font-size':'80%'})
        E.SubElement(z,ns+'tspan',a).text=text
    return z
nodes=[n for n in root.iter() if n.tag==ns+'text'];removed=set()
def remove(n):
    if n not in removed:parents[n].remove(n);removed.add(n)
for n in nodes:
    s=n.text or ''
    if s=='2 pi / n':n.text='2π / n';n.set('x','-40');n.set('y','-32')
    elif 'n >= 4' in s:n.text=s.replace('>=','≥')
    elif s=='Opposite sample':n.text='Opposite';n.set('y','22')
    elif s in ['m = 3','m = 5']:
        n.text=None;E.SubElement(n,ns+'tspan',{'font-style':'italic'}).text='m';E.SubElement(n,ns+'tspan',{'font-style':'normal'}).text=s[1:]
    elif re.search(r'\bm = [35]$',s):
        front,exponent=s.rsplit('m = ',1);n.text=front;E.SubElement(n,ns+'tspan',{'font-style':'italic'}).text='m';E.SubElement(n,ns+'tspan',{'font-style':'normal'}).text=' = '+exponent
    elif s=='J(theta) / J':
        remove(n)

        g=E.SubElement(root,ns+'g',{'transform':'translate(504,272) rotate(-90)'})
        rich(g,32,0,[('J',True,None),('(θ) / ',False,None),('J',True,None),('grid',False,'sub')])
        for q in nodes:
            if q.text=='grid' and 'rotate(-90)' in parents[q].get('transform',''):remove(q)
    elif s==' = sec(pi/n)':

        for q in nodes:
            tr=parents[q].get('transform','');m=re.search(r'translate\(([-\d.]+),([-\d.]+)\)',tr)
            if m and 660<float(m[1])<840 and 70<float(m[2])<96:remove(q)
        rich(root,759,85,[('J',True,None),('cont',False,'sub'),(' / ',False,None),('J',True,None),('grid',False,'sub'),(' = sec(π/',False,None),('n',True,None),(')',False,None),('m',True,'super')])
    elif s==' <= 1 - (1-c)/beta':
        for q in nodes:
            tr=parents[q].get('transform','');m=re.search(r'translate\(([-\d.]+),([-\d.]+)\)',tr)
            if m and 640<float(m[1])<830 and 645<float(m[2])<670:remove(q)
        rich(root,740,653,[('C',True,None),('cont',False,'sub'),(' ≤ 1 − (1 − ',False,None),('c',True,None),(') / ',False,None),('β',True,None),('n,m',True,'sub')])
assert before==geometry(),'Data geometry changed during typography.'
t.write(p,encoding='utf-8',xml_declaration=True)
sha=lambda q:hashlib.sha256(q.read_bytes()).hexdigest()
(HERE/'vector_typography.json').write_text(json.dumps({'status':'PASS_NATIVE_VECTOR_TEXT_TYPOGRAPHY','input_sha256':sha(raw),'output_sha256':sha(p),'native_svg_text_nodes':sum(n.tag==ns+'text' for n in root.iter()),'original_data_geometry_objects':len(before),'data_geometry_exactly_unchanged':True,'changes':'Times New Roman native text: Greek symbols, subscripts, italic variables and upright descriptive subscripts; no bitmap conversion.'},indent=2),encoding='utf-8')
print('PASS_NATIVE_VECTOR_TEXT_TYPOGRAPHY')
