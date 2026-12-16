"""Editable, entirely vector study overview; no source manuscript is modified."""
from pathlib import Path
import math, re, html, xml.etree.ElementTree as ET
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

for name,file in [('Arial','Arial.ttf'),('Arial-Bold','Arial Bold.ttf'),('Arial-Oblique','Arial Italic.ttf'),('Arial-BoldOblique','Arial Bold Italic.ttf')]:
    pdfmetrics.registerFont(TTFont(name, '/System/Library/Fonts/Supplemental/'+file))

OUT = Path(__file__).resolve().parent
W, H = 1440, 1110
INK, MUTED, LINE = '#253942', '#5A6B73', '#CDD7DC'
TEAL, TEAL_LIGHT = '#237C86', '#EAF5F5'
BLUE, RED, GOLD = '#619CFF', '#F8766D', '#F6C85F'
parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="180mm" height="138.75mm" viewBox="0 0 {W} {H}">',
         '<title>Figure 1a | Study design and experimental overview</title>',
         '<desc>Fully editable vector artwork with live text. Sampling is schematic, not proportional to elapsed time. Night denotes post-sleep samples A and B. No direct PorU cleavage or substrate competition is asserted.</desc>']
def add(s): parts.append(s)
def group(name,x=0,y=0,s=1): add(f'<g id="{name}" transform="translate({x},{y}) scale({s})">')
def end(): add('</g>')
def rect(x,y,w,h,fill='none',stroke='none',sw=1,rx=0):
    add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
def ellipse(x,y,rx,ry,fill='none',stroke=INK,sw=2):
    add(f'<ellipse cx="{x}" cy="{y}" rx="{rx}" ry="{ry}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
def circle(x,y,r,fill='none',stroke=INK,sw=2): ellipse(x,y,r,r,fill,stroke,sw)
def path(d,stroke=INK,sw=2,fill='none'):
    add(f'<path d="{d}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" stroke-linecap="round" stroke-linejoin="round"/>')
def line(x,y,x2,y2,c=INK,sw=2): path(f'M {x} {y} L {x2} {y2}',c,sw)
def text(x,y,t,size=21,color=INK,weight='normal',anchor='start',italic=False):
    add(f'<text x="{x}" y="{y}" font-family="Arial" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{anchor}" font-style="{"italic" if italic else "normal"}">{html.escape(t)}</text>')
def arrow(x,y,x2,y2,c=TEAL,sw=2.5):
    line(x,y,x2,y2,c,sw)
    a=math.atan2(y2-y,x2-x); n=8
    pts=[(x2-n*math.cos(a)+4*math.sin(a),y2-n*math.sin(a)-4*math.cos(a)),(x2,y2),(x2-n*math.cos(a)-4*math.sin(a),y2-n*math.sin(a)+4*math.cos(a))]
    path('M '+' L '.join(f'{p[0]} {p[1]}' for p in pts)+' Z',c,1,c)
def heading(num,title,y):
    circle(45,y-7,15,TEAL,'none'); text(45,y-1,str(num),17,'#FFFFFF','bold','middle')
    text(72,y,title,25,INK,'bold')
def icon(kind,x,y,s=1):
    group(f'{kind}-{len(parts)}',x,y,s)
    if kind=='wake':
        circle(13,10,7,INK,'none'); path('M 13 22 L 24 38 L 48 38 L 48 48 L 6 48 L 6 26',INK,3,INK)
        path('M 19 23 L 31 33 L 42 33','#FFFFFF',3)
    elif kind=='brush':
        path('M 9 49 C 17 40 19 28 30 20 L 40 8',TEAL,7)
        path('M 31 19 L 41 5 L 48 10 L 38 25 Z',LINE,1,'#F1F5F6')
        for q in range(4): line(34+q*2,17-q*3,40+q*2,21-q*3,MUTED,1.2)
    elif kind=='meal':
        circle(29,27,22,'#F5F7F8',LINE,2); circle(29,27,16,'#E6EBED','none')
        line(0,5,0,50,MUTED,3)
        for q in [-5,0,5]: line(q,3,q,19,MUTED,2)
        path('M -5 19 C -5 25 5 25 5 19',MUTED,2)
        path('M 60 4 L 60 50 M 60 4 C 51 13 51 25 60 27',MUTED,3)
    elif kind=='bed':
        line(1,5,1,48,INK,5); line(63,22,63,48,INK,5)
        rect(3,29,59,12,INK); circle(14,20,7,MUTED,'none'); rect(24,13,34,16,LINE,'none',1,5)
    elif kind=='tube':
        path('M 8 7 L 8 39 C 8 53 29 53 29 39 L 29 7 Z',MUTED,2,'#FFFFFF')
        path('M 11 28 L 11 39 C 11 49 26 49 26 39 L 26 28 Z','none',0,'#9CD3DD')
        rect(5,0,27,8,'#E6EBED',MUTED,2,2)
        line(22,19,28,19,LINE,1); line(22,24,28,24,LINE,1)
    elif kind=='dna':
        path('M 4 0 C 52 17 -4 37 44 55 M 44 0 C -4 17 52 37 4 55',TEAL,3)
        for yy in range(5,54,8):
            dx=17*math.cos(yy/55*2*math.pi); line(24-dx,yy,24+dx,yy,LINE,2)
    elif kind=='genome':
        circle(27,27,23,'none',TEAL,5)
        for a in [0,.7,1.5,2.3,3.1,4,4.7,5.5]:
            line(27+16*math.cos(a),27+16*math.sin(a),27+27*math.cos(a),27+27*math.sin(a),'#FFFFFF',2)
        path('M 18 30 L 24 20 L 31 34 L 37 24',MUTED,2)
    elif kind=='spectrum':
        line(0,50,60,50,MUTED,2); line(0,2,0,50,MUTED,2)
        for xx,hh in [(7,12),(14,23),(23,14),(31,43),(38,18),(48,31),(55,11)]: line(xx,49,xx,49-hh,TEAL,3)
    elif kind=='bacteria':
        for xx,yy,ang in [(0,0,0),(28,18,0),(5,35,0)]:
            rect(xx,yy,29,13,TEAL_LIGHT,TEAL,2,6)
            for q in [8,15,22]: circle(xx+q,yy+6,1.2,TEAL,'none')
    elif kind=='gel':
        rect(0,0,49,50,'#EFF3F5',LINE,2,3)
        for xx in [7,19,31,41]:
            rect(xx,4,4,5,MUTED)
        for xx,ys in [(7,[15,22,32,40]),(19,[15]),(31,[27,35,42]),(41,[15,23])]:
            for yy in ys: rect(xx,yy,5,2,TEAL)
    elif kind=='culture':
        ellipse(28,35,27,13,'#EAF5F5',TEAL,2); path('M 1 35 L 1 41 C 1 58 55 58 55 41 L 55 35',TEAL,2)
        for xx,yy in [(13,32),(27,30),(39,35),(23,42),(43,29)]: circle(xx,yy,2.3,TEAL,'none')
    elif kind=='protein':
        for xx,yy,r in [(20,14,12),(36,16,11),(16,31,12),(34,34,14),(47,28,8)]: circle(xx,yy,r,TEAL_LIGHT,TEAL,2)
        path('M 6 24 C 14 18 20 42 28 22 C 36 7 47 18 42 39',TEAL,2)
    elif kind=='cell':
        path('M 10 7 C 22 -1 39 5 48 14 C 57 22 51 37 45 45 C 36 54 17 53 7 41 C -2 29 1 16 10 7 Z',TEAL,2,TEAL_LIGHT)
        ellipse(25,28,11,14,'#A5CDD0',TEAL,1.5)
        for xx,yy in [(13,15),(41,20),(39,40),(12,37)]: circle(xx,yy,2,TEAL,'none')
    end()

rect(0,0,W,H,'#FFFFFF')
text(17,31,'a',29,INK,'bold')
heading(1,'High-resolution longitudinal saliva sampling',48)
text(1398,48,'7 time points/day × 6 consecutive days',21,MUTED,anchor='end')

group('sampling-design')
xs=[180,340,500,660,820,1100,1270]
cols=['#D73027','#4575B4','#91BFDB','#FFFFBF','#FEE090','#FC8D59','#4A1486']
icon('wake',54,84,.8); text(79,144,'Wake',18,MUTED,anchor='middle')
for k,x in [('brush',252),('meal',414),('meal',574),('meal',734),('brush',1180),('bed',1354)]:
    icon(k,x-24,80,.75)
for x,label in [(268,'Brushing'),(434,'Breakfast'),(594,'Lunch'),(754,'Dinner'),(1198,'Brushing'),(1380,'Sleep')]:
    text(x,144,label,18,MUTED,anchor='middle')
text(45,185,'Day 1–6',21,INK,'bold')
arrow(151,178,1398,178,TEAL,4)
for x in [260,420,580,740,1185]: circle(x,178,4,INK,'none')
for x,c,l,t in zip(xs,cols,'ABCDEFG',['08:00','08:30','09:30','12:30','18:30','21:30','22:30']):
    circle(x,178,14,c,'#FFFFFF',1.3)
    text(x,215,l,22,INK,'bold','middle'); text(x,239,t,19,MUTED,anchor='middle')
for x,w,c,label in [(148,225,BLUE,'Night · post-sleep (AB)'),(462,395,RED,'Day · post-meal (CDE)'),(1039,293,GOLD,'Presleep (FG)')]:
    rect(x,255,w,32,c,'none',1,3); text(x+w/2,277,label,18,INK,'normal','middle')
line(710,298,710,319,LINE,2)
icon('tube',687,308,.65); text(724,337,'Saliva',20,INK,'bold')
end()

heading(2,'Multi-omics discovery',387)
group('multiomics-discovery')
for cx in [270,737,1200]:
    arrow(710,356,cx,403,LINE,1.8)
for i,(x,title,kind,lines) in enumerate([
    (32,'Community & bacterial load','dna',['16S rRNA gene sequencing','qPCR quantification']),
    (503,'Microbial functional potential','genome',['Shotgun metagenomics','eHOMD / MEROPS annotation']),
    (974,'Salivary metabolic landscape','spectrum',['Untargeted metabolomics','Histatin 5 and peptide patterns'])]):
    rect(x,407,435,107,'#F5F8F9','none',1,8)
    icon(kind,x+19,435,.86); text(x+89,437,title,21,INK,'bold')
    for j,t in enumerate(lines): text(x+89,467+26*j,t,20,MUTED)
for cx in [250,720,1190]: line(cx,520,cx,535,LINE,2)
line(250,535,1190,535,LINE,2); arrow(720,535,720,550,TEAL,2)
rect(33,556,1375,60,TEAL_LIGHT,'none',1,6)
text(57,580,'DAILY METABOLIC SHIFT',17,TEAL,'bold')
text(57,604,'Day: carbohydrate use',21,INK)
arrow(400,591,461,591,TEAL,2)
text(485,604,'Night: peptide / amino acid use',21,INK)
line(864,568,864,605,'#B6D6DA',1.5)
text(892,582,'HOST PEPTIDE CANDIDATE',17,TEAL,'bold')
text(892,605,'Histatin 5 (Hst5)',23,INK,'bold')
arrow(1100,618,1100,639,TEAL,2)
end()

heading(3,'Experimental validation of the Histatin 5–PorU axis',669)
group('wet-lab-validation')
for x in [33,500,967]: rect(x,688,440,253,'#FFFFFF',LINE,1.5,7)
text(55,720,'Nutrient use & peptide processing',22,INK,'bold')
text(522,720,'PorU-dependent mechanism',22,INK,'bold')
text(989,720,'Virulence & host response',22,INK,'bold')
icon('bacteria',61,743,.85); icon('gel',139,743,.85)
text(226,758,'Oral isolates',21,INK,'bold')
text(226,785,'± Hst5',21,MUTED)
text(55,829,'His / Arg / Lys utilization',21,INK)
text(55,861,'Hst5 cleavage · Tricine–SDS–PAGE',20,MUTED)
text(55,893,'Growth support · CFU',20,MUTED)

icon('protein',527,743,.88)
text(604,758,'P. gingivalis',21,INK,'bold',italic=True)
text(604,786,'WT vs ΔporU, ± Hst5',21,MUTED)
text(522,829,'PorU–Hst5 binding · SPR',21,INK)
text(522,861,'Bacterial RNA-seq · T9SS response',20,MUTED)
text(522,893,'Deletion tests · cleavage & growth',20,MUTED)

icon('culture',991,745,.85); icon('cell',1065,743,.85)
text(1140,758,'Bacterial assays',20,INK,'bold')
text(1140,785,'THP-1 cell model',20,MUTED)
text(989,829,'Biofilm · crystal violet',21,INK)
text(989,861,'Protease activity · RgpA secretion',20,MUTED)
text(989,893,'Inflammatory response · IL1B / TNFA',20,MUTED)
end()

for cx in [253,720,1187]: line(cx,942,cx,960,LINE,2)
line(253,960,1187,960,LINE,2); arrow(720,960,720,979,TEAL,2)
group('main-conclusions')
rect(33,984,1375,94,TEAL_LIGHT,'none',1,8)
text(58,1014,'MAIN FINDING',17,TEAL,'bold')
text(58,1052,'Histatin 5–PorU axis',25,INK,'bold')
arrow(350,1034,405,1034,TEAL,2.5)
text(433,1032,'Growth support ↑',26,TEAL,'bold')
text(433,1058,'Nutrient utilization',19,MUTED)
line(775,1003,775,1059,'#B6D6DA',1.5)
text(806,1032,'Virulence-associated phenotypes ↓',25,TEAL,'bold')
text(806,1058,'Biofilm · protease activity · inflammatory response',19,MUTED)
end()
text(1405,1100,'Schematic timeline; Night = post-sleep sampling, not nocturnal collection.',16,MUTED,anchor='end')
add('</svg>')
svg_path=OUT/'Figure1a_study_overview_editable.svg'
svg_path.write_text('\n'.join(parts),encoding='utf-8')

# Export the same scene to a vector PDF, retaining text, using a minimal SVG renderer.
pdf=canvas.Canvas(str(OUT/'Figure1a_study_overview_editable.pdf'),pagesize=(W*.354330709,H*.354330709))
pdf.setTitle('Figure 1a – Study design and experimental overview')
pdf.scale(.354330709,.354330709); pdf.translate(0,H); pdf.scale(1,-1)
def render(el):
    tag=el.tag.split('}')[-1]; a=el.attrib
    if tag in ['title','desc']: return
    pdf.saveState()
    for typ,vs in re.findall(r'(translate|scale)\(([^)]+)\)',a.get('transform','')):
        ns=[float(x) for x in re.split('[, ]+',vs)]
        if typ=='translate': pdf.translate(ns[0],ns[1] if len(ns)>1 else 0)
        else: pdf.scale(ns[0],ns[1] if len(ns)>1 else ns[0])
    fill=a.get('fill','none'); stroke=a.get('stroke','none')
    f=int(fill!='none'); s=int(stroke!='none')
    if f: pdf.setFillColor(HexColor(fill))
    if s: pdf.setStrokeColor(HexColor(stroke))
    pdf.setLineWidth(float(a.get('stroke-width',1))); pdf.setLineCap(1); pdf.setLineJoin(1)
    n=lambda k,default=0:float(a.get(k,default))
    if tag=='rect': pdf.roundRect(n('x'),n('y'),n('width'),n('height'),n('rx'),stroke=s,fill=f)
    elif tag=='ellipse': pdf.ellipse(n('cx')-n('rx'),n('cy')-n('ry'),n('cx')+n('rx'),n('cy')+n('ry'),stroke=s,fill=f)
    elif tag=='path':
        tokens=re.findall(r'[MLCZ]|-?(?:\d*\.)?\d+(?:e[-+]?\d+)?',a['d'],re.I); p=pdf.beginPath(); i=0
        while i<len(tokens):
            cmd=tokens[i].upper(); i+=1
            if cmd=='Z': p.close(); continue
            ct={'M':2,'L':2,'C':6}[cmd]; vv=list(map(float,tokens[i:i+ct])); i+=ct
            {'M':p.moveTo,'L':p.lineTo,'C':p.curveTo}[cmd](*vv)
        pdf.drawPath(p,stroke=s,fill=f)
    elif tag=='text':
        pdf.translate(n('x'),n('y')); pdf.scale(1,-1)
        bold=a.get('font-weight')=='bold'; italic=a.get('font-style')=='italic'
        font='Arial'+('-BoldOblique' if bold and italic else '-Bold' if bold else '-Oblique' if italic else '')
        pdf.setFont(font,n('font-size',21)); t=el.text or ''; align=a.get('text-anchor','start')
        {'middle':pdf.drawCentredString,'end':pdf.drawRightString,'start':pdf.drawString}[align](0,0,t)
    for c in el: render(c)
    pdf.restoreState()
render(ET.fromstring(svg_path.read_text()))
pdf.showPage(); pdf.save()
print(svg_path)
print(OUT/'Figure1a_study_overview_editable.pdf')
