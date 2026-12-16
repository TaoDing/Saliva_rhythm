# Panel 2a: Seven-time-point species clusters
# Run from the package root: python3 run_panel.py --run 2a
# Source provenance and input mappings: manifest.json.

"""Vector-native publication graphics from the independently calculated R results."""
from pathlib import Path
import json, math, html, re, xml.etree.ElementTree as ET
import numpy as np
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

P=Path(__file__).resolve().parent
D=json.loads((P/'analysis.json').read_text())
for n,f in [('Arial','Arial.ttf'),('Arial-Bold','Arial Bold.ttf'),('Arial-Italic','Arial Italic.ttf')]:
    pdfmetrics.registerFont(TTFont(n,'/System/Library/Fonts/Supplemental/'+f))
W,H=1200,880
INK='#25343D'; MUTED='#62717B'; GRID='#DBE1E6'
COL=['#619CFF','#F8766D','#F6C85F']; DARK=['#3777C5','#D75851','#A77B12']
CL=np.asarray(D['clusters']); Z=np.asarray(D['z']); CENT=np.asarray(D['centroids'])
ORDER=np.asarray(D['row_order']); TIMES=D['times']; N=len(CL)
parts=[]
def start(title):
    global parts
    parts=[f'<svg xmlns="http://www.w3.org/2000/svg" width="180mm" height="132mm" viewBox="0 0 {W} {H}"><title>{html.escape(title)}</title>']
    rect(0,0,W,H,'#FFFFFF')
def rect(x,y,w,h,fill='none',stroke='none',sw=1,opacity=1):
    parts.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" opacity="{opacity}"/>')
def text(x,y,s,size=17,color=INK,bold=False,anchor='start',italic=False):
    parts.append(f'<text x="{x}" y="{y}" fill="{color}" font-family="Arial" font-size="{size}" font-weight="{"bold" if bold else "normal"}" font-style="{"italic" if italic else "normal"}" text-anchor="{anchor}">{html.escape(str(s))}</text>')
def line(x,y,x2,y2,c=GRID,sw=1,dash='',opacity=1):
    parts.append(f'<path d="M {x} {y} L {x2} {y2}" fill="none" stroke="{c}" stroke-width="{sw}" stroke-dasharray="{dash}" opacity="{opacity}"/>')
def polyline(xs,ys,c=INK,sw=1,opacity=1):
    pts=' L '.join(f'{x:.5f} {y:.5f}' for x,y in zip(xs,ys))
    parts.append(f'<path d="M {pts}" fill="none" stroke="{c}" stroke-width="{sw}" opacity="{opacity}" stroke-linecap="round" stroke-linejoin="round"/>')
def circle(x,y,r,c): parts.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}"/>')
def finish(name):
    svg='\n'.join(parts+['</svg>']);(P/(name+'.svg')).write_text(svg);return svg
def zcolor(v):
    v=float(np.clip(v,-2.5,2.5)); a=np.array([45,104,166]) if v<0 else np.array([202,73,71]); w=min(abs(v)/2.5,1)
    rgb=np.rint((1-w)*np.array([250,250,248])+w*a).astype(int)
    return '#%02x%02x%02x'%tuple(rgb)
def htree(xc,y0,height):
    positions={-(i+1):(xc[i],y0) for i in range(7)}; hs=D['time_heights']; mx=max(hs)
    for i,(a,b) in enumerate(D['time_merge']):
        xa,ya=positions[a];xb,yb=positions[b]; yy=y0-height*hs[i]/mx
        line(xa,ya,xa,yy,INK,1.5);line(xb,yb,xb,yy,INK,1.5);line(xa,yy,xb,yy,INK,1.5)
        positions[i+1]=((xa+xb)/2,yy)
    cut=(hs[3]+hs[4])/2;cy=y0-height*cut/mx
    line(xc[0]-20,cy,xc[-1]+20,cy,'#97A1AA',1,'4 4')
    text(xc[-1]+27,cy+4,'k = 3',13,MUTED)
def bands(x,y,w,h):
    for left,count,c in [(0,2,COL[0]),(2,3,COL[1]),(5,2,COL[2])]:rect(x+w*left/7,y,w*count/7,h,c,opacity=.10)

start('Species trajectories across seven daily time points')
text(30,38,'Species trajectories across seven daily time points',27,bold=True)
text(30,66,f'{N} metagenomic species  |  126 samples  |  3 participants  |  Days 1-6',17,MUTED)
text(30,111,'a',26,bold=True);text(63,109,'All-species trajectory heatmap',21,bold=True)
text(63,133,'Unsupervised time-point clustering',15,MUTED)
x0,x1,y0,y1=110,635,314,786
cw=(x1-x0)/7;xc=[x0+cw*(i+.5) for i in range(7)]
htree(xc,238,91)
for i,t in enumerate(TIMES):text(xc[i],261,t,20,bold=True,anchor='middle')
for j,(i,n,label) in enumerate([(0,2,'Night'),(2,3,'Day'),(5,2,'Presleep')]):
    rect(x0+i*cw,277,n*cw,24,COL[j]);text(x0+(i+n/2)*cw,294,label,15,INK,anchor='middle')
rh=(y1-y0)/N
for pos,ind in enumerate(ORDER):
    for t in range(7):rect(x0+t*cw,y0+pos*rh,cw+.04,rh+.04,zcolor(Z[ind,t]))
    rect(92,y0+pos*rh,9,rh+.04,COL[CL[ind]-1])
for k in range(1,4):
    loc=np.where(CL[ORDER]==k)[0]; mid=y0+(loc[0]+loc[-1]+1)*rh/2
    text(78,mid-3,f'C{k}',17,DARK[k-1],True,'end');text(78,mid+16,f'n={len(loc)}',13,MUTED,anchor='end')
    if loc[-1]<N-1:line(90,y0+(loc[-1]+1)*rh,x1,y0+(loc[-1]+1)*rh,'#FFFFFF',2)
for pos in [2,5]:line(x0+pos*cw,y0,x0+pos*cw,y1,'#FFFFFF',1.8)
rect(x0,y0,x1-x0,y1-y0,'none',GRID,.7)
for i in range(180):rect(112+i*1.6,819,1.62,11,zcolor(-2.5+5*i/179))
for xx,lab in [(112,'-2.5'),(256,'0'),(400,'2.5')]:text(xx,848,lab,13,MUTED,anchor='middle')
text(423,830,'Species Z-score',15,MUTED)

text(720,111,'b',26,bold=True);text(754,109,'Unsupervised trajectory clusters',21,bold=True)
titles=['Night-associated','Day-associated','Presleep-associated']
for k,yt in enumerate([167,387,607]):
    count=int(np.sum(CL==k+1));text(754,yt-13,f'C{k+1}: {titles[k]}',20,DARK[k],True)
    text(1155,yt-13,f'{count} species',15,MUTED,anchor='end')
    px,py,pw,ph=782,yt+8,368,148;xs=np.array([px+pw*(i+.5)/7 for i in range(7)])
    yp=lambda a:py+ph*(2.5-np.asarray(a))/5
    bands(px,py,pw,ph)
    for v in [-2,0,2]:
        line(px,yp(v),px+pw,yp(v),GRID,.65,'3 3' if v==0 else '')
        text(px-9,yp(v)+4,v,13,MUTED,anchor='end')
    for ind in np.where(CL==k+1)[0]:polyline(xs,yp(Z[ind]),'#8B969E',.65,.22)
    polyline(xs,yp(CENT[k]),DARK[k],3)
    for xx,yy in zip(xs,yp(CENT[k])):circle(xx,yy,3.2,DARK[k])
    line(px,py,px,py+ph,INK,.8);line(px,py+ph,px+pw,py+ph,INK,.8)
    for xx,t in zip(xs,TIMES):text(xx,py+ph+20,t,15,INK,anchor='middle')
text(955,840,'Gray: each species   Bold: cluster mean',14,MUTED,anchor='middle')
text(30,873,'Per-species Z-scores of participant-balanced mean abundance; no smoothing or significance-based species selection.',14,MUTED)
main=finish('all_species_trajectory_clusters')

start('Clustering diagnostics and sensitivity')
text(30,38,'Clustering diagnostics and sensitivity',27,bold=True)
text(30,68,'Three-group agreement is descriptive, not independent validation of the proposed periods.',17,MUTED)
def kplot(x,y,w,h,rows,title):
    text(x,y-25,title,20,bold=True);kk=[a['k'] for a in rows];vv=[a['silhouette'] for a in rows]
    lo=0;hi=max(vv)*1.20;px=lambda k:x+30+(k-min(kk))/(max(kk)-min(kk))*(w-45);py=lambda v:y+h-v/hi*h
    for v in [0,.1,.2,.3]:
        if v<hi:line(x+30,py(v),x+w,py(v),GRID);text(x+22,py(v)+5,f'{v:.1f}',13,MUTED,anchor='end')
    polyline([px(k) for k in kk],[py(v) for v in vv],INK,2)
    for k,v in zip(kk,vv):circle(px(k),py(v),4,COL[0] if v==max(vv) else INK);text(px(k),y+h+23,k,15,anchor='middle')
    text(x+w/2,y+h+47,'Number of clusters (k)',15,MUTED,anchor='middle')
    text(x+35,y+17,f'Highest silhouette: k = {kk[int(np.argmax(vv))]}',15,DARK[0],True)
kplot(30,144,525,142,D['species_k'],'Species trajectories: data-selected k = 3')
kplot(642,144,525,142,D['time_k'],'Seven time points: k = 2 has higher silhouette')
text(30,387,'Time-point grouping at k = 3',22,bold=True)
text(30,412,'Changed subsets can lose zero-variance species; the full-data analysis retains all 236 species.',15,MUTED)
headers=[(40,'Data / sensitivity analysis'),(641,'Partition'),(916,'AB / CDE / FG')]
for x,l in headers:text(x,449,l,16,bold=True)
line(30,459,1170,459,INK,1)
for i,r in enumerate(D['sensitivity']):
    yy=484+i*22
    if i%2==0:rect(30,yy-16,1140,22,'#F5F7F9')
    text(40,yy,r['analysis'],14);text(641,yy,r['partition_k3'],14)
    text(944,yy,'Matches' if r['matches_AB_CDE_FG'] else 'Does not match',14,'#237C65' if r['matches_AB_CDE_FG'] else '#986523')
text(30,840,'Only 3 independent participants; repeated days do not increase the number of independent participants.',16,MUTED)
text(30,864,'No inferential P-values are assigned to this post-hoc grouping.',16,MUTED)
diag=finish('clustering_diagnostics')

# Identical vector scenes in a two-page PDF with embedded, editable text.
scale=180/25.4*72/W
pdf=canvas.Canvas(str(P/'all_species_trajectory_clusters.pdf'),pagesize=(W*scale,H*scale))
pdf.setTitle('All-species seven-time-point trajectory clustering')
def render(el):
    a=el.attrib;tag=el.tag.split('}')[-1]
    if tag in ['title','desc']:return
    pdf.saveState();fill=a.get('fill','none');stroke=a.get('stroke','none');f=fill!='none';s=stroke!='none'
    if f:pdf.setFillColor(HexColor(fill))
    if s:pdf.setStrokeColor(HexColor(stroke))
    alpha=float(a.get('opacity',1));pdf.setFillAlpha(alpha);pdf.setStrokeAlpha(alpha)
    pdf.setLineWidth(float(a.get('stroke-width',1)));pdf.setDash([float(x) for x in a.get('stroke-dasharray','').split()])
    n=lambda key,default=0:float(a.get(key,default))
    if tag=='rect':pdf.rect(n('x'),n('y'),n('width'),n('height'),stroke=s,fill=f)
    elif tag=='circle':pdf.circle(n('cx'),n('cy'),n('r'),stroke=s,fill=f)
    elif tag=='path':
        ts=re.findall(r'[ML]|-?(?:\d*\.)?\d+(?:e[-+]?\d+)?',a['d'],re.I);p=pdf.beginPath();i=0
        while i<len(ts):
            cmd=ts[i];xy=list(map(float,ts[i+1:i+3]));i+=3
            (p.moveTo if cmd=='M' else p.lineTo)(*xy)
        pdf.drawPath(p,stroke=s,fill=f)
    elif tag=='text':
        font='Arial-Bold' if a.get('font-weight')=='bold' else 'Arial-Italic' if a.get('font-style')=='italic' else 'Arial'
        pdf.translate(n('x'),n('y'));pdf.scale(1,-1);pdf.setFont(font,n('font-size',17))
        fn={'start':pdf.drawString,'end':pdf.drawRightString,'middle':pdf.drawCentredString}[a.get('text-anchor','start')];fn(0,0,el.text or '')
    for ch in el:render(ch)
    pdf.restoreState()
for svg in [main]:
    pdf.saveState();pdf.scale(scale,scale);pdf.translate(0,H);pdf.scale(1,-1);render(ET.fromstring(svg));pdf.restoreState();pdf.showPage()
pdf.save()
print(P/'all_species_trajectory_clusters.pdf')
