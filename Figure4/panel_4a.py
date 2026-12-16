# Panel 4a: Experimental workflow
# Run from the package root: python3 run_panel.py --run 4a
# Source provenance and input mappings: manifest.json.

from pathlib import Path
from html import escape

P=Path(__file__).resolve().parent
S=['<svg xmlns="http://www.w3.org/2000/svg" width="240mm" height="96mm" viewBox="0 0 1500 600">', '<title>Figure 4a: Hst5-associated transcriptional and protein changes in P. gingivalis</title>', '<desc>Experimental design supplied by the author. P. gingivalis cultured in BHI with or without Hst5; transcriptomic and proteomic profiling identify T9SS as the most prominently affected system. Molecular icons are schematic, not quantitative data.</desc>']
navy='#23384C'; muted='#667888'; blue='#2874C5'; yellow='#EABF00'; gold='#AA8100'; teal='#138D91'
def rect(x,y,w,h,fill,stroke='none',r=0,sw=1.5):
 S.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
def text(x,y,t,size=20,color=navy,anchor='start',bold=False,italic=False):
 S.append(f'<text x="{x}" y="{y}" fill="{color}" font-family="Arial, Helvetica, sans-serif" font-size="{size}" font-weight="{700 if bold else 400}" font-style="{"italic" if italic else "normal"}" text-anchor="{anchor}">{escape(t)}</text>')
def path(d,stroke=navy,sw=2,fill='none'):
 S.append(f'<path d="{d}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" stroke-linecap="round" stroke-linejoin="round"/>')
def circle(x,y,r,fill,stroke='none',sw=1):
 S.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
def arrow(x,y,x2,y2,c=muted):
 path(f'M{x},{y} L{x2},{y2}',c,2.7)
 import math
 a=math.atan2(y2-y,x2-x)
 pts=[(x2-11*math.cos(a)+5*math.sin(a),y2-11*math.sin(a)-5*math.cos(a)),(x2,y2),(x2-11*math.cos(a)-5*math.sin(a),y2-11*math.sin(a)+5*math.cos(a))]
 path('M'+' L'.join(f'{u},{v}' for u,v in pts),c,2,c)
def bug(x,y,scale=1):
 S.append(f'<g transform="translate({x},{y}) scale({scale})">')
 rect(-15,-7,30,14,'#B16B8C','#894768',7,1.4)
 path('M-8,0 Q-4,-5 0,0 T8,0','#F3D5E4',1.3)
 S.append('</g>')
def tube(x,y,c):
 S.append(f'<g id="culture_{x}">')
 path(f'M{x-39},{y} L{x-39},{y+112} Q{x-39},{y+149} {x},{y+149} Q{x+39},{y+149} {x+39},{y+112} L{x+39},{y} Z','#7E929F',2.2,'#FFFFFF')
 path(f'M{x-33},{y+49} Q{x},{y+57} {x+33},{y+49} L{x+33},{y+111} Q{x+33},{y+142} {x},{y+142} Q{x-33},{y+142} {x-33},{y+111} Z','none',0,'#F6E9CB')
 path(f'M{x-33},{y+49} Q{x},{y+57} {x+33},{y+49}','#D4BB88',1.3)
 rect(x-44,y-14,88,20,c,c,4)
 for dx in [-31,-19,-7,5,17,29]:path(f'M{x+dx},{y-10} v12','#FFFFFF',1)
 for dx,dy in [(-15,78),(15,97),(-11,119)]:bug(x+dx,y+dy,.58)
 S.append('</g>')
rect(0,0,1500,600,'white')
text(17,39,'a',34,bold=True)
panels=[(56,408,'#F5F9FD','1','Culture perturbation'),(500,430,'#F4FAF9','2','Parallel molecular profiling'),(966,480,'#FAF7FC','3','Integrated pathway analysis')]
for x,w,bg,n,title in panels:
 rect(x,64,w,463,bg,'#DCE4E9',16)
 circle(x+29,96,14,navy);text(x+29,102,n,16,'white','middle',True)
 text(x+53,103,title,21,bold=True)
S.append('<g id="BHI_culture">')
text(260,153,'P. gingivalis',25,anchor='middle',bold=True,italic=True)
bug(260,182,1.2)
path('M260,198 V212 M158,212 H362',muted,2)
arrow(158,212,158,238);arrow(362,212,362,238)
tube(158,265,blue);tube(362,265,yellow)
text(158,445,'BHI − Hst5',23,blue,'middle',True)
text(362,445,'BHI + Hst5',23,gold,'middle',True)
text(260,493,'Matched culture conditions',18,muted,'middle')
S.append('</g>')
arrow(469,297,494,297)
S.append('<g id="transcriptomics">')
rect(521,132,388,158,'white','#DAE6E5',10)
text(715,161,'Transcriptomics',22,anchor='middle',bold=True)
# RNA strand and complementary short marks: illustration only.
path('M546,231 C550,192 570,187 575,219 S598,251 603,215 S628,190 636,226',teal,4)
for x,y in [(552,209),(565,203),(581,231),(596,233),(609,204),(623,205)]:path(f'M{x},{y} l7,8','#79BDBB',2.5)
text(664,211,'RNA profiling',21)
text(664,242,'Transcriptional changes',17,muted)
text(715,274,'Hst5-treated versus control',16,muted,'middle')
S.append('</g><g id="proteomics">')
rect(521,327,388,158,'white','#DAE6E5',10)
text(715,356,'Proteomics',22,anchor='middle',bold=True)
path('M547,416 C543,374 579,384 567,415 S599,451 601,417 S620,379 635,413 S611,447 590,429', '#8066AA',4)
for x,y in [(551,402),(567,415),(589,436),(608,396),(633,415)]:circle(x,y,4,'#B3A0CF')
text(664,407,'Protein profiling',21)
text(664,438,'Protein abundance changes',17,muted)
text(715,469,'Hst5-treated versus control',16,muted,'middle')
S.append('</g>')
path('M917,211 H945 V406 H917',muted,2)
arrow(945,299,980,299)
S.append('<g id="T9SS_priority">')
text(1206,162,'Integrate RNA and protein changes',21,anchor='middle',bold=True)
rect(1018,184,171,41,'#E4F2F0','none',20);text(1103,211,'Transcripts',18,teal,'middle')
rect(1223,184,171,41,'#EDE6F5','none',20);text(1308,211,'Proteins',18,'#8066AA','middle')
path('M1103,230 V244 H1308 V230',muted,2)
arrow(1206,244,1206,271)
rect(1001,282,410,187,'white','#9B78AA',13,2)
text(1206,319,'T9SS',35,'#714A87','middle',True)
text(1206,350,'Type IX secretion system',23,navy,'middle')
path('M1033,370 H1379','#E3D8EA',1.5)
text(1206,399,'Most prominently affected system',21,'#714A87','middle',True)
text(1206,437,'Prioritized for downstream validation',18,muted,'middle')
S.append('</g>')
text(751,568,'Experimental design and analytical workflow',17,muted,'middle')
S.append('</svg>')
(P/'Figure4a_Hst5_Pg_T9SS_editable.svg').write_text('\n'.join(S))
