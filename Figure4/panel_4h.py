# Panel 4h: PorU-Hst5 structural model
# Run from the package root: python3 run_panel.py --run 4h
# Source provenance and input mappings: manifest.json.

"""Editable vector labels/charts; molecular renderings embedded at high resolution."""
from pathlib import Path
import json, math
from base64 import b64encode
from html import escape
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor

r=Path(__file__).resolve().parent;fig=r/'figure'
summary=json.loads((r/'rigid/summary.json').read_text())
rows=json.loads((r/'rigid/pose_audit.json').read_text())
pose=json.loads((fig/'displayed_pose.json').read_text())
pairs=json.loads((fig/'nearest_atom_pairs.json').read_text())
out=r/'output/pdf';out.mkdir(parents=True,exist_ok=True)
W,H=960,438
c=canvas.Canvas(str(out/'Hst5_PorU_catalytic_region.pdf'),pagesize=(W,H))
c.setTitle('Hst5-PorU catalytic-region docking: model and sensitivity audit')
svg=[f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',f'<rect width="{W}" height="{H}" fill="white"/>']
ink='#263D50';gray='#6E7781';blue='#2673A8';red='#CF4A4F';purple='#9C7DBA';gold='#EDA321'
def text(x,y,t,size=10,color=ink,bold=False,anchor='start'):
 c.setFillColor(HexColor(color));c.setFont('Helvetica-Bold' if bold else 'Helvetica',size)
 {'start':c.drawString,'middle':c.drawCentredString,'end':c.drawRightString}[anchor](x,H-y,t)
 svg.append(f'<text x="{x}" y="{y}" fill="{color}" font-family="Arial, Helvetica, sans-serif" font-size="{size}" font-weight="{"bold" if bold else "normal"}" text-anchor="{anchor}">{escape(t)}</text>')
def line(x1,y1,x2,y2,color=gray,width=.7,dash=False):
 c.setStrokeColor(HexColor(color));c.setLineWidth(width);c.setDash([3,3] if dash else [])
 c.line(x1,H-y1,x2,H-y2);c.setDash([])
 svg.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="{width}"'+(' stroke-dasharray="3,3"' if dash else '')+'/>')
def circle(x,y,radius,color):
 c.setFillColor(HexColor(color));c.circle(x,H-y,radius,stroke=0,fill=1)
 svg.append(f'<circle cx="{x}" cy="{y}" r="{radius}" fill="{color}"/>')
def img(filename,x,y,w,h):
 c.drawImage(str(fig/filename),x,H-y-h,w,h,mask='auto')
 data=b64encode((fig/filename).read_bytes()).decode()
 svg.append(f'<image x="{x}" y="{y}" width="{w}" height="{h}" xlink:href="data:image/png;base64,{data}"/>')

text(18,23,'a',14,bold=True);text(37,23,'Predicted complex',12,bold=True)
text(325,23,'b',14,bold=True);text(344,23,'Catalytic-region view',12,bold=True)
text(640,23,'c',14,bold=True);text(659,23,'Sensitivity to starting conditions',12,bold=True)
img('overview.png',6,39,307,273)
img('site_detail.png',317,39,307,273)
text(20,330,'PorU catalytic domain: residues 405-789',9)
text(20,346,'Displayed pose: '+pose['run'].replace('_',' / ')+f'; score rank {pose["original_score_rank"]}',8.5,gray)
for i,(key,color) in enumerate([('His657_NE2',blue),('Cys690_SG',red)]):
 p=pairs[key]
 atom='His657 NE2' if i==0 else 'Cys690 SG'
 text(329,330+16*i,f'{atom} to Hst5 {p["ligand_resname"].title()}{p["ligand_residue"]} {p["ligand_atom"]}: {p["distance_A"]:.2f} Å',8.5,color)

names=list(summary['per_run'])
best={n:next((row for row in rows if row['run']==n and row['strict_overlap_pass']),None) for n in names}
maxd=max([v for row in best.values() if row for v in row['dyad_residue_distance_A'].values()]+[10])
xmax=max(15,math.ceil((maxd+2)/10)*10)
left,right,top,bottom=739,937,78,290
xp=lambda x:left+(right-left)*x/xmax
for tick in range(0,xmax+1,5 if xmax<=30 else 10):
 x=xp(tick);line(x,top-3,x,bottom,'#E4E7EB',.5);text(x,bottom+17,str(tick),8,gray,anchor='middle')
line(left,bottom,right,bottom,gray,.7)
line(xp(4.5),top-5,xp(4.5),bottom,gray,.8,True)
text(xp(4.5),top-14,'4.5 Å',8,gray,anchor='middle')
for i,name in enumerate(names):
 y=91+34*i
 label=name.replace('helix','Helix').replace('extended','Extended').replace('_seed',' / ')
 text(left-10,y+3,label,9,ink,anchor='end')
 row=best[name]
 if row is None:
  text(left+6,y+3,'No pose passed screening',8,gray)
 else:
  for offset,key,color in [(-3,'657',blue),(3,'690',red)]:
   circle(xp(row['dyad_residue_distance_A'][key]),y+offset,3.4,color)
text((left+right)/2,bottom+34,'Minimum Hst5-residue distance (Å)',9,ink,anchor='middle')
text(651,344,'Highest-scoring geometry-passing pose per run.',8,gray)
circle(667,361,3.3,blue);text(676,364,'His657',8.5)
circle(761,361,3.3,red);text(770,364,'Cys690',8.5)
for x,col,t in [(20,'#C9CFD6','Other PorU regions'),(167,purple,'Catalytic domain'),(299,gold,'Hst5')]:
 circle(x+4,369,4,col);text(x+14,372,t,8.5)
line(18,387,940,387,'#DADEE4',.6)
text(18,402,'Site-biased docking on an AlphaFold receptor; an exploratory model, not evidence of binding or catalytic inhibition.',8.5,gray)
text(18,419,'Geometry screen permits vdW overlap up to 0.8 Å. The displayed pose does not pass a tighter 0.6 Å overlap cutoff.',8,gray)
c.showPage();c.save()
svg.append('</svg>');(fig/'Hst5_PorU_catalytic_region.svg').write_text('\n'.join(svg))
print(str(out/'Hst5_PorU_catalytic_region.pdf'))
