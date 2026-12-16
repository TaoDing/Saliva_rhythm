# Panel 3i: Hst5-associated CFU growth
# Run from the package root: python3 run_panel.py --run 3i
# Source provenance and input mappings: manifest.json.

"""Read-only source extraction and editable, combined five-species CFU plot."""
from pathlib import Path
import csv, json, math, statistics as st, hashlib, html
import openpyxl
P=Path(__file__).resolve().parent;BASE=P.parent
source=BASE/'CFU_counts_raw.xlsx'
raw=openpyxl.load_workbook(source,data_only=True)['\u539f\u59cb']
organized=openpyxl.load_workbook(BASE/'CFU_counts_organized.xlsx',data_only=True)['\u6574\u7406']
species=[('pg','P. gingivalis',16,[2,11,21],4,5,12,11),
 ('pm','P. melaninogenica',16,[2,8,14],83,84,85,86),
 ('fn','F. nucleatum',12,[2,9,16],54,55,56,57),
 ('ra','R. aeria',12,[2,3,4],68,69,70,71),
 ('pa','P. aeruginosa',4,[2,9,16],38,39,40,41)]
rows=[]
for code,name,h,cols,r0p,r0h,rep,reh in species:
 for treat,r0,re in [('PBS',r0p,rep),('Hst5',r0h,reh)]:
  for ri,col in enumerate(cols,1):
   cs=[col] if code=='ra' else list(range(col,col+3))
   zero=[raw.cell(r0,c).value for c in cs];end=[raw.cell(re,c).value for c in cs]
   assert all(isinstance(v,(int,float)) and v>=0 for v in zero+end)
   a,b=st.mean(zero),st.mean(end);assert a>0
   record=dict(strain=code,species=name,treatment=treat,replicate=ri,endpoint_h=h,
    baseline_mean_count=a,endpoint_mean_count=b,fold_change=b/a,
    baseline_source_cells=';'.join(raw.cell(r0,c).coordinate for c in cs),
    endpoint_source_cells=';'.join(raw.cell(re,c).coordinate for c in cs),
    technical_count_n=len(cs),replicate_status='not_confirmed' if code=='ra' else 'biological_per_organized_workbook')
   # Independently verify against the supplied organized workbook (including unrounded PA counts).
   found=[r for r in range(11,41) if organized.cell(r,1).value==code and organized.cell(r,3).value==treat and organized.cell(r,4).value==ri]
   assert len(found)==1
   rr=found[0]
   for val,column in [(a,9),(b,13),(b/a,14)]:assert math.isclose(val,organized.cell(rr,column).value,rel_tol=1e-11)
   rows.append(record)
assert len(rows)==30
summary=[]
for code,name,h,*_ in species:
 for treatment in ['PBS','Hst5']:
  vs=[r['fold_change'] for r in rows if r['strain']==code and r['treatment']==treatment]
  summary.append(dict(strain=code,species=name,treatment=treatment,endpoint_h=h,n=len(vs),mean=st.mean(vs),sd=st.stdev(vs),sem=st.stdev(vs)/math.sqrt(len(vs))))
def write_csv(name,data):
 with (P/name).open('w',newline='',encoding='utf-8-sig') as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
write_csv('replicate_fold_changes.csv',rows);write_csv('mean_sem_summary.csv',summary)
P.joinpath('source_checksums.json').write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in [source,BASE/'CFU_counts_organized.xlsx']},indent=2))

W,H=1200,630; left,right,top,bottom=110,1160,130,462;ymax=4.6
S=['<svg xmlns="http://www.w3.org/2000/svg" width="190mm" height="99.75mm" viewBox="0 0 1200 630">',
 '<title>Effects of Histatin-5 on bacterial growth</title>',
 '<desc>Five bacterial species. Individual recorded replicate ratios and mean plus or minus SEM. PBS blue and Hst5 yellow. Endpoint divided by baseline CFU, species-specific endpoint times. R. aeria replicate identity remains unconfirmed.</desc>']
def txt(x,y,t,size=18,c='#26323C',anchor='start',bold=False,italic=False):
 S.append(f'<text x="{x}" y="{y}" font-family="Arial, Helvetica, sans-serif" font-size="{size}" font-weight="{700 if bold else 400}" font-style="{"italic" if italic else "normal"}" fill="{c}" text-anchor="{anchor}">{html.escape(str(t))}</text>')
def line(x,y,x2,y2,c='#26323C',width=1.5,dash=''):
 S.append(f'<path d="M{x},{y} L{x2},{y2}" fill="none" stroke="{c}" stroke-width="{width}" stroke-dasharray="{dash}"/>')
def circle(x,y,r,fill,stroke='none'):
 S.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="1.1"/>')
def yy(v):return bottom-v/ymax*(bottom-top)
S.append('<rect width="1200" height="630" fill="white"/>')
txt(42,43,'Effects of Histatin-5 on bacterial growth',28,bold=True)
txt(42,74,'CFU change in 1/10 BHIS medium',18,c='#677680')
for k,(lab,col) in enumerate([('PBS','#2874C5'),('Hst5','#EABF00')]):
 x=936+k*123;circle(x,64,6,col,'#A98400' if lab=='Hst5' else col);line(x-13,64,x+13,64,col,2);txt(x+23,70,lab,19)
line(left,bottom,right,bottom);line(left,bottom,left,top)
for t in range(5):
 y=yy(t);line(left-7,y,left,y);txt(left-15,y+6,t,18,anchor='end')
line(left,yy(1),right,yy(1),'#87929A',1.4,'6 5')
txt(right,yy(1)-9,'Baseline = 1',15,c='#697780',anchor='end')
S.append('<g transform="translate(32,300) rotate(-90)">')
txt(0,0,'CFU fold change (endpoint / 0 h)',20,anchor='middle');S.append('</g>')
palette={'PBS':('#2874C5','#2874C5'),'Hst5':('#EABF00','#A98400')}
for i,(code,name,h,*_) in enumerate(species):
 cx=left+105+i*210
 S.append(f'<g id="species_{code}">')
 if i>0:line(cx-105,top+8,cx-105,bottom,'#E5E9ED',1)
 txt(cx,110,name+('†' if code=='ra' else ''),20,bold=True,italic=True,anchor='middle')
 for gi,treatment in enumerate(['PBS','Hst5']):
  x=cx+(-38 if gi==0 else 38);fill,stroke=palette[treatment]
  v=[r for r in rows if r['strain']==code and r['treatment']==treatment]
  r=next(r for r in summary if r['strain']==code and r['treatment']==treatment)
  S.append(f'<g id="{code}_{treatment}">')
  # Fixed, symmetric offsets expose each observation without random jitter or implied between-group pairing.
  for j,rec in enumerate(v):circle(x+[-13,0,13][j],yy(rec['fold_change']),5.7,fill,stroke)
  line(x,yy(r['mean']-r['sem']),x,yy(r['mean']+r['sem']),stroke,2.4)
  for value in [r['mean']-r['sem'],r['mean']+r['sem']]:line(x-8,yy(value),x+8,yy(value),stroke,2.4)
  line(x-20,yy(r['mean']),x+20,yy(r['mean']),stroke,3.4)
  S.append('</g>')
 txt(cx,493,f'{h} h / 0 h',18,anchor='middle')
 S.append('</g>')
txt((left+right)/2,535,'Species-specific endpoint / baseline',19,c='#677680',anchor='middle')
txt(42,581,'Points: recorded replicates (3 per group). Horizontal bars: means. Error bars: SEM.',17,c='#677680')
txt(42,610,'† R. aeria: biological versus technical replicate status requires confirmation; no significance tests shown.',16,c='#677680')
S.append('</svg>')
P.joinpath('Hst5_five_species_CFU_mean_SEM_editable.svg').write_text('\n'.join(S))
print(json.dumps(summary,indent=2))
