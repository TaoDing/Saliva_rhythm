# Panel 3j: Biofilm OD595
# Run from the package root: python3 run_panel.py --run 3j
# Source provenance and input mappings: manifest.json.

"""Recalculate per-run four-well means and plot all five species in editable SVG."""
from pathlib import Path
import csv,json,re,math,statistics as st,hashlib,html
import openpyxl
P=Path(__file__).resolve().parent;BASE=P.parent
species=[('pg','P. gingivalis',5,6,'col7_pg','col8_pg_hst5'),
 ('pm','P. melaninogenica',3,4,'col1_pm','col2_pm_hst5'),
 ('fn','F. nucleatum',7,8,'col11_Fn','col10_Fn_hst5'),
 ('ra','R. aeria',9,10,'col11_Ra','col10_Ra_hst5'),
 ('pa','P. aeruginosa',11,12,'col4_pa','col5_pa_hst5')]
script=(BASE/'main.r').read_text()
old={name:[float(v.strip()) for v in vs.split(',')] for name,vs in re.findall(r'(?m)^(col\d+\w*)\s*<-\s*c\(([^)]+)\)',script)}
rows=[];wells=[];checks=[]
for run in range(1,5):
 path=BASE/f'Result{run}.xlsx';w=openpyxl.load_workbook(path,data_only=True)
 s=w['\u5438\u6536\u7ed3\u679c'];rs=w['\u539f\u59cb\u6570\u636e 595 nm'];assert '595' in s['A5'].value
 lookup={str(rs.cell(r,1).value).replace(' ',''):rs.cell(r,3).value for r in range(6,102) if rs.cell(r,1).value}
 for code,name,cp,ch,vp,vh in species:
  for treatment,col,var in [('PBS',cp,vp),('Hst5',ch,vh)]:
   vs=[];cells=[]
   for row in range(9,13):
    cell=s.cell(row,col);value=cell.value;well=f'{s.cell(row,1).value}{s.cell(7,col).value}'
    assert isinstance(value,(int,float)) and value>=0
    assert math.isclose(value,lookup[well],abs_tol=1e-12)
    vs.append(value);cells.append(cell.coordinate)
    wells.append(dict(source_file=path.name,run=run,species=name,strain=code,treatment=treatment,well=well,source_cell=cell.coordinate,OD595=value))
   avg=st.mean(vs);cached=s.cell(16,col).value;r_old=old[var][run-1]
   assert abs(avg-cached)<=.000500001 and abs(avg-r_old)<=.000500001
   rows.append(dict(source_file=path.name,run=run,recorded_datetime=s['A2'].value,strain=code,species=name,treatment=treatment,n_wells=4,OD595=avg,source_cells=';'.join(cells),original_summary=cached,old_script_value=r_old))
 checks.append(dict(file=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
assert len(rows)==40 and len(wells)==160
summary=[]
for code,name,*_ in species:
 for treatment in ['PBS','Hst5']:
  v=[r['OD595'] for r in rows if r['strain']==code and r['treatment']==treatment]
  summary.append(dict(strain=code,species=name,treatment=treatment,n_runs=len(v),wells_per_run=4,mean=st.mean(v),sd=st.stdev(v),sem=st.stdev(v)/math.sqrt(len(v))))
def csvsave(name,data):
 with (P/name).open('w',newline='',encoding='utf-8-sig') as f:
  out=csv.DictWriter(f,fieldnames=list(data[0]));out.writeheader();out.writerows(data)
csvsave('run_level_OD595.csv',rows);csvsave('well_level_OD595.csv',wells);csvsave('mean_SEM_summary.csv',summary)
(P/'source_checksums.json').write_text(json.dumps(checks,indent=2))
S=['<svg xmlns="http://www.w3.org/2000/svg" width="190mm" height="95mm" viewBox="0 0 1200 600">',
 '<title>Effects of Histatin-5 on biofilm formation</title>',
 '<desc>OD595 values for five bacterial species, PBS and Hst5. Each point is a mean of four wells in one source file. Four runs per group. Means and SEM across run means. No additional blank correction or significance testing.</desc>',
 '<rect width="1200" height="600" fill="white"/>']
def text(x,y,t,size=18,c='#26323C',anchor='start',bold=False,italic=False):
 S.append(f'<text x="{x}" y="{y}" font-family="Arial, Helvetica, sans-serif" font-size="{size}" font-weight="{700 if bold else 400}" font-style="{"italic" if italic else "normal"}" text-anchor="{anchor}" fill="{c}">{html.escape(str(t))}</text>')
def line(x,y,x2,y2,c='#26323C',sw=1.5):
 S.append(f'<path d="M{x},{y} L{x2},{y2}" fill="none" stroke="{c}" stroke-width="{sw}"/>')
def dot(x,y,r,fill,stroke):
 S.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="1.1"/>')
left,right,top,bottom=110,1160,135,462;ymax=4
def yy(v):return bottom-v/ymax*(bottom-top)
text(42,43,'Effects of Histatin-5 on biofilm formation',28,bold=True)
text(42,74,'Four experimental runs; four wells averaged per run',18,c='#677680')
palette={'PBS':('#2874C5','#2874C5'),'Hst5':('#EABF00','#A98400')}
for k,(label,(fill,stroke)) in enumerate(palette.items()):
 x=936+k*123;line(x-13,64,x+13,64,stroke,2);dot(x,64,6,fill,stroke);text(x+23,70,label,19)
line(left,bottom,right,bottom);line(left,bottom,left,top)
for i in range(9):
 t=i*.5;y=yy(t);line(left-7,y,left,y);text(left-15,y+6,f'{t:g}',18,anchor='end')
S.append('<g transform="translate(35,299) rotate(-90)">')
text(0,0,'Absorbance (OD595)',21,anchor='middle');S.append('</g>')
for i,(code,name,*_) in enumerate(species):
 cx=left+105+i*210
 S.append(f'<g id="species_{code}">')
 text(cx,110,name,20,anchor='middle',bold=True,italic=True)
 if i:line(cx-105,top+8,cx-105,bottom,'#E5E9ED',1)
 for j,(tr,(fill,stroke)) in enumerate(palette.items()):
  x=cx+(-38 if j==0 else 38)
  r=next(r for r in summary if r['strain']==code and r['treatment']==tr)
  vals=[r['OD595'] for r in rows if r['strain']==code and r['treatment']==tr]
  S.append(f'<g id="{code}_{tr}">')
  for k,v in enumerate(vals):dot(x+[-15,-5,5,15][k],yy(v),5.7,fill,stroke)
  line(x,yy(r['mean']-r['sem']),x,yy(r['mean']+r['sem']),stroke,2.4)
  for v in [r['mean']-r['sem'],r['mean']+r['sem']]:line(x-8,yy(v),x+8,yy(v),stroke,2.4)
  line(x-20,yy(r['mean']),x+20,yy(r['mean']),stroke,3.4)
  S.append('</g>')
 text(cx,494,'n = 4 runs',17,c='#677680',anchor='middle')
 S.append('</g>')
text(42,550,'Points: per-run four-well means. Horizontal bars: means. Error bars: SEM across four runs.',17,c='#677680')
text(42,581,'Recorded OD595 values; no additional blank subtraction or significance tests applied.',16,c='#677680')
S.append('</svg>')
(P/'Hst5_five_species_biofilm_mean_SEM_editable.svg').write_text('\n'.join(S))
print(json.dumps(summary,indent=2))
