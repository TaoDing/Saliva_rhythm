# Panel 1a: Study-design schematic
# Run from the package root: python3 run_panel.py --run 1a
# Source provenance and input mappings: manifest.json.

"""Colour-rich revision with editable icons and an evidence-labelled interaction model.

Reuse the unchanged sampling panel and vector/PDF primitives from version 1.
Version 1 source and all previous artwork remain unchanged.
"""
from pathlib import Path
BASE = Path(__file__).resolve().parent
source = (BASE/'build_figure1a.py').read_text()
prefix = source[:source.index("heading(2,'Multi-omics discovery'")]
prefix = prefix.replace('W, H = 1440, 1110', 'W, H = 1440, 1450')
prefix = prefix.replace('height="138.75mm"', 'height="181.25mm"')
prefix = prefix.replace('No direct PorU cleavage or substrate competition is asserted.',
                        'The PorU interaction cartoon separates experimental evidence from a proposed substrate-competition model. No atomic structure or direct PorU cleavage is asserted.')
exec(compile(prefix, str(BASE/'build_figure1a.py'), 'exec'))

AZ, AZL = '#3679B4', '#EEF5FC'
VIO, VIOL = '#8261A8', '#F4F0FA'
AMBER, AMBERL = '#B57B24', '#FFF6E7'
GREEN, GREENL = '#358E79', '#ECF7F1'
CORAL, CORALL = '#C96159', '#FDF0ED'
def dash(x,y,x2,y2,c=VIO,sw=2):
    add(f'<path d="M {x} {y} L {x2} {y2}" stroke="{c}" fill="none" stroke-width="{sw}" stroke-dasharray="6 5"/>')
def peptide(x,y,s=1,label=False):
    group('histatin5-peptide-'+str(len(parts)),x,y,s)
    coords=[(0,13),(13,7),(26,14),(39,8),(52,16),(65,11),(78,20),(91,13)]
    path('M '+' L '.join(f'{a} {b}' for a,b in coords),AMBER,2)
    for i,(a,b) in enumerate(coords):
        circle(a,b,6,['#F4C45B','#EDA44B','#DA8251'][i%3],AMBER,1)
        circle(a-1.5,b-1.5,1.5,'#FFF4CE','none')
    end()
def refined(kind,x,y,s=1):
    group('detailed-'+kind+'-'+str(len(parts)),x,y,s)
    if kind=='sequencing':
        rect(29,8,65,69,'#D9E8F7',AZ,2,6); rect(35,15,53,29,'#FFFFFF',AZ,1,3)
        for j,c in enumerate([AZ,GREEN,AMBER,VIO]):
            path(f'M 38 {37-j*4} C 43 {37-j*4} 45 {19+j*2} 49 {31-j*2} C 52 {42-j*2} 55 {27+j*2} 62 {30-j*2} L 83 {30-j*2}',c,1.2)
        rect(38,51,29,17,'#A9C9E4',AZ,1,2); rect(44,56,17,4,'#FFFFFF')
        circle(78,56,3,GREEN,'none'); circle(78,65,2,'#FFFFFF',AZ,1)
        for yy in range(4,74,7):
            a=9+8*math.cos(yy/70*2*math.pi); b=9-8*math.cos(yy/70*2*math.pi)
            line(a,yy,b,yy,AMBER if yy%2 else VIO,1.6)
        path('M 1 3 C 35 25 -17 48 17 73',AZ,2.5)
        path('M 17 3 C -17 25 35 48 1 73',CORAL,2.5)
        for xx in [36,88]: rect(xx,78,7,4,AZ)
    elif kind=='genomics':
        circle(40,35,28,'#FFFFFF',VIO,5)
        for i in range(28):
            a=i*2*math.pi/28; cc=[VIO,AZ,AMBER,GREEN][i//7]
            line(40+22*math.cos(a),35+22*math.sin(a),40+31*math.cos(a),35+31*math.sin(a),cc,2)
        path('M 25 35 C 33 13 43 58 53 34',VIO,2)
        rect(55,44,44,35,'#FFFFFF',VIO,1.5,3)
        for j in range(4):
            for i in range(6): rect(60+i*5.5,50+j*6,4,4,[VIOL,'#D5C5E5','#AA8BC7',VIO][(i+j*2)%4])
        rect(2,69,40,8,'#DDD0EC','none',1,2)
        for i,c in enumerate([VIO,AZ,GREEN,AMBER]): rect(5+i*9,71,6,4,c)
    elif kind=='metabolomics':
        rect(0,12,27,60,'#F5E3C0',AMBER,1.5,3)
        rect(5,19,17,14,'#FFFFFF',AMBER,1); circle(13,43,5,'#FFFFFF',AMBER,1)
        path('M 27 33 L 36 33 L 36 55 L 43 55',AMBER,2)
        rect(43,6,51,69,'#FFFDF7',AMBER,1.5,4)
        rect(49,12,39,27,'#FAF1DA',AMBER,1)
        for xx,hh in [(53,8),(59,15),(65,11),(71,21),(77,9),(83,15)]: line(xx,35,xx,35-hh,AMBER,1.7)
        circle(62,53,8,'#ECD3A0',AMBER,1); circle(79,53,8,'#ECD3A0',AMBER,1)
        rect(53,66,31,3,AMBER)
        for xx in [6,17]: rect(xx,4,5,7,'#DBB55F',AMBER,1,1)
        line(47,82,99,82,MUTED,1)
        for xx,hh in [(52,5),(57,12),(64,6),(72,17),(78,9),(85,5),(92,10)]: line(xx,81,xx,81-hh,AMBER,1.3)
    elif kind=='culture-gel':
        ellipse(33,44,31,17,'#DAF0E5',GREEN,2)
        path('M 2 44 L 2 53 C 2 75 64 75 64 53 L 64 44',GREEN,2)
        ellipse(33,43,27,13,'#EAF8EF',GREEN,1)
        for a,b in [(15,39),(24,48),(38,35),(48,44),(37,51),(21,35)]:
            circle(a,b,3,'#8AC4A8',GREEN,1); circle(a-.7,b-.6,.7,'#FFFFFF','none')
        rect(71,11,38,58,'#EDF5F3',GREEN,1.6,3)
        for i in range(4):
            rect(76+i*8,17,4,5,GREEN)
            for j in range(4 if i==0 else 2): rect(76+i*8,29+j*(8+i),4,2,'#69A891')
        path('M 5 5 L 27 16 L 24 22 L 2 11 Z',LINE,1,'#FFFFFF')
        path('M 27 16 L 40 23 L 38 27 L 24 22 Z',GREEN,1,'#9DD8BE')
        path('M 39 31 C 34 38 45 38 39 31',GREEN,1,'#9DD8BE')
    elif kind=='bacterium':
        rect(4,14,83,49,'#D8EAF5',AZ,2.2,24)
        rect(10,20,71,37,'#EFF7FB','#8FBAD9',1.2,18)
        path('M 24 37 C 29 18 34 57 42 36 C 47 16 51 56 60 34 C 66 20 72 43 67 45',VIO,2)
        for a,b in [(18,28),(25,46),(44,27),(57,48),(72,29),(74,47)]: circle(a,b,1.7,AMBER,'none')
        for xx in [18,32,48,65,76]: line(xx,13,xx-2,7,AZ,1.5)
        # P. gingivalis is not shown with a flagellum; retain a capsule-like outline.
        rect(3,71,39,16,AZL,'none',1,3); text(22,83,'WT',12,AZ,'bold','middle')
        rect(54,71,52,16,VIOL,'none',1,3); text(80,83,'ΔporU',12,VIO,'bold','middle')
    elif kind=='host':
        path('M 36 9 C 49 0 59 6 63 17 C 76 16 83 25 77 38 C 91 47 79 65 67 63 C 63 81 45 82 35 70 C 21 77 8 67 12 52 C -1 39 6 25 18 24 C 16 12 26 5 36 9 Z',CORAL,1.8,'#F8DCD8')
        path('M 33 27 C 41 16 56 24 53 33 C 45 43 57 48 44 55 C 26 55 24 38 33 27 Z',VIO,1.4,'#C8B0DA')
        for a,b in [(24,30),(61,33),(64,51),(30,61),(18,48)]: ellipse(a,b,4,2,'#EDA39C',CORAL,1)
        for a,b in [(4,4),(79,9),(91,47)]:
            rect(a,b,15,6,'#B8D9D2',GREEN,1,3)
        rect(92,17,13,58,'#FFFFFF',CORAL,1.3,2)
        for j,c in enumerate([CORAL,'#E6A7A1','#F2D3CF']): circle(98,28+j*17,4,c,'none')
    elif kind=='poru':
        path('M 10 37 C -1 19 17 3 31 10 C 36 -3 57 0 63 15 C 82 6 99 26 89 40 C 102 53 90 76 72 72 C 62 87 40 80 34 70 C 12 78 0 55 10 37 Z',VIO,2,'#D7C4E7')
        path('M 20 32 C 13 17 30 15 36 29 C 41 42 47 13 58 21 C 69 28 63 52 75 51 C 88 45 88 65 70 62 C 53 58 61 75 45 64 C 31 55 42 42 28 47 C 13 54 14 38 20 32',VIO,2.5)
        path('M 27 23 C 31 18 35 19 40 27 M 48 51 C 50 59 54 62 61 64','#F9F4FC',3)
        for a,b in [(18,57),(66,18),(81,34)]: circle(a,b,3,'#B99CD2','none')
    end()

heading(2,'Multi-omics discovery',387)
group('multiomics-discovery-colour')
for cx in [270,737,1200]: arrow(710,356,cx,403,LINE,1.8)
for x,title,k,cc,bg,l1,l2 in [
    (32,'Community & bacterial load','sequencing',AZ,AZL,'16S rRNA gene sequencing','qPCR quantification'),
    (503,'Microbial functional potential','genomics',VIO,VIOL,'Shotgun metagenomics','eHOMD / MEROPS annotation'),
    (974,'Salivary metabolic landscape','metabolomics',AMBER,AMBERL,'Untargeted metabolomics','Histatin 5 and peptide patterns')]:
    rect(x,407,435,140,bg,'none',1,8); rect(x+15,422,5,22,cc,'none',1,2)
    text(x+29,440,title,21,cc,'bold'); refined(k,x+22,457,.83)
    text(x+123,482,l1,20,INK); text(x+123,514,l2,20,MUTED)
for cx in [250,720,1190]: line(cx,552,cx,569,LINE,2)
line(250,569,1190,569,LINE,2); arrow(720,569,720,582,TEAL,2)
rect(33,588,830,65,AZL,'none',1,6); rect(877,588,531,65,AMBERL,'none',1,6)
text(55,610,'DAILY METABOLIC SHIFT',16,AZ,'bold')
text(55,639,'Day: carbohydrate use',21,INK); arrow(307,631,354,631,AZ,2)
text(377,639,'Night: peptide / amino acid use',21,INK)
peptide(904,613,.8); text(1000,610,'HOST PEPTIDE CANDIDATE',16,AMBER,'bold')
text(1000,639,'Histatin 5 (Hst5)',24,INK,'bold')
arrow(1110,655,1110,677,AMBER,2)
end()

heading(3,'Experimental validation of the Histatin 5–PorU axis',706)
group('wet-lab-validation-colour')
for x,cc,bg,title in [(33,GREEN,GREENL,'Nutrient use & peptide processing'),(500,AZ,AZL,'PorU-dependent mechanism'),(967,CORAL,CORALL,'Virulence & host response')]:
    rect(x,725,440,245,'#FFFFFF',LINE,1.5,7); rect(x+1,726,438,43,bg,'none',1,6)
    text(x+21,755,title,21,cc,'bold')
refined('culture-gel',57,783,.85)
text(185,814,'Oral isolates',22,GREEN,'bold'); text(185,844,'± Hst5',21,MUTED)
text(55,890,'His / Arg / Lys utilization',21,INK)
text(55,920,'Hst5 cleavage · Tricine–SDS–PAGE',20,MUTED)
text(55,949,'Growth support · CFU',20,MUTED)
refined('bacterium',521,780,.88)
text(638,814,'P. gingivalis',22,AZ,'bold',italic=True)
text(638,844,'WT vs ΔporU, ± Hst5',21,MUTED)
text(522,890,'PorU–Hst5 binding · SPR',21,INK)
text(522,920,'RNA-seq (± Hst5) · T9SS response',20,MUTED)
text(522,949,'Deletion tests · cleavage & growth',20,MUTED)
refined('host',989,786,.9)
text(1115,814,'Bacterial assays',21,CORAL,'bold'); text(1115,844,'THP-1 cell model',21,MUTED)
text(989,890,'Biofilm · crystal violet',21,INK)
text(989,920,'Protease activity · RgpA secretion',20,MUTED)
text(989,949,'Inflammatory response · IL1B / TNFA',20,MUTED)
end()

group('poru-histatin5-interaction-model')
rect(33,991,1375,303,'#FBFAFD','#D9CDE5',1.5,9)
text(55,1023,'PorU–Histatin 5 interaction model',24,VIO,'bold')
line(508,1016,540,1016,VIO,2); text(550,1022,'Experimental evidence',17,MUTED)
dash(809,1016,841,1016); text(851,1022,'Proposed model',17,MUTED)
text(1387,1022,'Schematic, not a molecular structure',15,MUTED,anchor='end')
line(970,1043,970,1276,'#D9CDE5',1.3)

# Direct binding is supported by SPR. This drawing does not assign a binding pocket.
text(86,1067,'Histatin 5',21,AMBER,'bold'); peptide(90,1091,1.2)
arrow(221,1110,274,1110,VIO,2); arrow(274,1122,221,1122,VIO,2)
text(248,1160,'SPR binding',17,VIO,anchor='middle')
refined('poru',292,1070,1.03); text(341,1182,'PorU',22,VIO,'bold','middle')
line(402,1120,435,1120,VIO,2); line(435,1080,435,1221,VIO,2)
arrow(435,1080,474,1080,GREEN,2); arrow(435,1221,474,1221,CORAL,2)
rect(486,1049,462,99,GREENL,'none',1,7)
peptide(505,1064,.45); peptide(564,1067,.3)
text(631,1078,'PorU-dependent effects',18,GREEN,'bold')
text(505,1110,'Hst5 processing & growth support ↑',21,INK)
text(505,1134,'Loss of these responses in ΔporU',17,MUTED)
rect(486,1162,462,98,CORALL,'none',1,7)
text(505,1188,'Virulence-associated responses ↓',21,CORAL,'bold')
text(505,1215,'Biofilm · protease activity · inflammation',19,INK)
text(505,1240,'PorU dependence tested for selected responses',17,MUTED)
text(55,1278,'Binding is demonstrated; direct cleavage of Hst5 by PorU is not established.',18,MUTED)

# Competition remains hypothetical: dashed connections and explicit uncertainty.
text(994,1065,'Proposed substrate competition',21,VIO,'bold')
peptide(1009,1090,.7); text(1040,1135,'Hst5',17,AMBER,anchor='middle')
rect(1200,1092,54,24,'#CCE1EF',AZ,1.5,7); rect(1254,1095,18,18,AZL,AZ,1.5,3)
text(1237,1135,'T9SS cargo',17,AZ,anchor='middle')
dash(1074,1118,1123,1161); dash(1220,1142,1173,1163)
refined('poru',1114,1143,.7); text(1149,1220,'PorU',18,VIO,'bold','middle')
text(994,1251,'Altered cargo processing?',20,VIO,'bold')
text(994,1277,'Competition / shared binding site untested',17,MUTED)
end()

arrow(720,1296,720,1316,TEAL,2)
group('main-conclusions-colour')
rect(33,1323,374,91,VIOL,'none',1,7)
rect(421,1323,421,91,GREENL,'none',1,7)
rect(856,1323,552,91,CORALL,'none',1,7)
text(55,1350,'MAIN FINDING',16,VIO,'bold'); text(55,1388,'Histatin 5–PorU axis',25,VIO,'bold')
text(443,1360,'Growth support ↑',25,GREEN,'bold'); text(443,1392,'Nutrient utilization',20,MUTED)
text(878,1360,'Virulence-associated phenotypes ↓',24,CORAL,'bold')
text(878,1392,'Biofilm · protease activity · inflammatory response',18,MUTED)
end()
text(1405,1440,'Schematic timeline; Night = post-sleep sampling, not nocturnal collection.',16,MUTED,anchor='end')
add('</svg>')

export = source[source.index("svg_path=OUT/"):]
export = export.replace('Figure1a_study_overview_editable', 'Figure1a_study_overview_v2_editable')
export = export.replace("pdf.setLineWidth(float(a.get('stroke-width',1)));", "pdf.setDash([float(v) for v in a.get('stroke-dasharray','').split()] or []); pdf.setLineWidth(float(a.get('stroke-width',1)));")
exec(compile(export, str(BASE/'build_figure1a.py'), 'exec'))
