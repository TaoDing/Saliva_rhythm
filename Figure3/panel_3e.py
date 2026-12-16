# Panel 3e: Hst5 structure and sequence
# Run from the package root: python3 run_panel.py --run 3e
# Source provenance and input mappings: manifest.json.

"""Construct a chemically validated 2D Histatin-5 graph and editable sequence panel."""
from pathlib import Path
import sys, re, json, xml.etree.ElementTree as ET
from rdkit import Chem, rdBase
from rdkit.Chem import rdDepictor, rdCoordGen, rdMolDescriptors, Descriptors
from rdkit.Chem.Draw import rdMolDraw2D

P=Path(__file__).resolve().parent
SEQ='DSHAKRHHGYKRKFHEKHHSHRGY'
m=Chem.MolFromSequence(SEQ, sanitize=True, flavor=0)
assert Chem.MolToSequence(m)==SEQ
assert rdMolDescriptors.CalcMolFormula(m)=='C133H195N51O33'
assert len(Chem.FindMolChiralCenters(m,includeUnassigned=True))==22
assert all(s=='S' for _,s in Chem.FindMolChiralCenters(m,includeUnassigned=True))
rdCoordGen.AddCoords(m)
drawer=rdMolDraw2D.MolDraw2DSVG(1920,410,-1,-1,True)
opts=drawer.drawOptions();opts.padding=.045;opts.bondLineWidth=1.6;opts.minFontSize=13;opts.maxFontSize=19
opts.addStereoAnnotation=False;opts.clearBackground=False
rdMolDraw2D.PrepareAndDrawMolecule(drawer,m)
drawer.FinishDrawing()
molsvg=drawer.GetDrawingText()
root=ET.fromstring(molsvg)
ET.register_namespace('','http://www.w3.org/2000/svg')
body='\n'.join(ET.tostring(ch,encoding='unicode') for ch in root if ch.tag.split('}')[-1] not in ['rect'])
s=['<svg xmlns="http://www.w3.org/2000/svg" width="240mm" height="103.2mm" viewBox="0 0 2000 860">',
   '<title>Human Histatin-5: molecular structure and amino-acid sequence</title>',
   '<desc>Complete two-dimensional covalent structure of the unmodified all-L peptide with free amino and carboxyl termini. Not an experimentally determined or predicted three-dimensional conformation.</desc>']
def text(x,y,t,size=25,c='#263845',bold=False,anchor='start',font='Arial, Helvetica, sans-serif'):
 s.append(f'<text x="{x}" y="{y}" font-family="{font}" font-size="{size}" font-weight="{700 if bold else 400}" text-anchor="{anchor}" fill="{c}">{t}</text>')
def rect(x,y,w,h,fill,stroke='none',r=0):
 s.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{fill}" stroke="{stroke}"/>')
rect(0,0,2000,860,'#FFFFFF')
text(60,62,'Histatin-5 (Hst-5)',43,bold=True)
text(1940,59,'Human salivary peptide  |  24 amino acids',25,c='#647585',anchor='end')
text(60,106,'2D molecular structure',26,c='#174A7E',bold=True)
text(1940,105,'Free N- and C-termini · All-L amino acids (except achiral Gly)',22,c='#647585',anchor='end')
s.append('<g id="complete_chemical_structure" transform="translate(40,122)">')
s.append(body);s.append('</g>')
s.append('<g id="sequence_and_annotations" transform="translate(0,-300)">')
s.append('<path d="M60,846 H1940" fill="none" stroke="#D8E1E7" stroke-width="2"/>')
text(60,887,'Amino-acid sequence',27,c='#174A7E',bold=True)
text(1940,887,'N → C',24,c='#647585',bold=True,anchor='end')
names={'D':'Asp','S':'Ser','H':'His','A':'Ala','K':'Lys','R':'Arg','G':'Gly','Y':'Tyr','F':'Phe','E':'Glu'}
s.append('<g id="numbered_sequence">')
for i,aa in enumerate(SEQ):
 x=78+i*78
 s.append(f'<g id="residue_{i+1}_{names[aa]}">')
 text(x+25,924,str(i+1),18,c='#778792',anchor='middle')
 rect(x,939,51,55,'#FFF0CE' if aa=='H' else '#EEF3F7','none',8)
 text(x+25,978,aa,35,c='#9D6600' if aa=='H' else '#174A7E',bold=True,anchor='middle')
 text(x+25,1021,names[aa],19,c='#647585',anchor='middle')
 s.append('</g>')
s.append('</g>')
text(60,1076,SEQ,29,c='#263845',bold=True,font='Courier New, monospace')
rect(1505,1053,24,24,'#FFF0CE',r=4)
text(1540,1074,'H: histidine (7 residues)',23,c='#647585')
text(60,1130,'Molecular formula: C₁₃₃H₁₉₅N₅₁O₃₃   |   Average molecular mass: 3036.3 Da',23,c='#647585')
text(1940,1130,'2D connectivity; not a 3D conformation',22,c='#647585',anchor='end')
s.append('</g></svg>')
(P/'Histatin5_structure_and_sequence_editable.svg').write_text('\n'.join(s))
Chem.MolToMolFile(m,str(P/'Histatin5_2D.mol'))
(P/'Histatin5.fasta').write_text('>Human_Histatin-5_unmodified_free_termini\n'+SEQ+'\n')
(P/'validation.json').write_text(json.dumps({'sequence':SEQ,'length':len(SEQ),'histidine_positions':[i+1 for i,a in enumerate(SEQ) if a=='H'],'formula':rdMolDescriptors.CalcMolFormula(m),'average_mass_Da':Descriptors.MolWt(m),'heavy_atoms':m.GetNumAtoms(),'bonds':m.GetNumBonds(),'chiral_centres':Chem.FindMolChiralCenters(m,includeUnassigned=True),'RDKit_version':rdBase.rdkitVersion},indent=2))
print('Validated and saved: SVG, MOL, FASTA, validation.json')
