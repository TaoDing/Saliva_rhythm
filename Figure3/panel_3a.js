// Panel 3a: Peptidase workflow
// Run from the package root: python3 run_panel.py --run 3a
// Source provenance and input mappings: manifest.json.

// All artwork is native SVG geometry; labels remain editable text.
const fs = require('fs');
const path = require('path');
const sharp = require('sharp');
const out=__dirname;
const ink='#253746', muted='#647585', navy='#174A7E', teal='#167C80', amber='#DAA644';
let s=[];
const esc=t=>String(t).replace(/&/g,'&amp;').replace(/</g,'&lt;');
function g(id,body){s.push(`<g id="${id}">`);body();s.push('</g>');}
function rect(x,y,w,h,fill,stroke='none',r=0,sw=1){s.push(`<rect x="${x}" y="${y}" width="${w}" height="${h}" rx="${r}" fill="${fill}" stroke="${stroke}" stroke-width="${sw}"/>`);}
function line(x,y,x2,y2,c=ink,sw=2){s.push(`<path d="M${x},${y} L${x2},${y2}" fill="none" stroke="${c}" stroke-width="${sw}" stroke-linecap="round"/>`);}
function p(d,fill='none',stroke=ink,sw=2){s.push(`<path d="${d}" fill="${fill}" stroke="${stroke}" stroke-width="${sw}" stroke-linecap="round" stroke-linejoin="round"/>`);}
function circle(x,y,r,fill,stroke='none',sw=1){s.push(`<circle cx="${x}" cy="${y}" r="${r}" fill="${fill}" stroke="${stroke}" stroke-width="${sw}"/>`);}
function ellipse(x,y,rx,ry,fill,stroke=ink,sw=2){s.push(`<ellipse cx="${x}" cy="${y}" rx="${rx}" ry="${ry}" fill="${fill}" stroke="${stroke}" stroke-width="${sw}"/>`);}
function text(x,y,t,size=18,c=ink,bold=false,anchor='middle'){s.push(`<text x="${x}" y="${y}" font-family="Arial, Helvetica, sans-serif" font-size="${size}" font-weight="${bold?700:400}" fill="${c}" text-anchor="${anchor}">${esc(t)}</text>`);}
function arrow(x,y,x2,c='#8493A0'){line(x,y,x2-7,y,c,2.3);p(`M${x2-8},${y-5} L${x2},${y} L${x2-8},${y+5}`,c,c,1);}
function db(x,y,c,name,sub){
 p(`M${x-44},${y-24} L${x-44},${y+26} C${x-44},${y+43} ${x+44},${y+43} ${x+44},${y+26} L${x+44},${y-24}`,'#FFFFFF',c,2.5);
 ellipse(x,y-24,44,13,'#FFFFFF',c,2.5);
 p(`M${x-44},${y-7} C${x-40},${y+8} ${x+40},${y+8} ${x+44},${y-7}`,'none',c,1.6);
 text(x,y+26,name,16,c,true);text(x,y+66,sub,14,muted);
}
function reads(x,y,c){
 for(let i=0;i<5;i++){let xx=x-57+(i%2)*13, yy=y-31+i*14;rect(xx,yy,97-(i%3)*10,7,'#E3EDF4', 'none',3);for(let j=0;j<6;j++)rect(xx+j*13,yy,8,7, j%3===0?amber:c,'none',2);}
}
function bacteria(x,y,c){
 [[-31,-21,-25],[25,-20,28],[-17,22,20],[39,22,-24]].forEach(([dx,dy,rot],i)=>{
 s.push(`<g transform="translate(${x+dx},${y+dy}) rotate(${rot})">`);rect(-24,-10,48,20,'#E8F3F2',c,10,2.2);
 p('M-14,0 C-8,-8 -2,8 4,0 C10,-8 13,5 16,0','none',c,1.4);circle(-15,4,1.5,amber);circle(14,-4,1.5,amber);s.push('</g>');});
}
function profiles(x,y,c){
 line(x-52,y+31,x+53,y+31,c,1.7);line(x-52,y+31,x-52,y-33,c,1.7);
 [27,48,37,59,43].forEach((h,i)=>rect(x-40+i*19,y+30-h,11,h,i%2===0?c:'#9DB9D1','none',1));
}
function diversity(x,y,c){
 const cols=[c,'#7FA3C5',amber,'#B6CBCF'];
 [0,1,2,3,4,5].forEach(i=>{const a=i*Math.PI/3;circle(x+Math.cos(a)*27,y+Math.sin(a)*23,7,cols[i%4]);line(x+Math.cos(a)*18,y+Math.sin(a)*15,x,y,c,1.3);});
 circle(x,y,11,'#FFFFFF',c,2);text(x,y+5,'P',13,c,true);
}
function genes(x,y,c){
 for(let i=0;i<3;i++){let yy=y-28+i*26;line(x-58,yy,x+58,yy,'#AABBC4',1.5);for(let j=0;j<4;j++){let xx=x-52+j*28; p(`M${xx},${yy-7} H${xx+14} L${xx+21},${yy} L${xx+14},${yy+7} H${xx} Z`,(i+j)%3===0?amber:c,'none',0);}}
}
function counts(x,y,c){
 for(let i=0;i<4;i++){rect(x-54,y-26+i*15,13,8,c,'none',2);rect(x-33,y-26+i*15,[74,49,63,36][i],8,i%2? '#80B5B6':c,'none',2);}
}
function frame(y,c,label,n){
 rect(43,y,1094,220,'#FFFFFF','#D8E1E7',14,1.3);rect(43,y,7,220,c,'none',3);
 circle(73,y+25,13,c);text(73,y+30,n,14,'#FFFFFF',true);text(96,y+31,label,21,c,true,'start');
}
s.push('<svg xmlns="http://www.w3.org/2000/svg" width="180mm" height="87mm" viewBox="0 0 1200 580"><title>Figure 3a. Community- and strain-level peptidase analysis</title><desc>Editable vector workflow. Schematic icons do not represent measured data. MEROPS supports community peptidase profiling; eHOMD supplies oral reference genome and annotation resources for strain-level analysis.</desc>');
rect(0,0,1200,580,'#FFFFFF');text(20,37,'a',29,ink,true,'start');
text(63,37,'Community- and strain-level peptidase analysis',26,ink,true,'start');
g('community_workflow',()=>{
 frame(60,navy,'Community-level peptidase profiling','1');
 g('metagenome_input',()=>{reads(166,157,navy);text(166,224,'Salivary',18,ink,true);text(166,247,'metagenomes',18,ink,true);});
 arrow(247,166,290);
 g('merops_database',()=>{db(392,158,navy,'MEROPS','Peptidase reference database');});
 arrow(491,166,543);
 g('peptidase_profiling',()=>{
 rect(566,117,221,99,'#F0F5FA','none',10);
 text(676,146,'Peptidase identification',17,navy,true);text(676,174,'Abundance quantification',16,ink);text(676,199,'Diversity assessment',16,ink);
 });
 arrow(800,166,846);
 g('abundance_output',()=>{profiles(911,162,navy);text(911,227,'Abundance',16,ink,true);text(911,248,'profiles',16,ink);});
 g('diversity_output',()=>{diversity(1058,159,navy);text(1058,227,'Peptidase',16,ink,true);text(1058,248,'diversity',16,ink);});
});
g('strain_workflow',()=>{
 frame(308,teal,'Strain-level peptidase gene annotation','2');
 g('ehomd_database',()=>{db(166,406,teal,'eHOMD','Oral reference database');});
 arrow(247,414,290);
 g('reference_strain_genomes',()=>{bacteria(392,401,teal);text(392,472,'Downloaded reference',17,ink,true);text(392,495,'strain genomes',17,ink,true);});
 arrow(491,414,543);
 g('gene_annotation',()=>{genes(674,398,teal);text(676,471,'Peptidase gene',18,ink,true);text(676,494,'annotation',18,ink,true);});
 arrow(800,414,846);
 g('gene_statistics',()=>{counts(984,405,teal);text(984,471,'Peptidase gene counts',18,ink,true);text(984,494,'and repertoire statistics',16,ink);});
});
// This connector indicates analysis order only, not derivation of isolate genomes from metagenomes.
line(73,281,73,301,'#94A3AF',1.8);p('M68,297 L73,303 L78,297','none','#94A3AF',1.8);
text(1137,559,'Schematic workflow; icons do not represent measured results.',13,muted,false,'end');
s.push('</svg>');
const svg=s.join('\n');fs.writeFileSync(path.join(out,'Figure3a_peptidase_workflow_editable.svg'),svg);
sharp(Buffer.from(svg),{density:240}).flatten({background:'#FFFFFF'}).png().toFile(path.join(out,'Figure3a_peptidase_workflow_preview.png')).then(()=>console.log('Saved editable SVG and PNG preview.'));
