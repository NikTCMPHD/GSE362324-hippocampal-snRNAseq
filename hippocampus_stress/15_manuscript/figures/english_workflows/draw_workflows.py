# -*- coding: utf-8 -*-
"""English text-only figure panels. All dimensions in millimetres.
Run with Python + Matplotlib. Optional argument: path to a folder of Arial TTFs.
"""
from pathlib import Path
import os, sys, csv, itertools, collections
out=Path(__file__).resolve().parent
os.environ.setdefault('MPLCONFIGDIR',str(out.parent/'.mplconfig'))
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,Polygon
from matplotlib.font_manager import FontProperties
from matplotlib.backends.backend_pdf import PdfPages
from xml.etree import ElementTree as ET
mpl.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none','font.family':'Arial',
                     'font.size':7.5,'axes.linewidth':.75,'savefig.facecolor':'white'})
fontdir=Path(sys.argv[1]) if len(sys.argv)>1 else Path('C:/Windows/Fonts')
ft={k:FontProperties(fname=str(fontdir/v)) for k,v in {'body':'arial.ttf','tag':'ariblk.ttf','gene':'ariali.ttf','head':'arialbd.ttf'}.items()}
W=174
slate='#4C647A'; teal='#18756E'; ochre='#AB5429'; violet='#6E669C'
blue='#EAF1F7'; green='#E5F3F0'; amber='#F9EDE5'; lilac='#EFEDF6'; grey='#F2F5F7'
wire='#536574'; hair='#ABBAC6'
class Panel:
 def __init__(self,fig,x0,y0,h):
  self.x0=x0;self.y0=y0;self.h=h;self.fig=fig;self.txt=[]
  self.ax=fig.add_axes([x0/fw,1-(y0+h)/fh,W/fw,h/fh])
  self.ax.set_xlim(0,W);self.ax.set_ylim(h,0);self.ax.axis('off')
 def label(self,x,y,t,size=7.5,k='body',ha='center',limit=None):
  a=self.ax.text(x,y,t,fontproperties=ft[k],fontsize=size,ha=ha,va='center',color='black',zorder=5)
  self.txt.append((a,limit))
 def line(self,coords,c=wire,lw=.75):
  self.ax.plot(*zip(*coords),color=c,linewidth=lw,solid_capstyle='butt',solid_joinstyle='miter',zorder=2)
 def rect(self,x,y,w,h,c):
  self.ax.add_patch(Rectangle((x,y),w,h,facecolor=c,edgecolor='none',zorder=1))
 def box(self,x,y,w,h,lines,bg=grey,bar=slate,dy=3.75):
  self.rect(x,y,w,h,bg);self.rect(x,y,.82,h,bar)
  for j,l in enumerate(lines):
   if isinstance(l,tuple):l,kind=l
   else:kind='body'
   self.label(x+w/2+.38,y+h/2+(j-(len(lines)-1)/2)*dy,l,k=kind,limit=w-1.7)
 def arrow(self,x,y,end):
  self.line([(x,y),(end-1.15,y)])
  self.ax.add_patch(Polygon([(end,y),(end-1.8,y-.9),(end-1.8,y+.9)],closed=True,facecolor=wire,edgecolor='none',zorder=3))
 def check(self):
  self.fig.canvas.draw();rn=self.fig.canvas.get_renderer()
  boxes=[]
  for t,w in self.txt:
   b=t.get_window_extent(rn);mm=b.width*25.4/self.fig.dpi
   if w and mm>w+.02:print('WIDE',t.get_text(),round(mm,2),w)
   if not self.ax.bbox.contains(b.x0,b.y0) or not self.ax.bbox.contains(b.x1,b.y1):print('OUTSIDE',t.get_text())
   for bb,txt in boxes:
    if bb.overlaps(b):print('COLLISION',t.get_text(),txt)
   boxes.append((b,t.get_text()))
def p1(p):
 p.label(.6,3.2,'a',12,'tag','left')
 p.box(7,1.4,34,8.1,['Control (n = 3 mice)'],blue,slate)
 p.box(7,11.5,34,8.1,['CUMS (n = 3 mice)'],amber,ochre)
 p.line([(42,5.45),(44,5.45),(44,15.55),(42,15.55)])
 p.arrow(44,10.5,48.3)
 p.box(49,1.4,41,18.2,['Mouse hippocampus','Single-nucleus RNA-seq','1 library per mouse'],grey,slate,4.2)
 p.arrow(91.3,10.5,96.3)
 p.box(97,1.4,32,18.2,['50,127 nuclei after QC','Cell type annotation','4 major populations'],grey,slate,4.2)
 p.arrow(130.3,10.5,135.3)
 p.box(136,1.4,37.4,18.2,['Pseudobulk by mouse','and cell type','Batch-adjusted analysis'],green,teal,4.2)
def p4(p):
 p.label(.6,3.2,'a',12,'tag','left')
 p.box(7,1.3,35,22.4,['GSE200742','Cultured mouse','astrocytes or neurons'],grey,slate,4.5)
 p.arrow(43,12.5,48.3)
 x=49
 for a,w,c,heading in [(x,24,grey,'Genotype'),(x+24.5,20,blue,'Vehicle'),(x+45,25,amber,'Tunicamycin')]:
  p.rect(a,1.3,w,5.7,c);p.label(a+w/2,4.15,heading)
 for y,g in [(10,'Wild type'),(15.25,'PERK knockout')]:
  p.label(61,y,g);p.label(83.5,y,'n = 3');p.label(106.5,y,'n = 3')
 p.line([(49,12.7),(119,12.7)],hair,.4);p.line([(49,18.15),(119,18.15)],hair,.5)
 p.label(84,21.6,'Biological replicates per condition and cell type')
 p.line([(119.4,12.5),(121.5,12.5)])
 p.line([(121.5,6.5),(121.5,18.5)])
 for y in [6.5,18.5]:p.arrow(121.5,y,125.2)
 p.box(126,1.3,47.4,10.4,['Tunicamycin vs. vehicle','in wild-type cells'],green,teal)
 p.box(126,13.3,47.4,10.4,['Difference in treatment response','Knockout vs. wild type'],lilac,violet)
def p5(p):
 p.label(.6,3.2,'a',12,'tag','left')
 p.box(7,1.3,31,22.4,['GSE123027','Mouse hippocampal','tissue'],grey,slate,4.35)
 p.arrow(39.1,6.5,43.2)
 for x,group,n,bg,c in [(44,'Unstressed controls',4,blue,slate),(88,'CUS + sham',5,amber,ochre),(132,'CUS + ECS',6,green,teal)]:
  p.box(x,1.3,41.4,10.4,[group,'n = %s mice'%n],bg,c)
 for x,xx,a,b in [(64.7,106.7,'Stress comparison','CUS + sham vs. controls'),(110.7,152.7,'ECS effect in stressed mice','CUS + ECS vs. CUS + sham')]:
  p.line([(x,12.4),(x,14.4),(xx,14.4),(xx,12.4)])
  mid=(x+xx)/2;p.line([(mid,14.4),(mid,15.9)])
  p.label(mid,18.35,a);p.label(mid,22.25,b)
def ps(p):
 p.label(.6,3.2,'a',12,'tag','left')
 p.label(7,3.15,'Astrocytes and mature oligodendrocytes from the same 3 CUMS mice',ha='left')
 p.line([(7,5.8),(173.4,5.8)],hair,.55)
 p.box(7,7.5,37.7,20,['250 nuclei per mouse','per network','5 networks per cell type'],blue,slate,4.3)
 p.arrow(45.8,17.5,50)
 p.box(50.8,7.5,35.4,20,['scTenifoldKnk','Virtual knockout of','5 candidates, one at a time'],grey,slate,4.3)
 p.arrow(87.1,17.5,91.1)
 p.box(91.9,7.5,38.8,20,['Score 14 remaining genes','Rank each candidate against','19–24 matched genes'],lilac,violet,4.3)
 p.arrow(131.7,17.5,135.6)
 p.box(136.4,7.5,37,20,['Stability criterion','≥90th percentile in','≥4 of 5 networks'],green,teal,4.3)
 p.label(7,30.55,'Candidates',ha='left')
 p.label(22.2,30.55,'Pdia3, Hsp90b1, Dnajc3, Hspa5, Fkbp5',k='gene',ha='left')
 p.line([(74,29.1),(74,32)],hair,.65)
 p.label(76.5,30.55,'Matched by mean expression, detection rate and outgoing edge strength',ha='left')
panels=[('Fig1a',21,p1,'Discovery cohort and single-nucleus profiling'),('Fig4a',25,p4,'Tunicamycin treatment and PERK knockout in culture'),('Fig5a',25,p5,'Chronic stress and electroconvulsive stimulation'),('FigS5a',33,ps,'Exploratory virtual knockout and network stability')]
def canvas(w,h):
 global fw,fh
 fw=w;fh=h
 return plt.figure(figsize=(w/25.4,h/25.4),dpi=170,facecolor='white')
texts=[]
for name,h,draw,desc in panels:
 f=canvas(W,h);p=Panel(f,0,0,h);draw(p);p.check()
 for fmt in ['svg','pdf','png']:
  f.savefig(str(out/(name+'.'+fmt)),format=fmt,dpi=600,facecolor='white')
 # Older Matplotlib SVG backends infer text styling from family names.
 import re
 sf=out/(name+'.svg')
 data=sf.read_text(encoding='utf8')
 def fontfix(match):
  raw=match.group(0)
  if '>a</text>' in raw:
   raw=raw.replace('font-family:Arial;', 'font-family:Arial Black,Arial;').replace('font-weight:normal;', 'font-weight:900;')
  if '>Pdia3, Hsp90b1' in raw:
   raw=raw.replace('font-style:normal;', 'font-style:italic;')
  return raw
 sf.write_text(re.sub(r'<text [^>]+>[^<]*</text>',fontfix,data),encoding='utf8')
 texts.append((name,[a.get_text() for a,_ in p.txt]))
 plt.close(f)
f=canvas(188,168)
y=4
for name,h,draw,desc in panels:
 f.text(7/fw,1-y/fh,name.replace('Fig','Fig. '),fontproperties=ft['head'],size=10,va='top',color='#1D4357')
 f.text(30/fw,1-y/fh,desc,fontproperties=ft['body'],size=10,va='top')
 y+=7
 p=Panel(f,7,y,h);draw(p);p.check()
 y+=h+9
f.savefig(str(out/'Workflow_overview.pdf'))
f.savefig(str(out/'Workflow_overview.png'),dpi=190)
plt.close(f)

