# -*- coding: utf-8 -*-
"""Bilingual manuscript workflows. Python 3 with reportlab, pypdfium2, Pillow, pypdf.
Pass a folder containing the Arial and DengXian TTF families if not using Windows.
"""
import sys, os, re, math
from pathlib import Path
from html import escape
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.lib.units import mm
from pypdf import PdfReader
import pypdfium2 as pdfium
import xml.etree.ElementTree as ET
here=Path(__file__).resolve().parent
font_path=Path(sys.argv[1]) if len(sys.argv)>1 else Path('C:/Windows/Fonts')
fonts={'en':('arial','Arial'),'zh':('Deng','DengXian'),'title':('Dengb','DengXian'),'tag':('ariblk','Arial Black'),'bold':('arialbd','Arial'),'gene':('ariali','Arial')}
for k,(name,family) in fonts.items():fm.registerFont(TTFont(k,str(font_path/(name+'.ttf'))))
navy='#325269';gray='#506475';hair='#BACAD1';ink='#000000'
A=('#EAF1F7','#4D6D88'); B=('#F9EEE7','#AA522F'); C=('#E6F4F1','#1B766F'); D=('#F0EEF7','#6D669B'); N=('#F3F6F8','#657D8D')
w=174
def start(name,W,H):
 global g,svg,stem,X,Y,height,width,bounds
 X=Y=0;width=W;height=H;stem=name;bounds=[]
 g=Canvas(str(here/(name+'.pdf')),pagesize=(W*mm,H*mm),invariant=True)
 g.setTitle(name.replace('_',' '));g.setAuthor('')
 svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}mm" height="{H}mm" viewBox="0 0 {W} {H}"><rect width="{W}" height="{H}" fill="white"/>']
def box(x,y,l,h,c):
 x+=X;y+=Y
 g.setFillColor(HexColor(c));g.rect(x*mm,(height-y-h)*mm,l*mm,h*mm,stroke=0,fill=1)
 svg.append(f'<rect x="{x}" y="{y}" width="{l}" height="{h}" fill="{c}"/>')
def line(x,y,x2,y2,c=gray,s=.75):
 x+=X;y+=Y;x2+=X;y2+=Y
 g.setLineWidth(s);g.setStrokeColor(HexColor(c));g.line(x*mm,(height-y)*mm,x2*mm,(height-y2)*mm)
 svg.append(f'<line x1="{x}" y1="{y}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{s/mm:.4f}"/>')
def arrow(x,y,end):
 line(x,y,end-1.4,y)
 x=end+X;y+=Y; pts=[(x,y),(x-1.85,y-.95),(x-1.85,y+.95)]
 p=g.beginPath();p.moveTo(x*mm,(height-y)*mm)
 for a,b in pts[1:]:p.lineTo(a*mm,(height-b)*mm)
 p.close();g.setFillColor(HexColor(gray));g.drawPath(p,stroke=0,fill=1)
 svg.append('<polygon points="'+ ' '.join(f'{a},{b}'for a,b in pts)+f'" fill="{gray}"/>')
def t(x,y,txt,font='en',size=None,maxw=None,left=False,c=ink):
 x+=X;y+=Y;size=size or (8 if font=='zh' else 7.5)
 tw=fm.stringWidth(txt,font,size)/mm
 if maxw and tw>maxw+.05: print('WIDTH',stem,txt,round(tw,2),maxw)
 if not left:x-=tw/2
 base=y+size/mm*(.315 if font in ['zh','title'] else .333)
 bound=(x,y-size/mm*.49,x+tw,y+size/mm*.49)
 if x<0 or x+tw>width or bound[1]<0 or bound[3]>height:print('Outside',txt)
 for (a,b,d,e),v in bounds:
  if x<d and a<x+tw and bound[1]<e and b<bound[3]:print('Overlap',txt,v)
 bounds.append((bound,txt))
 g.setFont(font,size);g.setFillColor(HexColor(c));g.drawString(x*mm,(height-base)*mm,txt)
 style='font-weight:700;' if font in ['title','bold'] else 'font-style:italic;' if font=='gene' else ''
 family=fonts[font][1]+(',Microsoft YaHei,SimHei' if font in ['title','zh'] else '')
 svg.append(f'<text x="{x:.5f}" y="{base:.5f}" style="font-family:{family};font-size:{size/mm:.6f}px;{style}fill:{c}">{escape(txt)}</text>')
def frame(x,y,l,h,pair):
 box(x,y,l,h,pair[0]);box(x,y,.78,h,pair[1])
def duo(x,y,l,h,en,zh,pair,sep=True):
 frame(x,y,l,h,pair)
 en=en.split('|');zh=zh.split('|')
 blend=y+h/2+(len(en)-len(zh))*1.91
 if sep:line(x+2.8,blend,x+l-2.1,blend,hair,.45)
 for lines,lang,cy in [(en,'en',(y+blend)/2),(zh,'zh',(blend+y+h)/2)]:
  for i,s in enumerate(lines):t(x+l/2+.38,cy+(i-(len(lines)-1)*.5)*3.85,s,lang,maxw=l-2.35)
def tag(): t(.65,3.7,'a','tag',12,left=True)
def fig1():
 tag()
 duo(7,1.5,34,13,'Control (n = 3 mice)','对照组（3 只）',A,False)
 duo(7,16.5,34,13,'CUMS (n = 3 mice)','CUMS 组（3 只）',B,False)
 line(42,8,44,8);line(42,23,44,23);line(44,8,44,23);arrow(44,15.5,48.4)
 duo(49,1.5,39,28,'Mouse hippocampus|Single-nucleus RNA-seq|1 library per mouse','小鼠海马取材|单核 RNA 测序|每只小鼠构建 1 个文库',N)
 arrow(89,15.5,94.1)
 duo(94.8,1.5,34.2,28,'50,127 nuclei after QC|Cell type annotation|4 major populations','质控后保留 50,127 个核|细胞类型注释|选取 4 个主要细胞群',N)
 arrow(130.1,15.5,135.1)
 duo(135.8,1.5,37.6,28,'Pseudobulk by mouse|and cell type|Batch-adjusted analysis','按小鼠和细胞类型|汇总为伪总体|校正批次后比较组间差异',C)
def fig4():
 tag()
 frame(7,1.5,35.5,34,N)
 t(25,6.1,'GSE200742','bold',8)
 t(25,12.4,'Cultured mouse');t(25,16.2,'astrocytes or neurons')
 line(10,19.6,40,19.6,hair,.45)
 t(25,24.3,'小鼠星形胶质细胞','zh');t(25,28.6,'和神经元分别培养','zh')
 arrow(43.4,18.5,48.2)
 for x,ww,col,en,cn in [(49,24,N,'Genotype','基因型'),(73.5,20,A,'Vehicle','溶剂对照'),(94,25,B,'Tunicamycin','衣霉素')]:
  box(x,1.5,ww,8.5,col[0]);t(x+ww/2,3.85,en);t(x+ww/2,7.65,cn,'zh')
 for y,en,cn in [(14.35,'Wild type','野生型'),(22.95,'PERK knockout','PERK 敲除型')]:
  t(61,y-1.86,en);t(61,y+1.85,cn,'zh')
  for x in (83.5,106.5):t(x,y,'n = 3')
  line(49,y+4.28,119,y+4.28,hair,.5)
 t(84,29.95,'Biological replicates per condition and cell type')
 t(84,33.94,'每种细胞、基因型与处理组合各有 3 个生物学重复','zh')
 line(119.5,18.5,121.5,18.5);line(121.5,9.5,121.5,27.5)
 for y in (9.5,27.5):arrow(121.5,y,125.1)
 duo(126,1.5,47.4,16,'Tunicamycin vs. vehicle|in wild-type cells','野生型细胞中比较衣霉素与溶剂',C)
 duo(126,19.5,47.4,16,'Difference in treatment response|Knockout vs. wild type','处理效应之差（敲除型减野生型）',D)
def fig5():
 tag()
 frame(7,1.5,31,32.8,N)
 t(22.8,6.7,'GSE123027','bold',8)
 t(22.8,13.45,'Mouse hippocampal');t(22.8,17.35,'tissue')
 line(10,21.2,36,21.2,hair,.45);t(22.8,26.9,'小鼠海马组织','zh')
 arrow(39,8.9,43)
 for x,en,cn,n,pair in [(44,'Unstressed controls','非应激对照组',4,A),(88,'CUS + sham','CUS + 假刺激组',5,B),(132,'CUS + ECS','CUS + 电休克刺激组',6,C)]:
  frame(x,1.5,41.4,14.8,pair)
  t(x+21.1,4.7,en);t(x+21.1,8.9,cn,'zh');t(x+21.1,13.3,f'n = {n}')
 for x,end,en,cn,comp,zh in [(64.7,106.7,'Stress comparison','慢性应激效应','CUS + sham vs. controls','CUS + 假刺激组与非应激对照组比较'),(110.7,152.7,'ECS effect in stressed mice','应激小鼠中的 ECS 效应','CUS + ECS vs. CUS + sham','CUS + ECS 组与 CUS + 假刺激组比较')]:
  mid=(x+end)/2
  line(x,17.1,x,19);line(x,19,end,19);line(end,19,end,17.1);line(mid,19,mid,20.6)
  t(mid,22.9,en);t(mid,26.65,comp)
  t(mid,31.05,cn,'zh');t(mid,34.95,zh,'zh',7.6,maxw=45.5)
def figs():
 tag()
 t(7,3.4,'Astrocytes and mature oligodendrocytes from the same three CUMS mice',left=True)
 t(7,7.8,'取自同一批 3 只 CUMS 小鼠的星形胶质细胞和成熟少突胶质细胞，按细胞类型分别构建网络','zh',left=True)
 line(7,10.8,173.4,10.8,hair,.55)
 duo(7,12.6,36,28,'250 nuclei per mouse|per network|5 networks per cell type','每套网络从每只小鼠|抽取 250 个细胞核|每类细胞构建 5 套网络',A)
 arrow(43.9,26.6,47.8)
 duo(48.4,12.6,37.3,28,'scTenifoldKnk|Virtual knockout of|5 candidates, one at a time','采用 scTenifoldKnk|对 5 个候选基因|逐一进行虚拟敲除',N)
 arrow(86.55,26.6,90.4)
 duo(91.1,12.6,40.2,28,'Score the other 14 genes|Rank each candidate against|19–24 matched genes','对其余 14 个模块基因评分|将每个候选基因与 19–24 个|匹配参照基因比较并排序',D)
 arrow(132.1,26.6,136.1)
 duo(136.8,12.6,36.6,28,'Stability criterion|≥90th percentile in|≥4 of 5 networks','稳定性标准|5 套网络中至少 4 套|达到或超过第 90 百分位',C)
 t(7,44.2,'Candidates',left=True);t(7,48.55,'候选基因','zh',left=True)
 t(24.1,46.42,'Pdia3, Hsp90b1, Dnajc3, Hspa5, Fkbp5','gene',7.5,left=True)
 line(74.5,42.3,74.5,50.25,hair,.65)
 t(76.6,44.2,'Matched by mean expression, detection rate and outgoing edge strength',left=True)
 t(76.6,48.55,'按平均表达量、检出率和网络出边强度匹配参照基因','zh',left=True)

def save(dpi):
 g.showPage();g.save()
 (here/(stem+'.svg')).write_text('\n'.join(svg+['</svg>']),encoding='utf8')
 ET.parse(here/(stem+'.svg'))
 page=PdfReader(here/(stem+'.pdf')).pages[0]
 assert '小鼠' in page.extract_text()
 doc=pdfium.PdfDocument(str(here/(stem+'.pdf')))
 pg=doc[0];bmp=pg.render(scale=dpi/72)
 bmp.to_pil().save(here/(stem+'.png'),dpi=(dpi,dpi))
 bmp.close();pg.close();doc.close()
panels=[('1a',31,fig1,'Discovery cohort and single-nucleus profiling','发现队列与海马单核测序'),
('4a',37,fig4,'Tunicamycin treatment and PERK knockout in culture','培养细胞的衣霉素处理与 PERK 敲除'),
('5a',37.5,fig5,'Chronic stress and electroconvulsive stimulation','慢性应激与电休克刺激'),
('S5a',52,figs,'Exploratory virtual knockout and network stability','探索性虚拟敲除与网络稳定性分析')]
for n,h,draw,en,zh in panels:
 start('Fig'+n+'_EN_ZH',174,h);draw();save(600)
start('Workflows_EN_ZH',210,265)
y=11
for n,h,draw,en,zh in panels:
 X=0;Y=0
 t(18,y,'Fig. '+n,'bold',10.5,left=True,c=navy)
 t(40,y,en,'bold',9.5,left=True,c=navy)
 t(40,y+5,zh,'title',9.5,left=True,c=navy)
 X=18;Y=y+9
 draw();y+=h+21
X=0;Y=0
line(18,247,192,247,hair,.55)
for i,(ab,cn) in enumerate([('CUMS','慢性不可预知温和应激'),('CUS','慢性不可预知应激'),('ECS','电休克刺激'),('QC','质量控制')]):
 x=[18,68,112,152][i]
 t(x,253,ab,'bold',7.5,left=True,c=navy)
 t(x+[10.5,8.2,8.2,6.5][i],253,cn,'zh',7.8,left=True)
save(175)
