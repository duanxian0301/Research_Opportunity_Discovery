"""All illustration geometry in millimetres, drawn here as editable Bézier paths."""
from common import *
import common as v
from matplotlib.transforms import Affine2D
from matplotlib.patches import Circle,RegularPolygon
page(176)
def path(x,y,d,stroke=blue,lw=1,fill='none',scale=1,z=2):
 a=np.fromstring(d,sep=' ').reshape(-1,2)*scale+[x,y]
 assert (len(a)-1)%3==0,d
 v.c.add_patch(PathPatch(MPath(a,[1]+[4]*(len(a)-1)),facecolor=fill,edgecolor=stroke,lw=lw,capstyle='round',joinstyle='round',zorder=z))
def circ(x,y,r,fc,ec='none',lw=.8,z=3):
 v.c.add_patch(Circle((x,y),r,fc=fc,ec=ec,lw=lw,zorder=z))
def center(x,y,s,sz=9,col=ink,b=False):txt(x,y,s,sz,col,b,'center')
def chain(x,y,w,h,co,co2,n):
 t=np.linspace(0,w,240);u=h*np.sin(t*np.pi*n/w)
 for a in np.linspace(.55,w-.55,round(w/1.45)):
  b=h*np.sin(a*np.pi*n/w);line(x+a,y+b,x+a,y-b,'#acc5d7',.74)
 for s,col in [(1,co),(-1,co2)]:
  v.c.plot(x+t,y+s*u,color=col,lw=1.28,solid_capstyle='round')
# Lateral cerebral cortex, cerebellum, brainstem
def brain(x,y):
 def p(d,f='none',co=blue,lw=.94):path(x,y,d,co,lw,f,1.08)
 p('1 5 4 6 6 9 6 12 7 12 8 12 9 11 7 8 8 5 6 4 5 3 2 3 1 5','#bbd3e5')
 p('5 3 11 1 16 1 15 6 14 11 7 10 5 7 4 6 4 5 5 3','#96bad5')
 for j in [0,1.55,3.1]:path(x,y+j,'7 5 10 6 13 5 15 4','#f5fcff',.61)
 p('-14 4 -18 3 -18 -2 -15 -4 -15 -7 -13 -8 -11 -8 -10 -11 -6 -12 -4 -11 -2 -13 2 -13 4 -11 6 -12 10 -10 10 -8 14 -8 15 -5 15 -3 19 0 17 5 14 5 12 7 9 4 6 5 3 5 0 9 -4 8 -6 8 -8 7 -8 5 -11 6 -13 6 -14 4','#d9e9f6')
 for d in ['-14 4 -14 1 -11 0 -10 2 -9 3 -10 4 -8 5','-15 -4 -13 -5 -11 -4 -11 -2 -11 -1 -10 0 -9 0','-11 -8 -12 -5 -8 -6 -8 -4 -8 -1 -6 0 -4 -1','-4 -11 -5 -10 -4 -8 -2 -8 0 -8 0 -6 -1 -5 -3 -3 0 -1 -2 1','-7 -8 -6 -8 -7 -6 -5 -5 -4 -4 -6 -3 -5 -2','4 -11 5 -9 1 -9 2 -6 3 -4 1 -3 3 -2','10 -8 9 -6 6 -8 6 -5 6 -2 8 -3 8 0','15 -3 13 -4 11 -4 10 -2 9 0 13 2 14 0','-8 5 -8 2 -4 1 -1 1 3 1 2 -1 5 -1','-4 5 -3 3 1 5 3 3 6 0 7 4 9 2','14 5 11 5 12 3 11 3']:p(d,co='#4078a2',lw=.84)
# Blood, laboratory sample and organ physiology
def systems(x,y):
 for a,b,rot in [(-16,-1,-42),(-13,5,19),(-10,-6,33)]:
  for w,h,co in [(9,5.8,'#b96857'),(8.4,5.1,'#edaa93'),(5.3,2.5,'#bd6558')]:
   v.c.add_patch(Ellipse((x+a,y+b),w,h,angle=rot,facecolor=co,edgecolor='none'))
 for a,b in [(-18,5),(-17,-7),(-8,2)]:circ(x+a,y+b,.82,'#d9977d')
 def p(d,f='none',col=blue,lw=1):path(x,y,d,col,lw,f)
 p('-4 -8 -4 -3 -4 2 -4 7 -4 12 4 12 4 7 4 1 4 -4 4 -8 -2 -8 2 -8 -4 -8','#f1f7fa')
 p('-3 0 -3 4 -3 5 -3 7 -3 10.6 3 10.6 3 7 3 5 3 4 3 0 0 -1 0 1 -3 0','#56aba4','none')
 for i in range(4):line(x+1.55,y-5+i*2.1,x+3.55,y-5+i*2.1,blue,.7,zorder=4)
 rect(x-5,y-11,10,3.7,blue,rad=.75)
 for i in range(-3,4,2):line(x+i,y-10.2,x+i,y-8.25,'#b6d5e7',.6,zorder=5)
 p('9 -5 12 -8 18 -7 21 -5 24 -3 23 -1 20 0 15 1 15 5 10 6 7 6 6 -2 9 -5','#d99c80','#a15335')
 p('16 -6 16 -4 14 -3 16 2','none','#a15335',.87)
 p('9 2 12 1 14 -1 15 -2 17 -1 19 -2 20 -1','none','#fff1e6',1.12)
brain(45,17);systems(137,17)
for x,t in [(45,'Brain disorder GWAS'),(137,'Multisystem phenotype GWAS')]:center(x,35,t,10.5,navy,True)
center(45,41.6,'17 disorders',9.1,ink,True)
center(137,41.6,'78 screening phenotypes',9.1,ink,True)
center(45,47,'6 neurological · 11 psychiatric and neurodevelopmental',7.8,muted)
center(137,47,'+ 2 targeted cognitive tasks',8.4,muted)
for x,sg in [(45,1),(137,-1)]:
 path(x,51,f'0 0 0 6 {sg*20} 6 {sg*29} 6','#83a9c2',1.25)
chain(74,57,34,3.05,blue,'#419d9a',4)
center(91,66.5,'Multisystem genetic architecture',13,navy,True)
center(91,73,'Matched GWAS  ·  LDSC  ·  PHBC',8.8,muted)
for x,col,bg in [(31,rust,'#fcf1e9'),(91,purple,'#f2eff9'),(151,teal,'#e7f5f2')]:
 dx=x-91
 path(91,77,f'0 0 {dx*.33} 4 {dx} -1 {dx} 7',col,1)
 circ(x,100,15.25,bg,z=1)
 circ(x,84,1.04,col,'white',.75)
circ(91,77,1.2,navy,'white')
# A running figure in profile, with bent arms and legs
x,y=30,100
def limb(d,c,w):path(x,y,d,c,w)
limb('-2 2 0 3 4 5 6 5 7 7 6 11 9 14','#d89570',4.9)
limb('3 -6 6 -4 5 -2 8 -2 9 -3 10 -4 12 -6','#d89570',3.55)
limb('8 13 9 14 10 14 12 13','#b45e34',2.25)
path(x,y,'-5 2 -3 -1 -2 -6 2 -8 5 -9 7 -7 5 -4 4 -1 2 0 0 4 -2 4 -4 3 -5 2',rust,.82,'#bb6437',z=3)
limb('-3 2 -4 4 -5 6 -7 8 -10 8 -12 6 -15 5',rust,4.8)
limb('-15 4 -16 5 -17 6 -17 8',rust,2.2)
path(x,y,'3 -6 0 -7 -3 -7 -6 -7 -7 -6 -9 -3 -10 -2','white',5,z=4)
path(x,y,'3 -6 0 -7 -3 -7 -6 -7 -7 -6 -9 -3 -10 -2',rust,3.43,z=5)
circ(36,88.3,3.04,rust)
for a,b,d in [(-17,-4,5),(-21,0,10),(-16,3,6)]:line(x+a,y+b,x+a+d,y+b,'#e4b098',.91)
# Matched symbols on visual memory cards
for i,(u,vv,ang) in enumerate([(-11,-1,-14),(0,2,0),(11,-1,14)]):
 tr=Affine2D().rotate_deg(ang).translate(91+u,100+vv)+v.c.transData
 def card(fc,ec,dx,dy,z):
  v.c.add_patch(FancyBboxPatch((-6+dx,-8.8+dy),12,17.6,boxstyle='round,pad=0,rounding_size=1.25',fc=fc,ec=ec,lw=1.04,transform=tr,zorder=z))
 card('#d9d2e8','none',.78,1,3+i*3)
 card('white' if i!=1 else '#e3d9f3',purple,0,0,4+i*3)
 v.c.add_patch(RegularPolygon((0,0),4 if i!=1 else 3,radius=3.42,orientation=0,fc=purple if i!=1 else '#a790c7',ec='none',transform=tr,zorder=5+i*3))
 for a in [-1,1]:v.c.add_patch(Circle((a*3.9,a*6.6),.58,fc=purple,transform=tr,zorder=5+i*3))
# Glycosylated protein and illustrative unsaturated acyl chain
for j,(xx,yy) in enumerate([(141,98),(153,97),(162,99)]):
 for a,b in [(0,-5),(-3,-8),(3,-8)]:line(xx,yy if not a else yy-5,xx+a,yy+b,teal,1.12)
 for a,b in [(-3,-8),(3,-8),(0,-5)]:
  circ(xx+a,yy+b,1.4,'#a2d7cb' if a else 'white',teal,1)
d='134 99 137 91 143 106 147 98 151 90 154 106 158 99 161 93 165 104 168 98'
path(0,0,d,teal,5.7);path(0,0,d,'#67b4ab',2.23,z=3)
circ(133.5,108,2.24,'#70bdb1',teal,1.1)
for j in range(16):
 x=135.8+2*j;y=108+(j%2)*2.17
 line(x,y,x+2,218.17-y,teal,1.04)
 if j%3==1:line(x+.44,y+.7,x+2.44,218.17-y+.7,teal,.67)
for x,t,col in [(31,'Physical function and frailty',rust),(91,'Cognitive performance',purple),(151,'Inflammation and fatty acids',teal)]:
 center(x,120,t,9.12,col,True)
# Validation is common; the genomic branch is reached only via tasks and metabolites.
for x,col in [(91,purple),(151,teal)]:
 dx=121-x
 path(x,124,f'0 0 0 5 {dx} 2.5 {dx} 8',col,1.1)
circ(121,132,1.12,navy)
line(61,131,61,171,'#d5e1e8',.85)
center(30.5,135.6,'Robustness across systems',9.2,navy,True)
for j,s in enumerate(['Alternative GWAS releases','Trait constructs','Cross-biobank comparisons']):
 yy=144+j*10
 path(9,yy,'0 0 1 1 1 1 1.5 1.6 2.5 0 3 -1 4 -2',blue,1.33);txt(17,yy,s,8.6)
center(121,137,'Shared genetic loci',10.1,navy,True)
chain(71,151,29,3.05,blue,'#78a7c6',4)
for xx in [81.9,89.1]:
 circ(xx,151,1.54,purple,'white')
def arrow(x,y,w):
 line(x,y,x+w,y,'#66899e',1.22)
 v.c.add_patch(Polygon([(x+w,y-1.23),(x+w+2.64,y),(x+w,y+1.23)],fc='#66899e',zorder=3))
arrow(110,151,15)
for a,b,l,ang in [(1,0,15,0),(-1,0,9,0),(-.5,-1,8,0),(-.5,1,8,0),(.65,-1,7,0),(.65,1,7,0)]:
 x,y=149,151;u=x+a*l;w=y+b*l
 path(x,y,f'0 0 {a*l*.48} {b*l*.24+1} {a*l*.63} {b*l-.9} {a*l} {b*l}',blue,1.33)
 for k in [-1,1]:
  dx,dy=a*3.2+b*k*2.6,b*2.6-a*k*2.6
  line(u,w,u+dx,w+dy,blue,.84);circ(u+dx,w+dy,.62,teal)
 mx=x+a*l*.54125; my=y+b*l*.59+.0375
 line(mx,my,mx+2*b,my-2*a,blue,.78)
circ(149,151,3.34,'#aac9df',blue,1.1);circ(149,151,1.55,blue)
center(85.5,160,'Schematic',7.15,muted)
center(85.5,168,'Fine-mapping and\ncolocalization',8.6,ink,True)
center(149,168,'Molecular QTL and\nbrain-cell context',8.6,ink,True)
save('1')
