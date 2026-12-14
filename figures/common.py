from inputs import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle,Ellipse,Polygon,FancyBboxPatch,PathPatch
from matplotlib.path import Path as MPath
from matplotlib.colors import LinearSegmentedColormap,Normalize
from matplotlib import ticker
from matplotlib.lines import Line2D
import sys
mpl.rcParams.update({'font.family':'Arial','mathtext.fontset':'custom','mathtext.rm':'Arial','mathtext.it':'Arial:italic','mathtext.bf':'Arial:bold','font.size':7.4,'pdf.fonttype':42,'svg.fonttype':'none','axes.linewidth':.5,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.labelpad':2.5,'xtick.major.pad':2,'ytick.major.pad':2,'xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':2,'ytick.major.size':0,'svg.hashsalt':'SharedAtlas','axes.unicode_minus':True})
ink='#1b3043'; muted='#506274'; gray='#8997a5';light='#e4eaf0';blue='#27588b'; teal='#007974';gold='#ba6b15'; purple='#74539c';red='#b64b33';rust='#b05224';pink='#a13868';navy='#214366'
mpl.rcParams.update({k:ink for k in ('text.color','axes.labelcolor','xtick.color','ytick.color','axes.edgecolor')})
def label(d):return {'AD_CLIN':'AD','MS_EUR':'MS'}.get(d,d)
def page(h):
 global fig,ht,c
 ht=h;fig=plt.figure(figsize=(182/25.4,ht/25.4),dpi=144)
 c=fig.add_axes([0,0,1,1]);c.set_xlim(0,182);c.set_ylim(ht,0);c.axis('off')
def txt(x,y,s,size=7.5,col=ink,b=False,ha='left',**kw):
 return c.text(x,y,s,fontsize=size,color=col,va='center',ha=ha,fontweight='bold' if b else 'normal',**kw)
def line(x1,y1,x2,y2,col=light,lw=.6,**kw):
 c.plot([x1,x2],[y1,y2],color=col,lw=lw,solid_capstyle='round',**kw)
def dot(x,y,col=blue,d=2,mark='o',open=False):
 c.plot(x,y,marker=mark,ms=d*2.83,mfc='white' if open else col,mec=col,mew=.75,ls='none',zorder=5)
def rect(x,y,w,h,col,stroke='none',lw=.6,rad=0):
 c.add_patch(FancyBboxPatch((x,y),w,h,boxstyle=f'round,pad=0,rounding_size={rad}',fc=col,ec=stroke,lw=lw))
def pane(k,x,y,title):
 txt(x,y,k,10.8,ink,True);txt(x+6,y+.15,title,8.6,ink,True)
def legend(x,y,items):
 for col,marker,name in items:
  dot(x,y,col,1.6,marker);txt(x+2.4,y,name,7)
  x+=len(name)*1.29+6
def grid(x,y,w,h,lo,hi,ticks,xlab='',zero=True):
 scale=lambda v:x+(v-lo)/(hi-lo)*w
 for t in ticks:
  xx=scale(t)
  line(xx,y,xx,y+h,gray if t==0 and zero else light,.55 if t==0 else .4)
  txt(xx,y+h+2.7,f'{t:g}'.replace('-','−'),6.9,muted,ha='center')
 line(x,y+h,x+w,y+h,gray,.5)
 if xlab:txt(x+w/2,y+h+6.8,xlab,7.3,ha='center')
 return scale
def point(s,y,v,e,col,mark='o',dia=1.55):
 if v is None:return
 if e is not None:line(s(v-e),y,s(v+e),y,col,.85,zorder=3)
 dot(s(v),y,col,dia,mark)
def pair(s,y,a,b,co=teal,first=gray,ea=None,eb=None):
 line(s(a),y,s(b),y,'#acbac6',1.3)
 point(s,y,a,ea,first,'s');point(s,y,b,eb,co)
def ax(x,y,w,h):return fig.add_axes([x/182,1-(y+h)/ht,w/182,h/ht])
def save(k):
 sub=k.startswith('S');name='Supplementary_Figure_'+k[1:] if sub else 'Figure_1_visual_alternative' if k=='1' else 'Figure_'+k+'_V2'
 dest=Path('02_SUPPLEMENTARY_FIGURES' if sub else '01_MAIN_FIGURES')
 if 'fast' not in sys.argv:
  fig.savefig(dest/(name+'.pdf'),metadata={'CreationDate':None})
  fig.savefig('03_EDITABLE_VECTOR/'+name+'.svg',metadata={'Date':None})
  fig.savefig('work/'+name+'_600.png',dpi=600)
 fig.savefig(dest/(name+'.png'),dpi=200)
 fig.savefig('work/'+name+'.png',dpi=105)
 plt.close(fig)
def get(rows,**q):
 out=[r for r in rows if all(r[int(k[1:])]==v for k,v in q.items())]
 assert len(out)==1,(q,len(out))
 return out[0]
L={r[0]:r for t in S for r in t}
sequential=LinearSegmentedColormap.from_list('share',['#f4f8fa','#bddfe5','#63b2ba','#207889','#113d64'])
diverge=LinearSegmentedColormap.from_list('rg',['#813b77','#c98fac','#fbfaf7','#71bab2','#076969'])
def cell(x,y,v,lim=50,w=12,h=6):
 if v==None:
  rect(x-w/2,y-h/2,w-.28,h-.28,'#ebedf2');return
 shade=sequential(min(1,max(0,v/lim)))
 rect(x-w/2,y-h/2,w-.28,h-.28,shade)
 txt(x,y,('<0.1' if 0<v<.05 else f'{v:.1f}'),7,'white' if v>lim*(.53 if sequential.name=='phbc' else .62) else ink,ha='center')
def ramp(x,y,w,cmap,ticks):
 for i in range(120):rect(x+w*i/120,y,w/120+.04,2.4,cmap(i/119))
 for i,t in enumerate(ticks):txt(x+w*i/(len(ticks)-1),y+4.9,str(t),6.6,muted,ha='center')
def code(r):
 s=r[16].lower()
 if r[1].startswith('Strict'):return ''
 if 'pruned' in s or 'membership' in s:return 'P'
 if 'heritability' in s or 'h2' in s:return 'L'
 if 'matrix' in s:return 'M'
 if 'monte' in s or 'tol' in s:return 'C'
 return '×'
def baseline(t,ds,title1,title2,co,sy=14):
 n=len(ds);bot=sy+n*7.8
 end=65 if t==4 else 19
 X=grid(20,sy,65,n*7.8,0,end,[0,20,40,60] if t==4 else [0,5,10,15],'Raw projection, R² (%)')
 Y=grid(101,sy,38,n*7.8,-2 if t==6 else 0,19 if t==6 else 70,[0,8,16] if t==6 else [0,30,60],('Gain' if t==6 else 'Loss')+' (pp)')
 legend(21,sy-4,[(gray,'s',title1),(co,'o',title2)])
 txt(119,sy-4,'Paired ± s.e.',7.2,ha='center');txt(145,sy-4,'Estimate',7.2);txt(171,sy-4.2,'Conditional\nsupport',6.9,ha='center')
 for j,d in enumerate(ds):
  r=get(S[t][:n],c3=d);y=sy+3.9+7.8*j;txt(4,y,label(d),7.5,ink,True)
  a,b=100*r[8],100*r[7];pair(X,y,a,b,co)
  for v,side in [(a,-1),(b,1)]:
   if b-a<end*.13 or X(v)<27:txt(X(v),y+side*2.23,f'{v:.1f}',6.6,ha='center')
   else:txt(X(v)+side*1.9,y,f'{v:.1f}',6.8,ha='right' if side<0 else 'left')
  point(Y,y,r[9]*100,r[10]*100,co)
  txt(144,y,f'{r[9]*100:.2f} ± {r[10]*100:.2f}',7)
  txt(171,y,'Yes' if r[22]=='Yes' else 'No',7.1,co if r[22]=='Yes' else muted,True,'center')
 return bot
