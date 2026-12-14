from common import *
import common as v
def atlas():
 page(183)
 # Same strictly linear scale in the cells and key, with stronger mid-tone contrast.
 v.sequential=LinearSegmentedColormap.from_list('phbc',['#f7fbfc','#b1dce0','#55a5af','#186481','#0f355f'])
 pane('a',3,5,'Multisystem sharing across matched panels')
 ramp(141,3,34,v.sequential,[0,10,20,30,40,50])
 txt(116,4,'PHBC (%)',7.4)
 names=['Brain\nimaging','White\nmatter','Immune','Blood\ncells','Metabolic','Organ\nfunction','Physical\nfunction','Baseline\ncognition','Peripheral','Combined']
 for j,name in enumerate(names):txt(32.1+j*15.25,15,name,7,ink,True,'center')
 for i,d in enumerate(D):
  y=22.5+4.27*i+(i>=6)*2
  txt(22,y,label(d),7,ink,False,'right')
  for j,m in enumerate(mods):
   r=get(A,c3=d,c4=m);x=32.1+j*15.25
   val=r[11]*100 if not code(r) else None
   cell(x,y,val,50,15.25,4.27)
   if val==None:txt(x,y,code(r),6.8,muted,ha='center')
 for y,title in [(33,'Neurological'),(71,'Psychiatric and neurodevelopmental')]:txt(5,y,title,7,muted,True,'center',rotation=90)
 txt(25,98,'P   Different members       C   Monte Carlo precision criterion unmet       Values show PHBC (%)',7,muted)
 pane('b',3,107,'Joint and strongest marginal projections')
 pane('c',92,107,'Representative PHBC estimates')
 areas=ax(17,117,54,52);mx=100*max(r[9] for r in B);bound=np.ceil(mx/10)*10
 areas.plot([0,bound],[0,bound],ls='--',color=gray,lw=.7)
 for r in B:
  co=purple if 'cognitive' in r[4].lower() else rust if any(z in r[4].lower() for z in ['physical','grip','adhd']) else blue
  areas.plot(r[15]*100,r[9]*100,'o',ms=3.3,mec='white',mew=.27,mfc=co,alpha=.82)
 for d,(x,y) in zip(F,[(15,56),(49,55),(16,44),(7.5,27)]):
  r=get(B,c3=d,c4='Targeted ADHD and PTSD sensitivity')
  assert r[7]==9
  a,b=r[15]*100,r[9]*100
  areas.plot(a,b,'o',ms=3.85,mfc=rust,mew=.4,mec='white',zorder=5)
  if d=='SCZ':areas.plot(a,b,'o',ms=6.5,mfc='none',mec=rust,mew=.6,zorder=6)
  areas.annotate(d,(a,b),(x,y),ha='center',va='center',fontsize=6.8,color=rust,fontweight='bold',
    arrowprops=dict(arrowstyle='-',color=rust,lw=.6,shrinkA=1,shrinkB=2),zorder=4)
 areas.set(xlim=(-1,bound),ylim=(-1,bound),xlabel=r'Largest single-trait $r_g^2$ (%)',ylabel='Joint raw R² (%)')
 areas.spines['left'].set_visible(True);areas.tick_params(axis='y',length=2)
 areas.text(.62,.27,'204 estimates',transform=areas.transAxes,fontsize=7)
 areas.text(.43,.19,'Median gain  3.011 pp',transform=areas.transAxes,fontsize=7)
 legend(12,112.5,[(purple,'o','Cognitive'),(rust,'o','Physical'),(blue,'o','Other')])
 s=grid(126,114,50,56,-5,65,[0,20,40,60],'PHBC (%, 95% CI)')
 i=0
 for j,(m,ds) in enumerate(examples.items()):
  co=[rust,purple,teal,blue][j];y=116+i*3.52+j*1.3
  txt(93,y,['Physical','Cognitive','Peripheral','Combined'][j],7.1,co,True)
  for d in ds:
   y=116+i*3.52+j*1.3;r=get(E,c3=d,c4=m)
   txt(123,y,label(d),6.9,ha='right')
   line(s(r[13]*100),y,s(r[14]*100),y,co,.85)
   dot(s(r[11]*100),y,co,1.5);i+=1
 save('2')
if __name__=='__main__':
 from selection import *
 atlas()
