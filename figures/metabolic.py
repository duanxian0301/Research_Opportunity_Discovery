from common import *
M=['ADHD','PTSD','AN']
def metabol():
 page(223)
 pane('a',3,5,'Matched genetic correlations across 17 disorders')
 legend(95,5,[(blue,'s','UKB'),(teal,'o','EstBB')])
 txt(138,5,'S   Support     H   Heterogeneity',6.9)
 for j,name in enumerate(['GlycA','Absolute DHA']):
  x=20+j*84
  txt(x+29,12,name,8,ink,True,'center')
  s=grid(x,16,61,71,-.42,.45,[-.4,-.2,0,.2,.4],r'$r_g$ (95% CI)')
  for i,d in enumerate(D):
   y=18+i*4.08+(i>=6)*1.45
   txt(x-2,y,label(d),7,ha='right')
   if i==6:line(x-15,y-2.8,x+71,y-2.8)
   for k in range(2):
    r=next(r for r in S[8][:68] if r[3]==d and r[4].startswith('GD'[j]) and r[5].startswith(['UK','Est'][k]))
    col=[blue,teal][k];h=y-.87+1.74*k
    line(s(r[10]),h,s(r[11]),h,col,.8)
    dot(s(r[8]),h,col,1.14,'so'[k])
   if r[22].startswith('Cross-resource'):txt(x+63,y,'S',7,teal,True)
   if r[26]<.05:txt(x+67,y,'H',7,rust,True)
 pane('b',3,101,'Correlations between and within biobanks')
 pane('c',92,101,'Joint sharing and raw decomposition')
 x=grid(35,108,46,32,-.35,1.1,[-.25,0,.5,1],r'$r_g$ (95% CI)')
 for j,nm in enumerate(['UKB pair','EstBB pair','GlycA','DHA']):
  y=112+j*8;txt(5,y,nm,7.3)
  for k in [0,1]:
   r=S[8][68+[0,1,3,4][j]+k*5];co=[blue,purple][k];yy=y-1.35+2.7*k
   line(x(r[10]),yy,x(r[11]),yy,co,.8)
   dot(x(r[8]),yy,co,1.3,'oD'[k])
 line(5,124,82,124)
 legend(6,153,[(blue,'o','Neurological SNPs'),(purple,'D','Psychiatric SNPs')])
 txt(5,159,'Pair = GlycA with DHA. Single traits span biobanks.',7,muted)
 s=grid(110,108,65,18,0,24,[0,6,12,18,24],'Joint PHBC (%, 95% CI)')
 for j,d in enumerate(M):
  y=111+6*j;txt(95,y,d,7,ink,True)
  for k,r in enumerate([a for a in S[9] if a[3]==d and a[1].startswith('Joint')]):
   yy=y-1.25+k*2.5;co=[blue,teal][k]
   line(s(100*r[18]),yy,s(100*r[19]),yy,co,.8);dot(s(r[16]*100),yy,co,1.45,'so'[k])
 line(94,137,178,137)
 txt(95,141,'Change in raw R²',7.5,ink,True)
 legend(124,141,[(purple,'o','Vector'),(teal,'s','Matrix')])
 g=grid(110,145,48,18,-20,6,[-20,-10,0,5],'EstBB minus UKB (pp ± s.e.)')
 txt(170,141,'pp ± s.e.',6.95,muted,ha='center')
 for j,d in enumerate(M[:2]):
  txt(95,149.6+j*8.7,d,7,ink,True)
  for k,tag in enumerate(['Disease–metabolite vector','Auxiliary correlation matrix']):
   r,=[r for r in S[9] if r[3]==d and str(r[11]).startswith(tag+' contribution, average of both orders')]
   val,e=r[35]*100,r[36]*100; y=147.65+3.85*k+j*8.7
   co=[purple,teal][k]
   line(g(0),y,g(val),y,('#dacfea','#b3dcd6')[k],3.5)
   point(g,y,val,e,co,'os'[k],1.14)
   for off in [-e,e]:line(g(val+off),y-.65,g(val+off),y+.65,co,.73,zorder=4)
   txt(170,y,f'{val:+.2f} ± {e:.2f}'.replace('-','−'),6.9,co,True,'center')
 pane('d',3,177,'UKB weights in EstBB')
 pane('e',93,177,'Retention of target-optimal R²')
 legend(6,184,[(gray,'s','Optimum'),(teal,'o','Transferred')])
 tx=grid(20,189,36,22,0,7,[0,2,4,6],'Raw R² (%)')
 txt(72,184,'Loss ± s.e. (pp)',7,ha='center')
 tr=[r for r in S[9] if r[1].startswith('Frozen')]
 for j,d in enumerate(M):
  y=193+j*7;r=next(a for a in tr if a[3]==d and a[4].startswith('UK'))
  txt(4,y,d,7.1,ink,True);pair(tx,y,100*r[28],100*r[7])
  txt(72,y,f'{100*r[30]:.2f} ± {100*r[31]:.2f}',7.1,ha='center')
 legend(95,184,[(teal,'o','UKB to EstBB'),(blue,'s','EstBB to UKB')])
 tx=grid(110,188,37,25,30,100,[40,60,80,100],'Retention (%)')
 txt(165,184,'7/17 each',7.2,ha='center')
 for i,d in enumerate([r[3] for r in tr if r[34]!=None and r[4].startswith('UK')]):
  y=190+i*3.48;txt(108,y,d,6.9,ink,True,'right')
  a,b=[r[34]*100 for r in tr if r[3]==d];pair(tx,y,b,a,teal,blue)
  txt(157,y,f'{a:.1f}',7,teal,True,'center');txt(171,y,f'{b:.1f}',7,blue,True,'center')
 save('5')
if __name__=='__main__':metabol()
