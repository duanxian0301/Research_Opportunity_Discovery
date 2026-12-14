from common import *
import common as v
from selection import phys,cog,isver
def physical():
 page(223)
 pane('a',3,4.5,'Physical and frailty-related contributions to the nine-trait projection')
 baseline(4,F,'After deletion','Nine traits',rust)
 pane('b',3,61,'Schizophrenia on the eight-trait benchmark')
 txt(5,68,'Pairwise genetic correlations',7.5,muted)
 for a,b,f,h,i,dx,dy in [(33,75,13,98,5,-4,-1),(33,75,53,98,6,4,-1),(13,98,53,98,7,0,0)]:
  r=L[f'S4-{i:04}'];co=rust if r[31]>0 else blue
  line(a,b,f,h,co,.5+2*abs(r[31]))
  txt((a+f)/2+dx,(b+h)/2+dy,f'{r[31]:+.3f}',7.5,co,True,'center',bbox=dict(fc='white',ec='none',pad=.75))
 for x,y,s in [(33,75,'SCZ'),(13,98,'BMI'),(53,98,'Fried')]:
  rect(x-6.6,y-3.4,13.2,6.8,'#f1f4f8',rad=2.75);v.c.patches[-1].set_zorder(2.5);txt(x,y,s,7.8,ink,True,'center')
 txt(71,68,'Raw projections on 965,596 SNPs',7.5,muted)
 s=grid(106,72,60,26,0,12,[0,3,6,9,12],'Raw R² (% ± s.e.)')
 for j,(r,n) in enumerate(zip([x for x in S[4] if x[29]=='Panel raw R²'],['BMI','Fried','BMI + Fried','Remaining six','All eight'])):
  y=74.6+j*5.1;txt(103,y,n,7.4,ha='right')
  point(s,y,r[31]*100,r[32]*100,rust if j in [2,4] else muted)
  txt(169,y,f'{r[31]*100:.2f}',7.4)
 for j,(name,rg,partial,wt) in enumerate([('BMI',5,57,24),('Fried',6,56,25)]):
  yy=114+5.2*j;txt(6,yy,name,7.4,ink,True)
  for x,head,idx in zip([33,66,103],['Marginal '+r'$r_g$','Partial '+r'$r_g$','Standardized weight'],[rg,partial,wt]):
   if not j:txt(x,108.6,head,7.2,muted,ha='center')
   value=L[f'S4-{idx:04}'][31]
   txt(x,yy,f'{value:+.3f}'.replace('-','−'),7.6,rust if value>0 else blue,True,'center')
 txt(129,114,'BMI and Fried model',7.4,ink,True)
 txt(129,119.2,'Each partial correlation adjusts',7.0,muted)
 txt(129,122.7,'for the other trait.',7.0,muted)
 pane('c',3,129.0,'Sensitivity to measurement and frailty definition')
 pane('d',113,129.0,'Matched disease releases')
 txt(30,136.0,'Share of full R²',7.2,ha='center');txt(69,136.0,'Absolute loss',7.2,ha='center')
 txt(91,136.0,'Full R²',7.2,ha='center')
 x=grid(18,140.0,26,60,0,100,[0,50,100],'Loss (%)')
 z=grid(53,140.0,30,60,0,70,[0,35,70],'Loss (pp ± s.e.)')
 for j,d in enumerate(F):
  for k,name in enumerate(phys):
   r=get(S[5],c4=d,c5=name);y=141.7+j*15.0+k*2.84
   if k==2:txt(3,y,d,7,ink,True)
   co=[blue,teal,purple,gray,rust][k]
   dot(x(r[16]*100),y,co,1.1,'osD^o'[k])
   point(z,y,r[12]*100,r[13]*100,co,'osD^o'[k],1.05)
   txt(92,y,f'{r[10]*100:.1f}%',6.0,ha='center')
   if k==0 and j:line(3,y-1.65,100,y-1.65)
 legend(4,216.0,[(blue,'o','BMI'),(teal,'s','Grip'),(purple,'D','Pace'),(gray,'^','No Fried'),(rust,'o','Atkins FI')])
 legend(118,136.0,[(gray,'s','Primary'),(rust,'o','Alternative')])
 m=grid(129,140.0,46,60,0,70,[0,20,40,60],'Loss (pp ± s.e.)')
 for j,d in enumerate(F):
  y=147.0+j*15;txt(114,y,d,7,ink,True)
  for k,name in enumerate(['Matched primary disorder GWAS','Alternative disorder GWAS']):
   r=get(S[5],c4=d,c5=name)
   point(m,y+(-1.6 if not k else 1.6),r[12]*100,r[13]*100,[gray,rust][k],'so'[k])
 save('3')
def cognitive():
 page(224)
 pane('a',3,4.5,'Adding trail making and visual pairs-matching')
 baseline(6,C+['AD_CLIN','ALS'],'Fluid + reaction','Four tasks',purple)
 pane('b',3,77,'Unique increments and signed associations on 644,937 SNPs')
 txt(51,84,'Unique task contribution',7.6,ink,True,'center');txt(140,84,'Visual pairs-matching',7.6,ink,True,'center')
 legend(22,90,[(purple,'o','Pairs-matching'),(teal,'s','Trail making')])
 legend(106,90,[(blue,'o','Marginal '+r'$r_g$'),(pink,'s','Conditional weight')])
 u=grid(20,94,65,31,-2,17,[0,4,8,12,16],'Unique gain (pp ± s.e.)')
 w=grid(109,94,66,31,-.62,.02,[-.6,-.4,-.2,0],'Standardized estimate ± s.e.')
 ws=tsv('work/Figure4b_weights.tsv')
 for j,d in enumerate(C):
  y=98+j*7.7;txt(4,y,d,7.5,ink,True);txt(96,y,d,7.3,ink,True)
  for k,t in enumerate(['PairsMemory given base and TMA','TMA given base and PairsMemory']):
   r=get(S[6],c3=d,c29=t)
   point(u,y-1.4+k*2.8,r[30]*100,r[31]*100,[purple,teal][k],'os'[k])
   if k==0:txt(u(r[30]*100),y+1.45,f'{r[30]*100:.2f}',6.6,purple,ha='center')
  a=next(a for a in ws if a['Disease']==d and a['Task']=='PairsMemory')
  for k,key in enumerate(['Marginal rg','Conditional weight']):
   val=float(a[key]);e=float(a[['SE of rg','SE of weight'][k]])
   yy=y-1.4+2.8*k
   point(w,yy,val,e,[blue,pink][k],'os'[k])
   txt(w(val+e)+1.5,yy,f'{val:.3f}'.replace('-','−'),6.7)
 pane('c',3,141,'Two-task projections')
 pane('d',93,141,'Matched GWAS replacements')
 legend(5,148,[(gray,'s','Fluid + reaction'),(purple,'o','Fluid + pairs')])
 s=grid(18,155,51,51,0,18,[0,4,8,12,16],'Raw R² (% ± s.e.)')
 txt(80,156.1,'Difference\n(pp)',7.05,muted,True,'center')
 for j,d in enumerate(C):
  a,b=[get(S[6],c3=d,c29=k) for k in ['Fluid+Reaction','Fluid+PairsMemory']]
  y=163.3+11.7*j;txt(4,y,d,7.5,ink,True)
  pair(s,y,a[30]*100,b[30]*100,purple,gray,a[31]*100,b[31]*100)
  for r,dy,co in [(a,3.05,muted),(b,-3.05,purple)]:
   txt(s(100*r[30]),y+dy,f'{100*r[30]:.2f}%',7.25,co,True,'center')
  txt(80,y,f'{100*(b[30]-a[30]):+.2f}',7.8,purple,True,'center')
 legend(96,148,[(gray,'s','Matched primary'),(purple,'o','FIS1'),(teal,'D','Neale pairs')])
 z=grid(111,152,64,29,0,19,[0,5,10,15])
 for j,d in enumerate(C):
  y=155.8+7*j;txt(95,y,d,7.35,ink,True)
  a,b=[get(S[7],c4=d,c5='Matched discovery baseline',c2=t) for t in cog[:2]]
  assert a[9:14]==b[9:14]
  for k,r in enumerate([a]+[get(S[7],c4=d,c5=t,c2=t) for t in cog[:2]]):
   point(z,y-2.1+2.1*k,r[12]*100,r[13]*100,[gray,purple,teal][k],'soD'[k],1.32)
 txt(95,188,'Disorder releases',7.2,ink,True)
 legend(124,188,[(gray,'s','Matched primary'),(blue,'^','Alternative')])
 z=grid(111,191,64,17.7,-.35,8,[0,2,4,6,8],'Four-task gain (pp ± s.e.)')
 for j,d in enumerate(['SCZ','AD_CLIN','PD']):
  y=194+5.8*j;txt(95,y,label(d),7.25,ink,True)
  rows=[get(S[7],c4=d,c5=t) for t in ['Matched primary disorder GWAS','Alternative disorder GWAS']]
  assert rows[0][6:10]==rows[1][6:10] and all(t[30]=='Passed estimation checks' for t in rows)
  for k,r in enumerate(rows):
   point(z,y-1.13+k*2.26,r[12]*100,r[13]*100,[gray,blue][k],'s^'[k],1.27)
 txt(4,220,'Low precision for G&C trail making and triple replacements (34/68 scenarios)     •     No eligible weight transfers (0/34)',7,muted)
 save('4')
if __name__=='__main__':physical();cognitive()
