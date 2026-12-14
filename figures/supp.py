from common import *
from selection import *
def screen():
 page(215)
 txt(4,5,'Genetic correlations across 78 screening phenotypes',9,ink,True)
 ramp(135,3,40,diverge,['−0.8','0','0.8'])
 txt(4,12,'•  BH only     +  BY and BH     ×  Low precision',7.5)
 rows=[r for r in S[2] if r[1]=='Original 78-trait screen']
 traits=list(dict.fromkeys(r[5] for r in rows))
 assert len(traits)==78
 data={(r[4],r[5]):r for r in rows}
 for col in range(2):
  x=col*90+31
  for j,d in enumerate(D):
   xx=x+j*3.31+(j>=6)*1.25;txt(xx,22,label(d),6.4,blue if j<6 else purple,True,'center',rotation=90)
  for i,t in enumerate(traits[col*39:col*39+39]):
   y=31+i*4.63;txt(x-2.7,y,t.replace('INT_','').replace('DailyWalkingMinutes','Walking min/day').replace('T2star_accumbens_L','T2* accumbens L').replace('TBSS_','').replace('ANTS_',''),6.8,ha='right')
   for j,d in enumerate(D):
    r=data[d,t];xx=x+j*3.31+(j>=6)*1.25
    color=diverge((r[7]+.8)/1.6) if r[7]!=None else '#d7dee5'
    rect(xx-1.58,y-2.2,3.16,4.4,color)
    if r[12]==None:txt(xx,y,'×',6.5,muted,ha='center')
    elif r[12]<.05:txt(xx,y,'+' if r[13]<.05 else '•',7.5,ink if abs(r[7])<.45 else 'white',True,'center')
 save('S1')
def modules():
 page(196)
 txt(4,5,'Module composition and estimation coverage',9,ink,True)
 names=list(dict.fromkeys(r[4] for r in S[3] if r[4]))
 txt(4,15,'Requested module',7.6,ink,True);txt(79,15,'Traits',7,ha='center')
 for j,d in enumerate(D):
  txt(90+j*4.7+(j>=6)*1.6,14,label(d),6.8,blue if j<6 else purple,True,'center',rotation=90)
 txt(174,15,'Valid',7,ha='center')
 co={'':teal,'P':'#c2d7df','L':'#e1b779','M':'#bdb1cc','C':'#efc9ba','×':'#bbc0c7','–':'#f6f7f9'}
 for i,m in enumerate(names):
  y=24+i*4.78
  sub=[r for r in S[3] if r[4]==m]
  short=m.replace('Representative combined systems excluding BMI, Fried frailty and grip strength','Combined without BMI, Fried and grip').replace('Precision-filtered','Filtered').replace('Representative ','').replace('Nonredundant','NR').replace('nonredundant','NR')
  txt(4,y,short[0].upper()+short[1:],7.1)
  ns=sorted(set(len(r[5].split(';')) for r in sub if r[5]))
  txt(79,y,'–'.join(map(str,ns)),7,muted,ha='center')
  for j,d in enumerate(D):
   rec=[r for r in sub if r[3]==d];k=code(rec[0]) if rec else '–'
   x=90+j*4.7+(j>=6)*1.6
   rect(x-2.19,y-2.15,4.38,4.3,co[k])
   txt(x,y,k or '•',6.9,ink if k else 'white',ha='center')
  txt(174,y,str(sum(not code(r) for r in sub)),7.2,ink,True,'center')
 for i,(k,t) in enumerate(zip(co,['Exact membership','Changed members','Low h² precision','Matrix failure','MC precision','Wrapper failure','No attempt'])):
  x=6+(i%4)*44;y=178+i//4*8
  rect(x-2,y-2,4,4,co[k]);txt(x,y,k or '•',7,ink if k else 'white',ha='center');txt(x+4,y,t,7.2)
 save('S2')
def checks():
 page(166)
 for b in range(2):
  y=5+82*b
  pane('ab'[b],3,y,['Physical information loss by matched substitution','Cognitive information gain by matched substitution'][b])
  legend(109,y,[(gray,'s','Matched primary'),([rust,purple][b],'o','Substitution')])
  for k,t in enumerate([['BMI','Grip','Walking pace','No Fried','Atkins FI'],['Observed FIS1','Neale pairs','G&C trail making','All three tasks']][b]):
   w=160/[5,4][b];x=18+w*k
   txt(x+w/2-2,y+7,t,7.4,ink,True,'center')
   g=grid(x,y+11,w-4,56,*([(-4,76,[0,35,70]),(-3,21,[0,8,16])][b]))
   for j,d in enumerate(D):
    yy=y+12.5+j*3.27
    if k==0:txt(15,yy,label(d),6.8,ha='right')
    if b==0:
     r=get(S[5],c4=d,c5=phys[k]);a=get(S[5],c4=d,c5=('Matched discovery baseline' if k<3 else ['Matched discovery subpanel excluding Fried','Matched Fried score baseline'][k-3]))
    else:
     r=get(S[7],c4=d,c5=cog[k]);a=get(S[7],c4=d,c2=cog[k],c5='Matched discovery baseline')
    for z,off,cc,m in [(a,-.66,gray,'s'),(r,.66,[rust,purple][b],'o')]:
     if z[12] is None or 'Low heritability' in str(z[30 if b else 37]):
      txt(x+w-5,yy,'×',7.3,muted,ha='center');continue
     point(g,yy+off,z[12]*100,z[13]*100,cc,m,1.0)
  txt(97,y+75,['Paired loss (pp ± s.e.)','Paired gain (pp ± s.e.)     ×   Low precision'][b],7.3,ha='center')
 save('S3')
def metcheck():
 page(150)
 pane('a',3,5,'Joint GlycA and DHA sharing')
 legend(107,5,[(blue,'s','UKB'),(teal,'o','EstBB')])
 for k in range(2):
  x=20+86*k
  g=grid(x,13,62,68,-3,23,[0,5,10,15,20],'PHBC (%, 95% CI)')
  for i,d in enumerate(D):
   y=15+i*3.98
   if k==0:txt(x-2,y,label(d),7,ha='right')
   r=next(r for r in S[9] if r[3]==d and r[1].startswith('Joint') and r[4].startswith(['UK','Est'][k]))
   if r[16]==None:txt(x+24,y,'MC unresolved',6.8,muted)
   else:
    line(g(100*r[18]),y,g(100*r[19]),y,[blue,teal][k],.85)
    dot(g(100*r[16]),y,[blue,teal][k],1.5,'so'[k])
  txt(x+31,10,['UK Biobank','Estonian Biobank'][k],7.6,ink,True,'center')
  txt(x+31,106,['UK Biobank','Estonian Biobank'][k],7.6,ink,True,'center')
  g=grid(x,110,62,30,-3,23,[0,5,10,15,20],'PHBC (%, 95% CI)')
  for i,d in enumerate(F):
   y=114+i*7.35
   if not k:txt(18,y,d,7.2,ha='right')
   for j,r in enumerate([r for r in S[9] if r[3]==d and r[44] and r[4].startswith(['UK','Est'][k])]):
    co=[blue,teal][k] if j else gray;yy=y+j*2.8-1.4
    line(g(100*r[18]),yy,g(100*r[19]),yy,co,.8)
    dot(g(100*r[16]),yy,co,1.4,'os'[j],not j)
 pane('b',3,99,'Matched disorder GWAS sensitivity')
 txt(100,99,'Open circle   Primary       Filled square   Alternative',7.2)
 save('S4')
def regionalchecks():
 page(126)
 pane('a',3,5,'Regional fitting outcomes by analysis scope')
 types=['Discovery fine-mapping','Absolute DHA follow-up','Additional cross-task and disorder fits','Targeted discovery and alternative task GWAS']
 for i,m in enumerate(['Fitted','No dual CS','Complex LD','LD mismatch','Coverage','Matching','Low signal','Total']):
  txt(55+i*16.3,14,m,6.8,ink,True,'center')
 for i,t in enumerate(types):
  a={(r[5],r[6],r[7],r[8]):r[29] for r in S[11] if r[2]==t}
  counts=[0]*7
  for stat in a.values():
   j=next(j for j,pat in enumerate(['Coloc','Credible|No dual','Complex','LD and','Low dense','Matching','Low regional']) if re.match(pat,stat))
   counts[j]+=1
  y=22+7*i;txt(4,y,['Discovery','DHA follow-up','Cross-task grid','Task validation'][i],7.5)
  for j,n in enumerate(counts+[len(a)]):
   x=55+j*16.3
   if j<7:rect(x-7.9,y-3.3,15.8,6.6,sequential(min(.9,n/len(a))))
   txt(x,y,str(n),7.6,'white' if n/len(a)>.6 and j<7 else ink,j==7,'center')
 pane('b',3,58,'Sentinel associations in alternative task GWASs')
 legend(99,58,[(gray,'s','Discovery'),(purple,'o','Alternative')])
 g=grid(73,68,70,45,-11,11,[-10,-5,0,5,10],'Signed task Z')
 txt(155,65,'Adjusted P',7.2,ink,True)
 for i,r in enumerate(S[12][:6]):
  y=72+7.3*i
  txt(4,y,r[3],7.3,ink,True);txt(16,y,r[8],7.3)
  txt(41,y,['G&C TMA','Observed FIS1','Neale pairs','G&C TMA','Observed FIS1','Observed FIS1'][i],7.1)
  pair(g,y,r[16],r[20],purple)
  txt(155,y,f'{r[23]:.2g}',7.1)
 save('S5')
if __name__=='__main__':screen();modules();checks();metcheck();regionalchecks()
