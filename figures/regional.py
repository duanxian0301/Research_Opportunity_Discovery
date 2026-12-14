from common import *
import common as v
from matplotlib.ticker import MaxNLocator
def tracks(x,chr8):
 data=tsv('work/'+('Figure6b_chr8_GRCh37' if chr8 else 'Figure6c_chr4_GRCh37')+'.tsv')
 pos=np.array([int(r['pos'])/1e6 for r in data])
 labels=['OCD','Fluid','FIS1'] if chr8 else ['SCZ','Fluid','DHA']
 anchors=['rs13262595','rs72689013'] if chr8 else ['rs13107325','rs35225200']
 col=[purple,rust] if chr8 else [blue,teal]
 lo,hi=pos.min()-.007,pos.max()+.007
 for j,task in enumerate(labels):
  y=78+j*15
  a=ax(x+12,y,69,13)
  z=np.abs([float(r[task]) for r in data])
  a.scatter(pos,z,s=1.25,color='#a7b7c5',lw=0)
  for k in range(2 if task=='FIS1' else 1):
   key=(task+'_CS'+str(k+1)) if task in ['Fluid','FIS1'] and chr8 else 'CS_'+task
   ix=np.array([r[key]=='True' for r in data])
   a.scatter(pos[ix],z[ix],s=5.5,color=col[k] if chr8 else [blue,purple,teal][j],lw=0,zorder=4)
  for k,rs in enumerate(anchors):
   if chr8 and task=='Fluid' and k==1:rs=L['S11-0581'][15]
   f=next(i for i,r in enumerate(data) if r['rs']==rs)
   if chr8 and task=='Fluid' and k==1:
    a.annotate(rs,(pos[f],z[f]),(.97,.8),textcoords='axes fraction',fontsize=6.4,ha='right',color=rust,
      arrowprops=dict(arrowstyle='-',color=rust,lw=.45),bbox=dict(fc='white',ec='none',pad=.22))
   a.axvline(pos[f],color=col[k],alpha=.7,ls='--',lw=.5)
   a.plot(pos[f],z[f],'o',mfc='none',mec=col[k],ms=3.7,mew=.8,zorder=6)
   if j==0:
    x0=x+12+69*(pos[f]-lo)/(hi-lo)
    x1=x+12+(14 if (k==0)==chr8 else 54)
    txt(x1,y-4.7,rs,6.9,col[k],True,'center')
    line(x1,y-3,x0,y-.2,col[k])
  if chr8:
   pips=np.array([float(r[task+'_reported_CS_PIP'] or 'nan') for r in data])
   right=a.twinx();right.set_ylim(0,1);right.set_yticks([0,1]);right.tick_params(labelsize=6.3)
   right.vlines(pos[np.isfinite(pips)],0,pips[np.isfinite(pips)],color=teal,lw=.8,zorder=3)
  top=np.ceil(z.max()+.5)
  a.set(xlim=(lo,hi),ylim=(-.4,top),yticks=[0,int(top)-1])
  a.tick_params(labelsize=6.5)
  a.xaxis.set_major_locator(MaxNLocator(nbins=5))
  a.xaxis.set_major_formatter(ticker.FormatStrFormatter('%.1f'))
  if j<2:a.set_xticks([])
  txt(x+1,y+6,task,7,ink,True,'center',rotation=90)
 txt(x+46,128,('Chromosome 8' if chr8 else 'Chromosome 4')+' position (Mb, GRCh37)',7.1,ha='center')
def regional():
 page(226)
 pane('a',3,5,'Discovery signals across selected disorder–trait pairs')
 for j,(n,cap) in enumerate([(96,'LD leads'),(86,'Regions'),(146,'Pair–regions'),(49,'Completed fits')]):
  x=14+20*j;txt(x,15,str(n),11,blue,True,'center');txt(x,21,cap,6.6,ha='center')
 txt(5,30,'64 credible-set signal pairs',8,ink,True)
 x=5
 for j,(n,co) in enumerate([(5,teal),(26,purple),(33,'#d8e1e9')]):
  rect(x,35,n*1.18,6,co);txt(x+n*.59,38,str(n),7,'white' if j<2 else ink,True,'center');x+=n*1.18
 legend(7,46,[(teal,'s','Shared (H4)'),(purple,'s','Distinct (H3)'),(gray,'s','Unresolved')])
 txt(90,12,'Robust H4 signals',7.6,ink,True)
 q=grid(142,16,34,30,.78,1,[.8,.9,1],'H4 posterior')
 for j,r in enumerate([r for r in S[11] if r[2]=='Discovery fine-mapping' and r[28]=='Robust H4']):
  task={'Fluid intelligence':'Fluid','Reaction time':'Reaction','Trail Making Alpha Numeric':'TMA'}[r[6]]
  y=19+j*6;txt(89,y,r[5]+'–'+task,7);txt(118,y,r[10],6.9,muted)
  line(q(r[31]),y,q(r[35]),y,gray)
  for k in range(3):dot(q(r[31+2*k]),y+1.25*(k-1),[blue,teal,rust][k],1.05,'osD'[k])
 legend(91,52,[(blue,'o','$10^{-6}$'),(teal,'s','5 × $10^{-6}$'),(rust,'D','$10^{-5}$')])
 pane('b',3,61,'OCD and fluid reasoning at 8q24.3')
 pane('c',94,61,'Three traits at 4q24')
 txt(5,67,'|Z|   •   1,219 SNPs     Coloured CS     PIP bars (right)',7.1,muted)
 txt(96,67,'|Z| across 1,456 SNPs    •    ',7.1,muted);txt(128,67,'SLC39A8',7.3,ink,True,style='italic')
 tracks(5,True);tracks(96,False)
 for j,(rid,name,k) in enumerate([('S11-0581','Discovery Fluid · rs79996118',3),('S11-0582','Observed FIS1 · rs13262595',4),('S11-0583','Observed FIS1 · rs72689013',3)]):
  r=L[rid];vals=r[30+(k==4):36:2];y=135+j*5.1
  assert name.endswith(r[15]) and r[28]=='Robust H'+str(k)
  txt(5,y,name,7);txt(50,y,'H'+str(k),7,teal if k==4 else purple,True)
  txt(60,y,f'{min(vals):.3f}–{max(vals):.3f}',7.2)
 txt(96,134,'rs13107325',7.1,blue,True)
 txt(114,134,'Singleton CS in SCZ and Fluid',7.1)
 txt(96,138.5,'rs35225200',7.1,teal,True)
 txt(114,138.5,'DHA CS with rs13107325',7.1)
 txt(96,143.5,'Conditional three-trait posterior by prior',7.2)
 for i,r in enumerate(json.load(open('work/tri.json'))):
  txt(96+i*27,148,['$10^{-8}$','$10^{-7}$','$10^{-6}$'][i]+'   '+f"{float(r['conditional_triple_shared']):.5f}",7,teal,True)
 pane('d',3,155,'Reference brain expression, regulatory context and molecular QTLs')
 txt(5,162,'Single-nucleus expression (nCPM)',7.4,ink,True)
 genes=['HTR6','TSNARE1','SLC39A8']
 for j,g in enumerate(genes):
  txt(46+j*16,169,g,6.9,ink,True,'center',style='italic')
  for i,r in enumerate(r for r in S[13] if r[5]==g and r[20]!=None):
   if j==0:txt(36,175+i*5.3,['Astrocytes','Excitatory','Projection','Spiny neurons','Microglia','Oligodendrocytes'][i],7,ha='right')
   cell(46+j*16,175+i*5.3,r[20],46,16,5.3)
 txt(94,162,'Conditional sharing with molecular traits',7.4,ink,True)
 x=grid(111,173,63,19,-11,0,[-10,-8,-6,-4,-2,0],'$\\log_{10}$ maximum posterior across priors')
 for k,t in enumerate(['ge','leafcutter']):
  rows=sorted([r for r in S[13] if r[11]==t],key=lambda r:r[15])
  assert len(rows)==[22,3][k]
  txt(94,177+k*10,['eQTL (22)','sQTL (3)'][k],7.1)
  for i,r in enumerate(rows):
   y=177+k*10+(i%5-2)*1.55
   if r[0]=="S13-0012":y=176.93
   a=x(np.log10(r[15]))
   if r[0] in ['S13-0007','S13-0003']:
    up=r[0]=='S13-0007'; y=173.85 if up else 179.65
    assert r[9]=='brain_cortex'
    txt(174 if up else 171,168.2 if up else 184.05,f'{r[5]} cortex  {r[15]:.3f}',6.95,purple,True,'right')
    line(a,y,a,170.4 if up else 182.3,purple,.7)
    dot(a,y,purple,1.38)
   else:dot(a,y,[blue,rust][k],1.1,'oD'[k])
 txt(5,212,'brainSCOPE   ·   chr1 (GRCh38)',7.55,ink,True)
 txt(5,218,'rs10159394 at 19,689,462 bp',7.4)
 txt(5,222.1,'Positional overlap only',7.1,muted)
 # BED endpoints are zero-based half-open. Variant marker at the base centre.
 t=lambda a:118+56*(a-19689000)/700
 for j,(name,beg,end,col) in enumerate([('EH38E3956935',19689329,19689479,purple),('Excitatory neuron ATAC peak',19689073,19689596,teal)]):
  y=211+j*5;txt(115,y,name,7.1,ha='right')
  line(118,y,174,y,light,.75,zorder=.5);rect(t(beg),y-1.12,t(end)-t(beg),2.24,col)
 a=t(19689461.5)
 line(a,207.3,a,218.4,rust,1.13,zorder=4)
 txt(a,205,'rs10159394',7.1,rust,True,'center')
 line(118,219,174,219,muted,.5)
 for val in [19689000,19689700]:
  line(t(val),219,t(val),219.85,muted,.5)
  txt(t(val),222.2,f'{val:,}',6.9,muted,ha='center')
 save('6')
if __name__=='__main__':regional()
