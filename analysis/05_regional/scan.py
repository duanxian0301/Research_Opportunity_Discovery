import sys,subprocess
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import k0e
R='Rscript'
root=Path('work/dense')
work=Path('work/placo');work.mkdir(exist_ok=True)
pairs=pd.read_csv('FROZEN_PAIR_DESIGN.tsv',sep='\t')
ref=pd.read_pickle(root/'ref.pkl')
ch,pos=ref.chrom.to_numpy(),ref.pos.to_numpy()
region=np.where((ch==6)&(pos>=25000000)&(pos<=34000000),'MHC',
       np.where((ch==19)&(pos>=44000000)&(pos<=47000000),'APOE',
       np.where((ch==17)&(pos>=43500000)&(pos<=45900000),'17q21.31','ORDINARY')))
def load(t):
    p=root/(t+'.npy')
    return np.load(p,mmap_mode='r') if p.exists() else None
def trait_data(t):
    return load(t+'_EUR') if t in ('GlycA','DHA') else load(t)

def prep(row):
    d='AD_DENSE' if row.disease=='AD_CLIN' else row.disease
    first,second=load(d),trait_data(row.trait)
    name=work/str(row.pair_id)
    if first is None or second is None:
        return dict(pair_id=row.pair_id,status='BLOCKED_ANCESTRY_MATCHED_DENSE' if row.route=='A' else 'BLOCKED_DENSE_INPUT',source_disease=d)
    known=np.flatnonzero(np.isfinite(first[:,2])&np.isfinite(second[:,2]))
    x=first[known,2].astype('float64'); y=second[known,2].astype('float64')
    px,py=first[known,3],second[known,3]
    good=(x*x<=80)&(y*y<=80)
    baseline=(px>=-np.log10(5e-8))&(py>=-np.log10(5e-8))
    np.save(name.with_suffix('.baseline'),known[baseline])
    ordinary=region[known]=='ORDINARY'
    vm=good&ordinary&~((px>4)&(py>4))
    cm=good&ordinary&(px<=4)&(py<=4)
    ns=int(cm.sum())
    if ns<100000:
        return dict(pair_id=row.pair_id,status='LOW_DENSE_COVERAGE',n_joined=len(known),n_null=ns)
    var=np.array([x[vm].var(ddof=1),y[vm].var(ddof=1)])
    rho=float(np.corrcoef(x[cm],y[cm])[0,1])
    odd=ch[known]%2==1
    rho_split=[np.corrcoef(x[cm&k],y[cm&k])[0,1] for k in (odd,~odd)]
    if abs(rho)>=.2 or abs(np.subtract(*rho_split))>.02:
        return dict(pair_id=row.pair_id,status='UNSTABLE_CORRELATED_NULL',n_joined=len(known),n_null=ns,rho=rho,rho_odd=rho_split[0],rho_even=rho_split[1],n_dual_gws=int(baseline.sum()))
    M=int(good.sum())
    within=min(5e-8,.05/M); cut=within/44
    np.savetxt(name.with_suffix('.pars'),np.r_[var,rho,cut])
    d0=1-rho*rho
    def tail(t):
        def inf(z):
            return k0e(z/d0)*(np.exp(-(1-rho)*z/d0)+np.exp(-(1+rho)*z/d0))/(np.pi*np.sqrt(d0))
        return quad(inf,t,np.inf,epsabs=1e-16,epsrel=1e-9)[0]
    # Bounded prefilter. When the largest variance is >=1, the tail it
    # contributes dominates the unit-variance subtraction. Otherwise use
    # the exact lower envelope over each successive product interval.
    if max(var)>=1:
        bound=brentq(lambda t:tail(t/np.sqrt(min(var)))-within*1.02,1e-5,200,xtol=1e-10)
    else:
        bound=0.0
        for left in np.arange(0,80,.1):
            right=left+.1
            lower=sum(tail(right/u) for u in np.sqrt(var))-tail(left)
            if lower<=within*1.02:
                bound=left
                break
    score=good&(px>=2)&(py>=2)&(np.abs(x*y)>=bound)
    pd.DataFrame(dict(id=known[score],z1=x[score],z2=y[score])).to_csv(name.with_suffix('.scorein'),sep='\t',index=False)
    return dict(pair_id=row.pair_id,status='SCANNED',source_disease=d,n_joined=len(known),n_placo=M,
        n_highZ=int((~good).sum()),n_null=ns,rho=rho,rho_odd=rho_split[0],rho_even=rho_split[1],
        var1=var[0],var2=var[1],upper_envelope_product=bound,
        pair_cutoff=within,global_cutoff=cut,n_passed_to_official=int(score.sum()),
        n_dual_gws=int(baseline.sum()))
def scan():
    records=[]
    for pair in pairs.itertuples(index=False):
        dest=(work/str(pair.pair_id)).with_suffix('.qc.tsv')
        if dest.exists():
            q=pd.read_csv(dest,sep='\t').iloc[0].to_dict()
        else:
            q=prep(pair)
            if q['status']=='SCANNED':
                pd.DataFrame([q]).to_csv(dest,sep='\t',index=False)
        records.append(q)
    tab=pairs.merge(pd.DataFrame(records),on='pair_id',suffixes=('','_scan'))
    tab.to_csv(work/'pair_qc.tsv',sep='\t',index=False)
    subprocess.run([R,'analysis/05_regional/score.R'],check=True)
if __name__=='__main__':scan()
