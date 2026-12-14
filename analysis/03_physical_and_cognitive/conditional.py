import numpy as np
from scipy.stats import norm, chi2, binomtest, ncx2
from scipy.optimize import brentq
import pandas as pd
def se(x):return np.std(x[1:],axis=0)*np.sqrt(199)
def cond(S,k):
    return S[...,0,1+k:]-np.einsum('...i,...ij->...j',S[...,0,1:k+1],np.linalg.solve(S[...,1:k+1,1:k+1],S[...,1:k+1,1+k:]))
def vec(x):return ','.join(f'{a:.9g}' for a in np.atleast_1d(x))
def calc(q,s,d,b,a,sim,fam,key):
    names=[d]+b+a;k=len(b);p=len(names)
    ij=[q.id.tolist().index(x) for x in names]
    S=s[:,ij][:,:,ij]
    h=S.diagonal(axis1=1,axis2=2)
    hz=h[0]/se(h)
    rec=dict(status='QUALIFIED_POINT',h2_Z=vec(hz),min_h2_Z=hz.min())
    if (h<=0).any() or not np.isfinite(h).all():
        return dict(rec,status='H2_BLOCK_INVALID'), None
    R=S/np.sqrt(h[:,:,None]*h[:,None,:])
    x=R[:,0,1:];r=R[:,1:,1:]
    eig=np.linalg.eigvalsh(r)
    if eig.min()<=1e-6:return dict(rec,status='AUX_MATRIX_NOT_IDENTIFIABLE',min_eigen=eig.min()),None
    w=np.linalg.solve(r,x[...,None])[...,0]
    full=(w*x).sum(1)
    bas=np.einsum('bi,bi->b',x[:,:k],np.linalg.solve(r[:,:k,:k],x[:,:k,None])[...,0])
    dd=full-bas
    c=cond(S,k)
    v=np.atleast_2d(np.cov(c[1:],rowvar=False,ddof=0)*199)
    peak=int(np.argmax(x[0]**2))
    loo=[]
    for i in range(len(names)-1):
        j=np.arange(len(names)-1)!=i
        rr=r[0,j][:,j]
        y=x[0,j]
        loo.append(full[0]-y@np.linalg.solve(rr,y))
    lambda80=brentq(lambda l:ncx2.sf(chi2.isf(.05/fam,len(a)),len(a),l)-.8,0.,1000)
    rec.update(raw_full=full[0],raw_base=bas[0],raw_delta=dd[0],paired_raw_se=se(dd),delta_share=dd[0]/full[0],
       delta_95_lo=dd[0]-1.96*se(dd),delta_95_hi=dd[0]+1.96*se(dd),max_marginal_rg2=x[0,peak]**2,max_marginal_trait=names[1+peak],
       marginal_rg=vec(x[0]),marginal_rg_se=vec(se(x)),weights=vec(w[0]),leave_one_loss=vec(loo),
       sign_suppression_members=','.join(np.array(b+a)[np.sign(w[0])!=np.sign(x[0])]),
       conditional_cov=vec(c[0]),conditional_cov_jk_se=vec(np.sqrt(v.diagonal())),conditional_cov_rank=np.linalg.matrix_rank(v),
       min_eigen=eig.min(),condition=np.linalg.cond(r[0]),effective_dimension=(p-1)**2/np.square(r[0]).sum(),
       base_effective_dim=k*k/np.square(r[0,:k,:k]).sum(),family_n=fam,noncentrality_mde80=lambda80)
    if b[0]=='LDL_C' and any(name.startswith(('FI_','Frailty')) for name in names):
        ids=([names.index(next(name for name in names if name.startswith(('BMI','MVP'))))-1,
              names.index(next(name for name in names if name.startswith(('FI_','Frailty'))))-1])
        u=r[0][np.ix_(ids,ids)];t=x[0,ids]
        rec.update(BMI_Frailty_joint_raw=t@np.linalg.solve(u,t),BMI_Frailty_rg=u[0,1],
                   BMI_Frailty_overlap_excess=(t**2).sum()-t@np.linalg.solve(u,t))
    if hz.min()<=4:
        return dict(rec,status='LOW_H2_PRECISION'),dd
    if np.linalg.matrix_rank(v)!=len(a) or np.linalg.cond(v)>1e7:
        return dict(rec,status='CONDITIONAL_COV_SINGULAR'),dd
    inv=np.linalg.inv(v)
    Q=c[0]@inv@c[0]
    rec.update(wald_Q=Q,asymptotic_p=chi2.sf(Q,len(a)),condition_V=np.linalg.cond(v),calibration='DESCRIPTIVE')
    if not sim:return rec,dd
    tri=np.triu_indices(p)
    vv=np.cov(S[1:,tri[0],tri[1]],rowvar=False,ddof=0)*199
    E,U=np.linalg.eigh(vv)
    if E[0]<-1e-10*E[-1]:return dict(rec,calibration='SAMPLING_COV_NON_PSD'),dd
    fac=U[:,E>0]*np.sqrt(E[E>0])
    null=S[0].copy()
    null[0,k+1:]-=c[0];null[k+1:,0]=null[0,k+1:]
    index=sum((j+1)*ord(x) for j,x in enumerate(key))
    rng=np.random.default_rng(72300+index)
    def draw(center,N,origin):
        arr=[]
        for i in range(0,N,3000):
            z=rng.normal(size=(min(3000,N-i),fac.shape[1]))@fac.T+center[tri]
            x=np.empty((len(z),p,p));x[:,tri[0],tri[1]]=z;x[:,tri[1],tri[0]]=z
            ok=(np.linalg.eigvalsh(x)>0).all(1)
            cv=cond(x[ok],k)-origin
            arr.append(np.einsum('bi,ij,bj->b',cv,inv,cv))
        return np.concatenate(arr)
    N=36000
    train=draw(null,N,0); test=draw(null,N,0); obs=draw(S[0],6000,c[0])
    if min(len(train),len(test))/N<.95 or len(obs)/6000<.95:
        return dict(rec,calibration='TOO_MANY_NON_PD_DRAWS',cal_accepted_train=len(train),cal_accepted_test=len(test)),dd
    alpha=.05/fam
    crit=np.quantile(train,1-alpha,method='higher')
    err=np.mean(test>crit)
    coverage=np.mean(obs<=chi2.ppf(.95,len(a)))
    good=.25*alpha<=err<=2.75*alpha and .92<=coverage<=.98 and np.mean(test>chi2.ppf(.95,len(a)))<=.065
    p_e=(1+(train>=Q).sum())/(len(train)+1)
    rec.update(calibration='GAUSSIAN_TAIL_CHECK_PASS' if good else 'TAIL_OR_COVERAGE_FAILURE',
       cal_accepted_train=len(train),cal_accepted_test=len(test),cal_tail_alpha=alpha,cal_critical=crit,
       cal_test_tail_size=err,cal_obs_coverage=coverage,cal_empirical_p=p_e,cal_bonf=min(1,p_e*fam) if good else np.nan)
    return rec,dd
def subset(q,s,names):
    i=[q.id.tolist().index(x) for x in names]
    return s[:,i][:,:,i]
jk=lambda v:np.std(v[1:],axis=0)*np.sqrt(199)
def rcor(s):
    h=np.diagonal(s,axis1=1,axis2=2)
    return s/np.sqrt(h[:,:,None]*h[:,None,:])
def project(g):
    r=g[:,0,1:];R=g[:,1:,1:]
    return np.einsum('bi,bi->b',r,np.linalg.solve(R,r[...,None])[...,0])
def values(v):return dict(estimate=v[0],se=jk(v),ci_lower=v[0]-1.96*jk(v),ci_upper=v[0]+1.96*jk(v))
def cognitive_AN(q,S):
    names=['Fluid','Reaction','TMA_exec','PairsMemory']
    m=subset(q,S,['AN']+names)
    R=rcor(m)
    full=project(R);baseline=project(R[:,:3,:3]);delta=full-baseline
    outs=[dict(metric='raw_full',**values(full)),dict(metric='raw_base',**values(baseline)),dict(metric='raw_delta',**values(delta))]
    from itertools import combinations
    for a in combinations(range(1,5),2):
        mm=(0,)+a
        outs.append(dict(metric='equal_dimension:'+'+'.join(names[i-1] for i in a),**values(project(R[:,mm][:,:,mm]))))
    each=[]
    for i in range(2):
        jj=[0,1,2,i+3]
        x=project(R[:,jj][:,:,jj]);each.append(x-baseline)
        outs += [dict(metric='gain_given_base:'+names[i+2],**values(x-baseline))]
        j2=[0,1,2,4-i]
        outs += [dict(metric='unique_given_other:'+names[i+2],**values(full-project(R[:,j2][:,:,j2])))]
    outs.append(dict(metric='redundancy',**values(each[0]+each[1]-delta)))
    c=cond(m,2);V=np.atleast_2d(np.cov(c[1:],rowvar=False,ddof=0)*199);iv=np.linalg.inv(V)
    Q=c[0]@iv@c[0]
    tri=np.triu_indices(5)
    W=np.cov(m[1:,tri[0],tri[1]],rowvar=False,ddof=0)*199
    E,U=np.linalg.eigh(W);assert E.min()>=-abs(E.max())*1e-10
    fac=U[:,E>0]*np.sqrt(E[E>0])
    null=m[0].copy();null[0,3:]-=c[0];null[3:,0]=null[0,3:]
    rng=np.random.default_rng(62107)
    def simulate(center,n):
        x=center[tri]+rng.normal(size=(n,fac.shape[1]))@fac.T
        a=np.empty((n,5,5));a[:,tri[0],tri[1]]=x;a[:,tri[1],tri[0]]=x
        cv=cond(a[(np.linalg.eigvalsh(a)>0).all(1)],2)
        return cv,np.einsum('...i,ij,...j->...',cv,iv,cv)
    _,train=simulate(null,50000);_,test=simulate(null,50000);obs,_=simulate(m[0],50000)
    alpha=.005;nomcrit=chi2.isf(alpha,2); crit=np.quantile(train,1-alpha)
    size=np.mean(test>crit); asym=np.mean(test>chi2.ppf(.95,2)); err=np.mean(test>nomcrit)
    coverage=np.mean(np.einsum('bi,ij,bj->b',obs-c[0],iv,obs-c[0])<=chi2.ppf(.95,2))
    qual=min(len(train),len(test),len(obs))>=47500 and abs(asym-.05)<=.015 and abs(np.mean(test>np.quantile(train,.95))-.05)<=.015 and abs(coverage-.95)<=.025
    tail_ci=binomtest(int((test>nomcrit).sum()),len(test)).proportion_ci()
    theory=chi2.sf(Q,2);emp=(1+(np.r_[train,test]>=Q).sum())/(1+len(train)+len(test))
    return outs, Q, theory, emp, size, coverage, qual, crit
