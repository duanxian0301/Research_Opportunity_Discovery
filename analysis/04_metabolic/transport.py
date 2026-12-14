import numpy as np
from math import sqrt
from scipy.stats import norm,chi2
def jk(a):
    return np.std(np.asarray(a)[1:],axis=0)*sqrt(199)
def p2(x,se):
    return 2*norm.sf(abs(x)/se) if np.isfinite(se) and se>0 else np.nan
def adjust(p,n):
    return float(min(1,n*p)) if np.isfinite(p) else np.nan
def equiv(x,se,margin,n):
    if not np.isfinite(se) or se<=0:return np.nan
    return adjust(max(norm.sf((x+margin)/se),norm.cdf((x-margin)/se)),n)
def interval(v,s):
    return v-1.96*s,v+1.96*s
def regress(ar,ids):
    xx=np.take(np.take(ar,ids,axis=1),ids,axis=2)
    var=xx.diagonal(axis1=1,axis2=2)
    if not (var>0).all():return None
    rr=xx/np.sqrt(var[:,:,None]*var[:,None,:])
    R=rr[:,1:,1:];r=rr[:,0,1:]
    conditions=np.linalg.cond(R)
    if not (np.linalg.eigvalsh(R)>1e-6).all() or conditions.max()>100:return None
    ww=np.linalg.solve(R,r[...,None])[...,0]
    r2=np.einsum('ij,ij->i',ww,r)
    uniq=r2[:,None]-r[:,::-1]**2
    cond=(r-r[:,::-1]*R[:,0,1,None])/np.sqrt(np.maximum(0,(1-r[:,::-1]**2)*(1-R[:,0,1,None]**2)))
    cov=xx[:,0,1:]
    vv=np.cov(cov[1:],rowvar=False,ddof=0)*199
    Q=float(cov[0]@np.linalg.solve(vv,cov[0]))
    return dict(R=R,r=r,ww=ww,r2=r2,uniq=uniq,cond=cond,Q=Q,
        h2z=var[0]/jk(var),conditions=conditions,imax=np.argmax(r[0]**2))
def signed(w,r,R):
    return np.sum(w*r,axis=1)/np.sqrt(np.einsum('ij,ijk,ik->i',w,R,w))
