import numpy as np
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
def adjust(p,by):
    i=np.argsort(p);n=len(i);h=sum(1/k for k in range(1,n+1)) if by else 1.
    y=np.minimum(1,np.minimum.accumulate((p[i]*n*h/np.arange(1,n+1))[::-1])[::-1])
    o=np.empty(n);o[i]=y;return o
