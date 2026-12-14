import numpy as np
from numba import njit,prange
@njit(cache=True,parallel=True)
def row_native(Z,N,l,wl,starts,ends,an,M):
    p,n=Z.shape
    tot=np.zeros((p,201,3))
    for i in prange(p):
        for b in range(200):
            for j in range(starts[b],ends[b]):
                tot[i,b+1,0]+=N[i,j]
                tot[i,b+1,1]+=Z[i,j]*Z[i,j]
                tot[i,b+1,2]+=N[i,j]*l[j]
            for k in range(3):tot[i,0,k]+=tot[i,b+1,k]
    ans=np.empty((201,2,p))
    for job in prange(201*p):
        b=job//p;i=job%p
        nn=n if b==0 else n-(ends[b-1]-starts[b-1])
        nb0=tot[an,0,0]-(tot[an,b,0] if b else 0.)
        nb1=tot[i,0,0]-(tot[i,b,0] if b else 0.)
        zz0=tot[an,0,1]-(tot[an,b,1] if b else 0.)
        zz1=tot[i,0,1]-(tot[i,b,1] if b else 0.)
        nl0=tot[an,0,2]-(tot[an,b,2] if b else 0.)
        nl1=tot[i,0,2]-(tot[i,b,2] if b else 0.)
        slope0=min(1.,max(0.,M*(zz0-nn)/nl0))/M
        slope1=min(1.,max(0.,M*(zz1-nn)/nl1))/M
        g0,g1,g2,y0,y1=0.,0.,0.,0.,0.
        for j in range(n):
            if b and j>=starts[b-1] and j<ends[b-1]:continue
            ll=l[j]
            a=1./(1.+N[an,j]*slope0*max(ll,1.))
            c=1./(1.+N[i,j]*slope1*max(ll,1.))
            w=(a+c)*(a+c)*.5/max(wl[j],1.)
            yy=Z[an,j]*Z[i,j]
            g0+=w;g1+=w*ll;g2+=w*ll*ll;y0+=w*yy;y1+=w*yy*ll
        s=(g0*y1-g1*y0)/(g0*g2-g1*g1)
        ans[b,0,i]=s*M/(np.sqrt(nb0*nb1)/nn)
        ans[b,1,i]=(y0-g1*s)/g0
    return ans
def scalar(z,N,l,wl,starts,ends,an,i,b,M):
    k=np.ones(len(l),dtype=bool)
    if b:k[starts[b-1]:ends[b-1]]=False
    x=l[k]
    def a(w):
        u=z[w,k]; nn=N[w,k]; tau=np.clip(M*(np.dot(u,u)-len(x))/np.dot(nn,x),0,1)/M
        return u,nn,1/(1+nn*tau*np.maximum(x,1))
    y,n0,a0=a(an);v,n1,a1=a(i);y=y*v
    w=(a0+a1)**2*.5/np.maximum(wl[k],1); avg=sum(w*x)/sum(w);yy=sum(w*y)/sum(w)
    s=np.dot(w*(x-avg),y-yy)/np.dot(w*(x-avg),x-avg)
    return [s*M/np.sqrt(n0.mean()*n1.mean()),yy-s*avg]
