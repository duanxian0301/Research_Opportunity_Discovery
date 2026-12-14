import numpy as np
def take(q,s,names):
    ii=[q.id.tolist().index(k) for k in names]
    return s[:,ii][:,:,ii]
def jse(x):
    return np.std(x[1:],ddof=0)*np.sqrt(199)
def proj(s,k):
    r=s[...,0,1:]
    return np.einsum('...i,...i->...',r,np.linalg.solve(s[...,1:,1:],r[...,None])[...,0])/s[...,0,0]
def cvector(s,k):
    a=s[...,1:1+k,1:1+k]
    b=s[...,1:1+k,1+k:]
    z=s[...,1:1+k,0]
    return s[...,0,1+k:]-np.einsum('...i,...ij->...j',z,np.linalg.solve(a,b))
def dims(s):
    v=s[1:,1:]
    c=v/np.sqrt(np.outer(v.diagonal(),v.diagonal()))
    return np.trace(c)**2/np.sum(c*c)
def paired_change(z,k,cfull):
    raw=proj(z,k);sub=proj(z[:,:k+1,:k+1],k);delta=raw-sub
    xi2=cfull/raw[0]
    return dict(raw_base=sub[0],raw_full=raw[0],raw_delta=delta[0],paired_raw_se=jse(delta),
                corrected_delta_common=xi2*delta[0],paired_corrected_se_fixed_xi=abs(xi2)*jse(delta))
