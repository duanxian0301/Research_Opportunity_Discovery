from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.stats import norm

def jk(x):return np.std(x[1:],axis=0)*np.sqrt(199)
def ss(q,s,ids):
    ix=[q.id.tolist().index(k) for k in ids]
    return s[:,ix][:,:,ix]
def rho(x):
    d=x.diagonal(axis1=1,axis2=2)
    return x/np.sqrt(d[:,:,None]*d[:,None,:]) if (d>0).all() else None
def info(x):
    se=jk(x)
    return dict(estimate=x[0],se=se,ci_lower=x[0]-1.96*se,ci_upper=x[0]+1.96*se)
def proj(x):
    R=x[:,1:,1:]
    r=x[:,0,1:]
    return np.einsum('bi,bi->b',r,np.linalg.solve(R,r[...,None])[...,0])
def decompose(q,s):
    rows=[]
    pair=['GlycA','DHA','GlycA_E','DHA_E']
    for d in q[q.is_target].id:
        X=ss(q,s,[d]+pair)
        cor=rho(X)
        h=X.diagonal(axis1=1,axis2=2)
        hz=min(h[0]/jk(h))
        row=dict(record='PROJECTION',disease=d,units='fraction of genetic variance',h2_z_min=hz)
        if cor is None or hz<=4:
            rows.append(dict(row,metric='FOUR_COMBINATIONS',status='LOW_PRECISION_OR_NONPOSITIVE_H2'));continue
        r={'UKBB':cor[:,0,1:3],'EstBB':cor[:,0,3:5]}
        A={'UKBB':cor[:,1:3,1:3],'EstBB':cor[:,3:5,3:5]}
        results={}
        for rsrc in r:
            for Rsrc in A:
                key=f'r_{rsrc}__R_{Rsrc}'
                v=r[rsrc];M=A[Rsrc]
                C=np.broadcast_to(np.eye(3),(len(M),3,3)).copy()
                C[:,1:,1:]=M;C[:,1:,0]=C[:,0,1:]=v
                small=np.linalg.eigvalsh(C).min()
                cond=np.linalg.cond(M).max()
                if small<=1e-6 or cond>100:
                    rows.append(dict(row,metric=key,min_joint_eigenvalue=small,max_predictor_condition=cond,status='ILLEGAL_OR_ILL_CONDITIONED_HYBRID'));continue
                h2=proj(C)
                results[key]=h2
                rows.append(dict(row,metric=key,min_joint_eigenvalue=small,max_predictor_condition=cond,status='DESCRIPTIVE_PAIRED_DELETES',**info(h2)))
        if len(results)==4:
            a,b,c,d0=[results[k] for k in ['r_UKBB__R_UKBB','r_UKBB__R_EstBB','r_EstBB__R_UKBB','r_EstBB__R_EstBB']]
            diffs={'total_EstBB_minus_UKBB':d0-a,'r_switch_fixed_UKBB_R':c-a,'r_switch_fixed_EstBB_R':d0-b,
                   'R_switch_fixed_UKBB_r':b-a,'R_switch_fixed_EstBB_r':d0-c,
                   'r_switch_order_average':((c-a)+(d0-b))/2,'R_switch_order_average':((b-a)+(d0-c))/2}
            assert np.allclose(diffs['total_EstBB_minus_UKBB'],diffs['r_switch_order_average']+diffs['R_switch_order_average'])
            for k,x in diffs.items():
                rows.append(dict(row,metric=k,status='ALGEBRAIC_SENSITIVITY_NOT_CAUSAL',**info(x)))
    return pd.DataFrame(rows)
