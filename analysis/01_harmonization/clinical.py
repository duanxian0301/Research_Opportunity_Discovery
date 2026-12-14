import pandas as pd
import numpy as np
COMP = str.maketrans("ACGT","TGCA")
def harmonize(raw,line_no,ref):
    cols=['SNP','A1','A2','OR','SE','INFO','Neff_half','Nca','Nco','CHR','BP']
    pieces=[]
    nraw=0
    for x in pd.read_csv(raw,sep='\t',skiprows=line_no,usecols=cols,chunksize=600000,dtype={'SNP':str}):
        nraw+=len(x)
        x=x[x.SNP.isin(ref.index)&(x.INFO>=.90)].copy()
        y=ref.reindex(x.SNP)
        pair=(x.A1.str.upper()+x.A2.str.upper())
        strand=pair.str.translate(COMP)
        plus=(y.A1+y.A2).to_numpy()
        minus=(y.A2+y.A1).to_numpy()
        sign=np.select([pair.eq(plus)|strand.eq(plus),pair.eq(minus)|strand.eq(minus)],[1,-1],0)
        n=2*x.Neff_half.to_numpy()
        with np.errstate(divide='ignore',invalid='ignore'):
            z=np.log(x.OR.to_numpy())/x.SE.to_numpy()*sign
        ok=(sign!=0)&np.isfinite(z)&np.isfinite(n)&(n>0)&(x.SE.to_numpy()>0)&(x.CHR.to_numpy()==y.CHR.to_numpy())&(x.BP.to_numpy()==y.BP.to_numpy())
        pieces.append(pd.DataFrame({'SNP':x.SNP.to_numpy()[ok],'A1':y.A1.to_numpy()[ok],'A2':y.A2.to_numpy()[ok],'Z':z[ok],'N':n[ok]}))
    g=pd.concat(pieces,ignore_index=True).drop_duplicates('SNP',keep=False)
    thresh=max(80,.001*g.N.max())
    g=g[g.Z*g.Z<=thresh]
    return g
