from pathlib import Path
import numpy as np
import pandas as pd
from functools import lru_cache
from importlib import import_module
scan=import_module('scan')
ref,ch,pos,region=scan.ref,scan.ch,scan.pos,scan.region
work=scan.work
broot=Path('work/reference')
@lru_cache(maxsize=22)
def bed(c):
    base=broot/f'1000G.EUR.QC.{c}'
    n=sum(1 for _ in Path(str(base)+'.fam').open())
    stride=(n+3)//4
    file=Path(str(base)+'.bed')
    with file.open('rb') as f:
        if f.read(3)!=b'\x6c\x1b\x01':raise ValueError(file)
    return np.memmap(file,mode='r',dtype='u1',offset=3).reshape(-1,stride),n
def geno(ii):
    ii=np.asarray(ii,dtype=int)
    chromosome=ch[ii[0]]
    assert (ch[ii]==chromosome).all()
    b,n=bed(int(chromosome))
    byte=b[ref.bed_row.to_numpy()[ii]]
    g=np.array([2,np.nan,1,0])[(byte[:,:,None]>>np.array([0,2,4,6],dtype='u1'))&3].reshape(len(ii),-1)[:,:n]
    mu=np.nanmean(g,axis=1)
    return g,mu
def stdgeno(g,mu):
    centered=np.nan_to_num(g-mu[:,None])
    norms=np.linalg.norm(centered,axis=1)
    return (centered/np.where(norms>0,norms,np.inf)[:,None]),norms
def clump(group):
    pending=group.sort_values(['global_p','dual_max_p','rs','ix'],na_position='last')
    used=set()
    out=[]
    for row in pending.itertuples(index=False):
        if row.ix in used:continue
        if row.complex_region!='ORDINARY':
            same=pending.loc[pending.complex_region.eq(row.complex_region),'ix'].astype(int).tolist()
            used.update(same)
            out.append((row.ix,'COMPLEX_REGION_REPRESENTATIVE',len(same)))
            continue
        local=pending[(pending.chrom==row.chrom)&(pending.complex_region=='ORDINARY')&
            (abs(pending.pos-row.pos)<=1000000)&~pending.ix.isin(used)].ix.to_numpy(int)
        target=np.r_[row.ix,local[local!=row.ix]]
        g,mu=geno(target)
        st,norm=stdgeno(g,mu)
        if norm[0]==0:
            out.append((row.ix,'REFERENCE_MONOMORPHIC',1))
            used.add(row.ix)
            continue
        r2=(st@st[0])**2
        used.update(target[r2>=.1])
        out.append((row.ix,'LD_LEAD',int((r2>=.1).sum())))
    return pd.DataFrame(out,columns=['ix','locus_status','assigned_variant_count'])
def build():
    tab=pd.read_csv(work/'pair_qc.tsv',sep='\t')
    pairrows=[]
    allcand=[]
    for pair in tab.itertuples(index=False):
        rec=pair._asdict()
        name=work/str(pair.pair_id)
        baseline=name.with_suffix('.baseline.npy')
        if not baseline.exists():
            pairrows.append(dict(rec,record='PAIR',locus_status=pair.status_scan))
            continue
        b=np.load(baseline)
        h=name.with_suffix('.scoreout')
        p=pd.DataFrame({'ix':pd.Series(dtype='int64'),'placo_p':pd.Series(dtype=float)})
        if pair.status_scan=='SCANNED':
            if not h.exists():
                pairrows.append(dict(rec,record='PAIR',locus_status='SCORE_PENDING'))
                continue
            try:
                p=pd.read_csv(h,sep='\t',names=['ix','placo_p'])
            except pd.errors.EmptyDataError:
                pass
            p=p[p.placo_p.between(0,pair.pair_cutoff,inclusive='right')]
        joined=pd.DataFrame(dict(ix=np.union1d(p.ix.astype('int64').to_numpy(),b))).merge(p,how='left')
        joined['global_p']=np.minimum(1,joined.placo_p*.05/pair.global_cutoff)
        joined['pair_p']=np.minimum(1,joined.placo_p*.05/pair.pair_cutoff)
        ds=scan.load('AD_DENSE' if pair.disease=='AD_CLIN' else pair.disease)
        tr=scan.trait_data(pair.trait)
        x=joined.ix.to_numpy(int)
        joined=joined.assign(rs=ref.rs.to_numpy()[x],chrom=ch[x],pos=pos[x],complex_region=region[x],
            effect_allele=ref.a1.to_numpy()[x],other_allele=ref.a2.to_numpy()[x],
            disease_z=ds[x,2],trait_z=tr[x,2],disease_marginal_p=10.**-ds[x,3].astype(float),
            trait_marginal_p=10.**-tr[x,3].astype(float),
            direction=np.where(ds[x,2]*tr[x,2]>0,'CONCORDANT','DISCORDANT'))
        joined['dual_max_p']=joined[['disease_marginal_p','trait_marginal_p']].max(axis=1)
        joined['dual_gws']=joined.ix.isin(b)
        joined['evidence']=np.where(joined.global_p.le(.05),'PLACO_ACROSS44',np.where(joined.dual_gws,'DUAL_GWS','PLACO_WITHIN_PAIR'))
        leads=clump(joined) if len(joined) else pd.DataFrame(columns=['ix','locus_status','assigned_variant_count'])
        joined=joined.merge(leads,on='ix',how='left')
        joined['locus_status']=joined.locus_status.fillna('LD_MEMBER')
        joined=joined.assign(pair_id=pair.pair_id,route=pair.route,disease=pair.disease,trait=pair.trait,record='VARIANT')
        allcand.append(joined)
        pairrows.append(dict(rec,record='PAIR',locus_status=pair.status_scan,n_pair_variants=len(joined),
            n_global_variants=int(joined.global_p.le(.05).sum()),n_ld_leads=int((joined.locus_status=='LD_LEAD').sum())))
    a=pd.concat(allcand,ignore_index=True) if allcand else pd.DataFrame(columns=['record','ix'])
    a.to_csv(work/'candidates.tsv',sep='\t',index=False,na_rep='NA')
    pd.concat((pd.DataFrame(pairrows),a),ignore_index=True,sort=False).to_csv('SHARED_VARIANT_ATLAS.tsv',sep='\t',index=False,na_rep='NA')
    # Include every candidate allele and every disease/trait. rsIDs alone can be nonunique.
    all_ix=np.unique(a.ix.to_numpy(int))
    columns=[]
    for t in 'AD_CLIN PD ALS MS_EUR MIG EPI SCZ BIP MDD PTSD ADHD OCD AN ANX ASD CUD TS GlycA DHA Fluid Reaction TMA_exec PairsMemory'.split():
        dat=scan.load('AD_DENSE' if t=='AD_CLIN' else t)
        if t in ('GlycA','DHA'):dat=scan.trait_data(t)
        if dat is None and t=='AD_CLIN':dat=scan.load(t)
        v=np.full((len(all_ix),7),np.nan) if dat is None else dat[all_ix]
        covered=np.isfinite(v[:,2])
        status=np.where(covered,'COVERED_HM3_ONLY' if t=='MIG' else 'COVERED',
            'INPUT_UNAVAILABLE' if dat is None else 'NOT_COVERED')
        effect=np.where(v[:,2]>0,'+',np.where(v[:,2]<0,'-',np.where(covered,'0','NA')))
        columns.append(pd.DataFrame(dict(ix=all_ix,rs=ref.rs.to_numpy()[all_ix],chrom=ch[all_ix],pos=pos[all_ix],
            ref_effect_allele=ref.a1.to_numpy()[all_ix],other_allele=ref.a2.to_numpy()[all_ix],
            trait=t,beta=v[:,0],se=v[:,1],p=10.**-v[:,3].astype(float),z=v[:,2],n=v[:,4],
            eaf=v[:,5],info=v[:,6],direction=effect,coverage=status,
            formal_between_disease_comparison='NOT_CALIBRATED')))
    pd.concat(columns,ignore_index=True).to_csv('CROSS_DISEASE_EFFECT_MATRIX.tsv',sep='\t',index=False,na_rep='NA')
if __name__=='__main__':build()
