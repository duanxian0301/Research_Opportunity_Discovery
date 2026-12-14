import pandas as pd
from pathlib import Path
def annotate(look,root):
    cre=pd.read_csv(root/'adult_bcCREs.bed',sep='\t',header=None,names=['chrom','start','end','ccre_token','encode_ccre','element_class'])
    res=[]
    for r in look.itertuples(index=False):
        hits=cre[(cre.chrom=='chr'+str(r.chrom))&(cre.start<=r.pos-1)&(cre.end>r.pos-1)]
        if hits.empty:
            h=[dict(encode_ccre='NO_HIT',element_class='NA')]
        else:
            h=hits.to_dict('records')
        for q in h:
            res.append(dict(record='HUMAN_ADULT_BRAIN_SCATAC_ELEMENT_LOOKUP',tested_rs=r.rs,chrom38=r.chrom,pos38=r.pos,
                element=q['encode_ccre'],tier=q['element_class'],source='https://brainscope.gersteinlab.org/integrative_files.html',
                statistical_scope='GRCh38 point interval overlap with adult brain cCREs; no variant-to-gene attribution'))
    for bed in sorted(root.glob('*.PeakCalls.bed')):
        x=pd.read_csv(bed,sep='	',header=None,usecols=[0,1,2],names=['chr','lo','hi'])
        for r in look.itertuples(index=False):
            row=x[(x.chr=='chr'+str(r.chrom))&(x.lo<=r.pos-1)&(x.hi>r.pos-1)]
            res.append(dict(record='CELL_TYPE_SCATAC_PEAK_LOOKUP',tested_rs=r.rs,chrom38=r.chrom,pos38=r.pos,
                cell_type=bed.name.split('.')[0],peak_count=len(row),source='https://brainscope.gersteinlab.org/output-ATAC-merge-peak.html',
                statistical_scope='Exact GRCh38 peak overlap. No per-cell causal gene or disease inference.'))
    return res
