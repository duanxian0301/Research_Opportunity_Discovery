from pathlib import Path
from zipfile import ZipFile
import numpy as np,pandas as pd
from scipy.stats import false_discovery_control
root=Path('work/cell')
mq=pd.read_csv('work/molecular/design.tsv',sep='\t',low_memory=False)
background=ZipFile(root/'rna_single_nuclei_cell_type.tsv.zip')
with background.open(background.namelist()[0]) as inp:exp=pd.read_csv(inp,sep='\t')
exp['percentile_all_detected_expression']=exp.groupby('Cell type')['nCPM'].transform(
    lambda x:x.where(x>0).rank(pct=True,method='average'))
named=['HTR6','TSNARE1','SLC39A8','LINC00222','DDX21','STX4']
g=set(mq.gene.dropna())|set(exp.loc[exp['Gene name'].isin(named),'Gene'])
panel=exp[exp.Gene.isin(g)].copy()
symbol=set(panel['Gene name'].dropna())|set(named)
panel['tau_cell_specificity']=panel.groupby('Gene')['nCPM'].transform(
    lambda v:float((1-v/v.max()).sum()/(len(v)-1)) if len(v)>1 and v.max()>0 else np.nan)
c=panel.rename(columns={'Gene':'gene','Gene name':'symbol','Cell type':'cell_type','nCPM':'expr_nCPM'})
c['record']='CELL_TYPE_EXPRESSION'
c['source']='https://www.proteinatlas.org/humanproteome/brain/cell+type/data'
c['statistical_scope']='Siletti pooled expression; per-cell-type ranks among all detected genes. No donor expression inference.'
c.to_csv('work/cell/expression.tsv',sep='\t',index=False)
