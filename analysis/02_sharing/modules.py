import numpy as np
orderpref=['Cortex_thick_L','Hippocampus_L','FA_genu','RF1','Platelet','Monocyte','BMI','SBP','FEV1','Grip','Healthspan','Fluid','DailyWalkingMinutes','WALK_PACE','Frailty','LDL_C','Glucose','DHA','HDL_C','GlycA']
def choose(a,idx,R,h2z,cap=None):
    def metric(a):
     j=[idx[x] for x in a]; g=R[:,j][:,:,j]; e=np.linalg.eigvalsh(g)
     return g,e
    def select(a,cap=None):
     q=sorted(a,key=lambda k:(orderpref.index(k) if k in orderpref else len(orderpref),-float(h2z[idx[k]]),k))
     kept=[];why={}
     for k in q:
      if cap is not None and len(kept)>=cap:why[k]='PER_SYSTEM_REPRESENTATIVE_LIMIT';continue
      if k=='INT_PCT' and ('Platelet' in a and 'INT_MPV' in a):
       why[k]='COMPOSITE_OF_COUNT_AND_VOLUME';continue
      p=kept+[k];g,e=metric(p)
      if np.max(np.abs(g[0]-np.eye(len(p))))>=.85:
       why[k]='ABS_RG_GE_0.85';continue
      if e[0,0]<.06 or min(e[:,0])<.025 or e[0,-1]/e[0,0]>100:
       why[k]='AUXILIARY_EIGEN_OR_CONDITION_GATE';continue
      kept.append(k);why[k]='KEPT'
     return kept,why
    return select(a,cap)
