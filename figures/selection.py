from inputs import *
mods=['Representative brain imaging','Nonredundant white-matter traits','Full immune traits','Nonredundant blood-cell traits','Nonredundant metabolic traits','Full organ-function traits','Full physical-function traits','Full cognitive tasks','Representative peripheral physiology','Representative combined systems']
examples={mods[6]:F,mods[7]:['AN','BIP','ADHD','AD_CLIN','ALS'],mods[8]:['ADHD','PTSD','ALS'],mods[9]:['AD_CLIN','ALS','ADHD']}
A=[r for r in S[3] if r[4] in mods]
for m in mods:
 a=[r for r in A if r[4]==m]
 assert len(a)==17 and len(set(r[6] for r in a if r[1].startswith("Strict")))==1,m
B=[r for r in S[3] if r[1].startswith("Strict") and r[7]>1]
E=[r for r in S[3] if r[3] in examples.get(r[4],[])]
assert len(B)==204 and len(E)==15 and all(r[11] is not None for r in E)
isver=lambda x:x[5] in ('Matched primary disorder GWAS','Alternative disorder GWAS')
phys=['Bmi','Grip','Walk pace','Three-trait substitution excluding Fried','Atkins frailty index substitution']
cog=['Observed FIS1 substitution','Neale visual memory substitution','Genes & Cognition TMA substitution','All three task substitutions']
