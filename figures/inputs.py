from pathlib import Path
import json, csv, re, hashlib, os
from collections import Counter,defaultdict
base=Path(__file__).resolve().parents[1]
os.chdir(base)
original=base
def tsv(file):
 with open(file,encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
def write(file,records):
 with open(file,'w',encoding='utf8',newline='') as f:
  out=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in records for k in r)),delimiter='\t')
  out.writeheader();out.writerows(records)
cache=original/'work/tables.json'
assert cache.is_file()
tables=json.loads(cache.read_text(encoding='utf8'))
H=[t[0] if t else [] for t in tables]
S=[t[1:] for t in tables]
for i in range(1,14):
 S[i]=[r+[None]*(len(H[i])-len(r)) for r in S[i] if r and r[0]]
D=[r[3] for r in S[1][:17]]
F=['MDD','PTSD','ADHD','SCZ']
C=['AN','OCD','BIP','SCZ']
