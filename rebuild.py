"""Extract unrounded figure inputs and one tab-separated file per supplementary table."""
import openpyxl as xl,sys,json,csv,subprocess,os
from pathlib import Path
source=Path(sys.argv[1]).resolve()
os.chdir(Path(__file__).resolve().parent)
for p in ['work','01_MAIN_FIGURES','02_SUPPLEMENTARY_FIGURES','03_EDITABLE_VECTOR','results/tables']:Path(p).mkdir(exist_ok=True,parents=True)
def save(p,values):
 with open(p,'w',newline='',encoding='utf8') as f:csv.writer(f,delimiter='\t').writerows(values)
a=[[]]
for s in xl.load_workbook(source/'Supplementary_Tables.xlsx',read_only=True,data_only=True).worksheets:
 t=list(s.values)[3:];a.append(t);save('results/tables/'+s.title.split()[0]+'.tsv',t)
assert len(a)==14 and sum(len(t)-1 for t in a[1:])==3978
assert '65311251' in a[1][16][4]
Path('work/tables.json').write_text(json.dumps(a),encoding='utf8')
b=xl.load_workbook(source/'Source_Data.xlsx',read_only=True,data_only=True)
for title,name,start in [('Fig 4b weights','Figure4b_weights',3),('Fig 6b chr8','Figure6b_chr8_GRCh37',0),('Fig 6c chr4','Figure6c_chr4_GRCh37',0)]:
 save('work/'+name+'.tsv',list(b[title].values)[start:])
Path('work/tri.json').write_text(json.dumps([dict(conditional_triple_shared=r[3]) for r in list(b['Fig 6c priors'].values)[4:]]))
for script in ['design','overview','contrasts','metabolic','regional','supp','render_tiff']:
 subprocess.run([sys.executable if script=='render_tiff' else sys.argv[2],'figures/'+script+'.py'],check=True)
