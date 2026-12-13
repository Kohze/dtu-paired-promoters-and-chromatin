from pathlib import Path
import pandas as pd,sys,hashlib
from isal import igzip
p=Path(__file__).parent
rows=[];sources=[]
for study,where in zip(['SRP110806','ERP108893'],sys.argv[1:]):
 base=Path(where)
 def load(name):
    z=(base/(name+'.gz')).read_bytes()
    sources.append([study,name,len(z),hashlib.sha256(z).hexdigest()])
    return igzip.decompress(z)
 ids=list(map(int,load('ID').splitlines()[1:]))
 junc={}
 for j,record in enumerate(load('RR').splitlines()):
    if not record.startswith(b'chr12\t'):continue
    _,a,b,_,strand,*_=record.split(b'\t')
    if strand!=b'+':continue
    a,b=int(a),int(b)
    if 108605700<=b<=108606011 or 108605700<=a<=108606050 or (a,b)==(108555214,108648314):
        junc[(a,b)]=j
 mm=load('MM')
 t=pd.read_table(p/'prenatal_matrix.tsv')
 t=t[t.study==study]
 assert set(zip(t.start,t.end))==set(junc)
 vals={}
 for (a,b),j in junc.items():
    key=('\n'+str(j)+'\t').encode()
    off=mm.find(key)
    while off!=-1:
        _,c,x=mm[off+1:mm.index(b'\n',off+1)].split()
        k=a,b,ids[int(c)-1]
        vals[k]=vals.get(k,0)+int(x)
        off=mm.find(key,off+1)
 for z in t.itertuples():assert vals.get((z.start,z.end,z.rail_id),0)==z.counts
 print(study,len(t),'values matched',flush=True)
assert len(sources)==6
pd.DataFrame(sources,columns='study file bytes sha256'.split()).to_csv(p/'matrix_sources.tsv',index=False,sep='\t')
