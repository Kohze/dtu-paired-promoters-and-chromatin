from pathlib import Path
import pandas as pd,numpy as np,io,hashlib
from isal import igzip
p=Path(__file__).resolve().parent
base=p/'raw'
a=p
def read(q):return pd.read_table(q)
rows=[]
for study,src in [('SRP110806','SRP110806'),('ERP108893','ERP108893')]:
 q=base/src
 meta=read(a/(study+'_junction_samples.tsv'));ids=read(q/'ID.gz')
 rr=pd.read_table(io.BytesIO(igzip.decompress((q/'RR.gz').read_bytes())),usecols=['chromosome','strand','start','end'])
 valid=rr[(rr.chromosome=='chr12')&(rr.strand=='+')&((rr.end.between(108605700,108606011))|(rr.start.between(108605700,108606050))|((rr.start==108555214)&(rr.end==108648314)))]
 print(study,len(valid),len(meta),flush=True)
 x=igzip.decompress((q/'MM.gz').read_bytes())
 f=io.BytesIO(x);line=f.readline()
 while line.startswith(b'%'):line=f.readline()
 nr,nc,entries=map(int,line.split())
 assert (nr,nc)==(len(rr),len(ids))
 data=pd.read_csv(f,sep=r'\s+',header=None,dtype=np.int32).values
 assert len(data)==entries
 t=data[np.isin(data[:,0],valid.index+1)]
 totals=np.zeros((len(valid),len(ids)),dtype=int)
 np.add.at(totals,(valid.index.get_indexer(t[:,0]-1),t[:,1]-1),t[:,2])
 for s in meta.itertuples():
    k=ids.index[ids.rail_id==s.rail_id][0]
    for j,r in enumerate(valid.itertuples()):rows.append([study,s.rail_id,s.sample_acc,s.age,s.tissue,r.start,r.end,totals[j,k]])
 del data,x,f,t
df=pd.DataFrame(rows,columns='study rail_id specimen age tissue start end counts'.split())
df.to_csv(p/'prenatal_matrix.tsv',sep='\t',index=False)
print(df.query('tissue=="forebrain"').groupby(['study','start','end']).counts.sum().to_string())
print(df.query('tissue=="forebrain" and (end==108605910 or end==108648314)').pivot_table(index=['study','age'],columns=['start','end'],values='counts',aggfunc='sum'))

