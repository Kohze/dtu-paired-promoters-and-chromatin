from pathlib import Path
import numpy as np
import pandas as pd
p=Path(__file__).resolve().parent
x=pd.read_table(p/'evl_reads.tsv')
x['up']=(x.prior_junctions>0)&(x.start_offset<=-500)
x['local']=(x.prior_junctions==0)&(x.start_offset.abs()<=100)&x.local_tag
x['tag']=x.up&x.observed_start_tag
x['type']=x.population.str.split('::').str[4]
assert len(x)==697 and not x.duplicated(['library','cell','umi']).any()
assert (x.groupby(['library','cell']).type.nunique()==1).all()
def counts(by):
 return x.groupby(by).agg(total=('read','size'),up=('up','sum'),tag=('tag','sum'),local=('local','sum'))
c=counts(['library','cell'])
ref=pd.read_table(p/'cell_summary.tsv.gz').query('pair==1345 and arm=="b"').set_index(['library','cell']).sort_index()
assert c.index.equals(ref.index)
assert np.array_equal(c[['up','local','tag','total']].values,np.column_stack([ref.upstream_continuation+ref.upstream_with_start_tag,ref.local_start_supported,ref.upstream_with_start_tag,ref.sum(numeric_only=True,axis=1)-1345]))
counts(['library','type']).to_csv(p/'evl_classes.tsv',sep='\t')
print(counts('type'))
data=[]
for spec in [['library'],['library','type']]:
 rng=np.random.default_rng(128513)
 reps=50000
 null=np.zeros(reps,dtype=int)
 for group,q in x.groupby(spec):
    if not q.up.any() or not q.local.any():continue
    q=q.sort_values('cell')
    n=q.groupby('cell').size().values
    if n.max()==1:continue
    v=(q.up*1+q.local*2).values
    idx=n.cumsum()-n
    for i in range(0,reps,1000):
        r=rng.permuted(np.broadcast_to(v,(1000,len(v))),axis=1)
        null[i:i+1000]+=(np.bitwise_or.reduceat(r,idx,axis=1)==3).sum(axis=1)
 actual=((c.up>0)&(c.local>0)).sum()
 print(spec,actual,null.mean(),np.quantile(null,[.025,.975]),(1+(null<=actual).sum())/(1+reps))
 for i,k in enumerate(np.bincount(null)):data.append(['+'.join(spec),i,k,actual])
pd.DataFrame(data,columns='strata dual draws observed'.split()).to_csv(p/'evl_null.tsv',sep='\t',index=False)
q=counts(['library','type']).loc[(slice(None),['ExciteNeuron','InhibNeuron']),:].unstack()
print(q.dropna()[['total','up','local']])
print('all groups',x.previous_intron[x.up].value_counts().head())
