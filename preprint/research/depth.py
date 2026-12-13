from pathlib import Path
import pandas as pd,numpy as np
p=Path(__file__).parent
def read(n):return pd.read_table(p/n)
d=read('prenatal_pairs.tsv').merge(read('cell_roles.tsv').query('alt')[['pair','downstream']],on='pair',validate='m:1')
q=read('evl_prenatal.tsv')
q=q[q.target_anchor>=10].copy()
q['endpoints']=list(zip(q.start,q.end))
k=q.groupby(['run','route']).agg(reads=('read','size'),starts=('start','nunique'),ends=('end','nunique'),positions=('endpoints','nunique'),tags=('tag','nunique'))
print(k);k.to_csv(p/'endpoint_check.tsv',sep='\t')
r=[]
for run,v in d.groupby('run'):
 for grp,x in [('all',v),('no_Evl',v[v.gene!='Evl']),('depth5',v[(v.ex_n>=5)&(v.alt_n>=5)]),('upstream',v[~v.downstream]),('downstream',v[v.downstream])]:
    a=x.alt_rate-x.ex_rate
    r.append([run,grp,len(x),x.alt_rate.mean(),x.ex_rate.mean(),a.mean(),(a>0).sum(),(a<0).sum(),(a==0).sum()])
h=pd.DataFrame(r,columns='run group genes alternative exclusive difference higher lower tied'.split())
h.to_csv(p/'depth_check.tsv',sep='\t',index=False)
print(h.round(4).to_string(index=False))
z=read('unaligned_check.tsv').dropna(subset=['route'])
assert set(q.read)==set(z.read)
print(z.groupby('route')[['includes_three','includes_nineteen']].sum())
print(z.groupby('route').sha.nunique())
print(read('short_counts.tsv').query('anchor==10').groupby('age')[['A','B','U','C']].sum())
