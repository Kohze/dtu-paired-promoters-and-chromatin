"""Conditional distribution of dual-origin Evl barcodes given resolved molecule counts."""
from pathlib import Path
import numpy as np,pandas as pd
from itertools import combinations
from math import comb
from collections import defaultdict, Counter
p=Path(__file__).resolve().parent
x=pd.read_table(p/'evl_reads.tsv')
x['up']=(x.prior_junctions>0)&(x.start_offset<=-500)
x['local']=(x.prior_junctions==0)&(x.start_offset.abs()<=100)&x.local_tag
x['type']=x.population.str.split('::').str[4]
def near(u,v):
 assert len(u)==len(v)==12
 return sum(a!=b for a,b in zip(u,v))<=1 or any(u[k:]==v[:-k] or v[k:]==u[:-k] for k in (1,2))
groups=x.groupby(['library','cell'])
x['related']=groups.umi.transform(lambda a:any(near(u,v) for u,v in combinations(a,2)))
x['multiple']=groups.umi.transform('size')>1
print(x.groupby(['multiple','related']).agg({'cell':'size','up':'sum','local':'sum'}))
x[x.related].to_csv(p/'evl_flagged.tsv',index=False,sep='\t')
def prob(q):
 # Each configuration at depth h has choose(h,i) ways of assigning i upstream molecules.
 n=int(q.up.sum())
 if n==0 or n==len(q):return [1.]
 w=Counter({(0,0):1})
 for h in q.groupby('cell').size():
    r=Counter()
    for (a,b),m in w.items():
        for i in range(min(n-a,h)+1):r[a+i,b+int(0<i<h)]+=m*comb(h,i)
    w=r
 assert sum(v for (k,j),v in w.items() if k==n)==comb(len(q),n)
 return [w[n,j]/comb(len(q),n) for j in range(1+max(b for a,b in w if a==n))]
rows=[];dist=[]
for label,q in [('all',x),('tag',x[(~x.up)|x.observed_start_tag]),('filtered',x[~x.related]),('noVIS',x[~x.library.str.contains('VIS')]),('VIS',x[x.library.str.contains('VIS')])]:
 q=q[q.up|q.local]
 c=q.groupby(['library','cell']).agg(n=('umi','size'),up=('up','sum'),loc=('local','sum'))
 q=q.copy()
 q['depth']=q.groupby(['library','cell']).umi.transform('size')
 q['repeated']=q.depth>1
 for field in ['library','type','population','repeated','depth']:
    f=['library'] if field=='library' else (['library','population',field] if field in ['depth','repeated'] else ['library',field])
    cdf=np.array([1.])
    for key,v in q.groupby(f):cdf=np.convolve(cdf,prob(v))
    assert np.isclose(cdf.sum(),1)
    j=int(((c.up>0)&(c['loc']>0)).sum())
    rows.append([label,field,len(q),int(q.up.sum()),len(c),int((c.n>1).sum()),j,np.arange(len(cdf))@cdf,cdf[:j+1].sum()])
    for k,v in enumerate(cdf):dist.append([label,field,k,v])
z=pd.DataFrame(rows,columns='analysis strata resolved upstream barcodes eligible observed expected lower_tail'.split())
print(z.round(5).to_string(index=False))
z.to_csv(p/'evl_exact.tsv',sep='\t',index=False)
pd.DataFrame(dist,columns='analysis strata dual probability'.split()).to_csv(p/'evl_distribution.tsv',sep='\t',index=False)

