from pathlib import Path
import pandas as pd,numpy as np
from itertools import combinations,product
p=Path(__file__).parent
d=pd.read_table(p/'short_counts.tsv')
s=[]
for flank,g in d.groupby('anchor'):
 g=g.sort_values(['sex','age','run']).reset_index()
 for n,r in [('C','U'),('B','A'),('U','A'),('C','A')]:
    v=g[n]/(g[n]+g[r])
    if not v.notna().all():
        s.append([flank,n,r,v.notna().sum()]+[np.nan]*8);continue
    ix=g.age==14.5
    def diff(a):return v[a].mean()-v[~a].mean()
    z=diff(ix)
    null=[diff(np.isin(np.arange(12),i+j))for i,j in product(combinations(range(6),3),combinations(range(6,12),3))]
    drops=[]
    for ids in product(range(3),range(3,6),range(6,9),range(9,12)):
        h=v.drop(index=list(ids))
        drops.append(h[ix].mean()-h[~ix].mean())
    s.append([flank,n,r,len(v),v[~ix].mean(),v[ix].mean(),z,sum(abs(t)>=abs(z)-1e-12 for t in null),min(drops),max(drops),v.iloc[3:6].mean()-v.iloc[:3].mean(),v.iloc[9:].mean()-v.iloc[6:9].mean()])
u=pd.DataFrame(s,columns='anchor numerator other complete early late change extreme min_drop max_drop female male'.split())
u.to_csv(p/'short_ages.tsv',sep='\t',index=False)
print(u.round(4).to_string(index=False))
