from pathlib import Path
import pandas as pd,numpy as np
from itertools import product
p=Path(__file__).parent
d=pd.read_table(p/'prenatal_matrix.tsv')
x=d[d.tissue=='forebrain'].copy()
x['route']=np.select([(x.start==108555214)&(x.end==108648314),(x.start==108606012)&(x.end==108648314),(x.start==108555214)&(x.end==108605910),x.end==108605910,x.start==108606012],['A','B','U','incoming_other','outgoing_other'],'else')
t=x.pivot_table(index=['study','age','specimen'],columns='route',values='counts',aggfunc='sum',fill_value=0).reset_index()
assert t.incoming_other.sum()==0 and (t.A>0).all()
t.to_csv(p/'forebrain.tsv',sep='\t',index=False)
rows=[]
for study,v in t.groupby('study'):
 v=v[v.age.isin([11.5,16.5])]
 a,b=[v[v.age==k]for k in (11.5,16.5)]
 print(study,v[['age','specimen','A','B','U']].to_string(index=False))
 for label,early,late in [('pooled',[a[['A','B','U']].sum()],[b[['A','B','U']].sum()]),('individual',list(a.itertuples()),list(b.itertuples()))]:
    for e,l in product(early,late):
        gap=l.B/l.A-e.B/e.A
        threshold=l.U/l.A/gap if gap>0 else np.inf
        rows.append([study,label,getattr(e,'specimen','pool'),getattr(l,'specimen','pool'),e.A,e.B,e.U,l.A,l.B,l.U,gap,threshold])
q=pd.DataFrame(rows,columns='study group early late Ae Be Ue Al Bl Ul BA_gap break_even'.split())
q.to_csv(p/'sensitivity.tsv',sep='\t',index=False)
print(q.query('group=="pooled"').to_string(index=False))
print(q.query('group=="individual"').groupby('study').break_even.describe())
