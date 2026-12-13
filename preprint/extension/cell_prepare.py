from pathlib import Path
import pandas as pd
import json, hashlib
p=Path(__file__).resolve().parent
a=p.parent/'sensitivity/inputs'
def read(f):return pd.read_table(f)
cat=read(p/'cell_edges.tsv').set_index('pair')
rc=read(a/'m39_frozen_arm_specificity.tsv.gz').query('side=="first"')
g=rc[rc.pair.isin(cat.index)].copy()
g['alt']=g.internal_or_opposite_role.gt(0)
assert len(g)==146 and (g.groupby('pair').alt.sum()==1).all()
assert (cat.a_end<cat.b_end).all()
x=g[g.alt].set_index('pair')
g['downstream']=g.pair.map(x.arm.eq('b')==x.strand.eq('+'))
assert (g.downstream.sum()==114)
g[['pair','name','arm','alt','downstream']].to_csv(p/'cell_roles.tsv',sep='\t',index=False)
q=read(a/'longread_junction_origin_counts.tsv.gz')
t=q[q.pair.isin(cat.index)&q.arm.isin(['a','b'])].groupby(['library','pair','arm','origin']).molecules.sum().unstack(fill_value=0)
t['total']=t.sum(axis=1)
t['both']=t.upstream_continuation+t.upstream_with_start_tag
t[['total','both','upstream_with_start_tag','local_start_supported']].reset_index().to_csv(p/'cell_expected.tsv',sep='\t',index=False)
jobs=read(p/'cell_sources.tsv')
acc=[]
for row in jobs.itertuples():
 f=p/'cells'/(row.library+'.tsv.gz')
 j=json.loads((p/'cells'/(row.library+'.json')).read_bytes())
 assert j['output']==hashlib.sha256(f.read_bytes()).hexdigest() and j['source_sha256']==row.sha256 and j['reads']==row.reads
 x=read(f)
 assert x.cell.notna().all()
 acc.append(x)
u=pd.concat(acc,ignore_index=True)
g=u.pivot_table(index=['library','pair','cell','arm'],columns='origin',values='molecules',aggfunc='sum',fill_value=0).reset_index()
g.to_csv(p/'cell_summary.tsv.gz',sep='\t',index=False)
print(g.shape,len(u),g.library.nunique())

