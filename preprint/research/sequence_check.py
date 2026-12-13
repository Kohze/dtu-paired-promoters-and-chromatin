from pathlib import Path
import pandas as pd,numpy as np,gzip,hashlib
from scan import rc
p=Path(__file__).parent
def read(n):return pd.read_table(p/n)
def put(x,n):x.to_csv(p/n,index=False,sep='\t')
mask=read('signatures.tsv').set_index('label')
s=mask.sequence
j=s['U'][95:]+s['B'][99:]
assert j[0:12]=='ATGAGCATCTGA' and j[20:23]=='ATG' and j[77:80]=='TAG' and j[83:86]=='ATG'
seq=read('start_models.tsv').set_index('model')
for name in ['Evl-208','Evl-209']:assert seq.loc[name,'prefix'][-92:]==j[:92]
for name in ['Evl-203','Evl-208','Evl-209','Evl-210','Evl-211','Evl-212']:assert seq.loc[name,'prefix'][-72:]==j[20:92]
t=read('evl_caps.tsv').set_index(['age','rep'])
t.columns=t.columns.astype(int)
rows=[]
for h in (50,100):
 v=t.loc[:,108605766-h:108605766+h]
 for k in [108605756,108605764]:
    for (age,rep),row in v.iterrows():
        rows.append([h,k,age,rep,row.loc[:k].sum(),row.sum()])
d=pd.DataFrame(rows,columns='radius AUG age replicate includes_AUG tags'.split())
put(d,'caps_by_position.tsv')
print(d.groupby(['radius','AUG'])[['includes_AUG','tags']].sum())
q=read('evl_prenatal.tsv')
raw=[]
for run in ['SRR29089092','SRR29089093']:
 with gzip.open(p/'long'/(run+'.fa.gz'),'rt') as f:
    for head in f:
        y=f.readline().strip()
        for v in [y,rc(y)]:
            if mask.loc['B','core'] not in v:continue
            u=v.find(mask.loc['U','core']);c=v.find(mask.loc['C','core']);b=v.find(mask.loc['B','core'])
            raw.append([run,head[1:].strip(),u,c,b,v[b+10-106:b+10]==j[:106],v[b+10-86:b+10]==j[20:106],hashlib.sha256(v.encode()).hexdigest()])
z=pd.DataFrame(raw,columns='run read upstream continuous B includes_three includes_nineteen sha'.split())
assert z.read.is_unique
z=z.merge(q[['read','route','tag','offset']],on='read',how='left',validate='1:1')
print(z.groupby(['run','route'],dropna=False).agg(n=('read','size'),intact3=('includes_three','sum'),intact19=('includes_nineteen','sum'),exact_tags=('tag','nunique')).to_string())
print(z.groupby('run').size())
put(z,'unaligned_check.tsv')
for r in z.itertuples():
 if r.route=='upstream':assert r.upstream>=0 and abs(r.B-r.upstream-101)<6
 if r.route=='continuous':assert r.continuous>=0 and abs(r.B-r.continuous-101)<6


