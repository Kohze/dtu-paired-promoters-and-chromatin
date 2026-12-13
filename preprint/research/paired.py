from pathlib import Path
import pandas as pd,numpy as np,hashlib,json
p=Path(__file__).parent
def read(n):return pd.read_table(p/n)
def rc(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
s=read('sources.tsv')
z=[]
for r in s.itertuples():
 f=p/'hits'/(r.file+'.tsv')
 t=json.loads(f.with_suffix('.json').read_bytes())
 assert t['n']==r.spots and t['md5']==r.md5 and hashlib.sha256(f.read_bytes()).hexdigest()==t['output']
 a=read(f)
 assert len(a)==t['hits']
 z.append(a)
t=pd.concat(z,ignore_index=True)
assert t.side.eq(t.mate.map({1:'-',2:'+'})).all()
m=read('signatures.tsv').set_index('label')
t['off']=np.where(t.mate.eq(1),80-t.position,t.position)
t['seq']=[r.read if r.side=='+' else rc(r.read) for r in t.itertuples()]
def span(row):
 x=row.off+10
 f=m.loc[row.label,'sequence']
 return min(next((j for j in range(1,min(100-x,x)+1) if row.seq[x-j:x+j]!=f[100-j:100+j]),min(100-x,x)+1)-1,50)
t['span']=t.apply(span,axis=1)
assert t.span.min()>=10
t=t.merge(s[['run','mate','age','sex']],on=['run','mate'],validate='m:1')
t.to_csv(p/'short_hits.tsv.gz',sep='\t',index=False)
rows=[];markers=[]
for flank in [10,12,16,20,25]:
 q=t[t.span>=flank]
 for r in s[s.mate==1].itertuples():
    a=q[q.run==r.run]
    ids={k:set(a[a.label==k].id)for k in 'ABUCVW'}
    rows.append([flank,r.run,r.age,r.sex,*[len(i)for i in ids.values()],len(ids['U']&ids['B']),len(ids['C']&ids['B'])])
    for k in ['C','U']:
        for rid in sorted(ids[k]&ids['B']):
            b=a[a.id==rid].set_index('mate')
            assert b.loc[1,'label']=='B' and b.loc[2,'label']==k
            length=101+100+b.loc[2,'off']-b.loc[1,'off']
            markers.append([flank,r.run,r.age,r.sex,rid,k,length,b.loc[2,'span'],b.loc[1,'span']])
f=pd.DataFrame(rows,columns='anchor run age sex A B U C V W UB CB'.split())
f.to_csv(p/'short_counts.tsv',sep='\t',index=False)
b=pd.DataFrame(markers,columns='anchor run age sex id marker length first_anchor second_anchor'.split())
b.to_csv(p/'paired_support.tsv',sep='\t',index=False)
print(f.groupby(['anchor','age'])[['A','B','U','C','V','W','UB','CB']].sum())
print(b[b.anchor==10].to_string(index=False))
print(t[t.span>=10].groupby(['label','mate']).size())
