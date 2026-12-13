from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
p=Path(__file__).resolve().parent
def read(n):return pd.read_table(p/n)
def put(f,n):f.to_csv(p/n,sep='\t',index=False)
roles=read('cell_roles.tsv')
g=read('cell_summary.tsv.gz')
assert g.library.nunique()==22 and g.pair.nunique()==73
g=g.merge(roles[['pair','name','arm','alt','downstream']],on=['pair','arm'],validate='m:1')
g['region']=g.library.str.split('_').str[3]
g['age']=g.library.str.split('_').str[0]
g['mouse']=g.library.str.extract('^(P[0-9]+_SC_M[0-9]+)')
g['both']=g.upstream_with_start_tag+g.upstream_continuation
g['total']=g.both+g.local_start_supported+g.unresolved+g.preceded_but_within_margin
obs=g.groupby(['library','pair','arm'])[['total','both','upstream_with_start_tag','local_start_supported']].sum().sort_index()
ref=read('cell_expected.tsv').set_index(['library','pair','arm']).sort_index()
pd.testing.assert_frame_equal(obs,ref,check_dtype=False)
r=[];details=[];rng=np.random.default_rng(20261212)
for unit,levels in [('library',[1,5,10,20]),('cell',[1,2,3,5])]:
 key=['pair','library','region','age','mouse','downstream']+(['cell'] if unit=='cell' else [])
 t=g.groupby(key+['alt'])[['total','both','upstream_with_start_tag','local_start_supported']].sum().reset_index()
 for d in levels:
    q=t[t.total>=d].copy()
    for col in ['both','upstream_with_start_tag','local_start_supported']:
        q['probability']=hypergeom.sf(0,q.total,q[col],d)
        a=q.pivot(index=key,columns='alt',values='probability').dropna().rename(columns={True:'alternative',False:'exclusive'}).reset_index()
        a['difference']=a.alternative-a.exclusive
        for label,b in [('all',a),('VIS',a[a.region=='VIS']),('nonVIS',a[a.region!='VIS']),('upstream',a[~a.downstream]),('downstream',a[a.downstream])]:
            if b.empty:continue
            av=b.groupby(['pair','library'])[['alternative','exclusive','difference']].mean().groupby('pair').mean()
            v=av.difference.to_numpy()
            if label=='all':
                bs=v[rng.integers(len(v),size=(3000,len(v)))].mean(axis=1)
                low,high=np.quantile(bs,[.025,.975])
                details.append(av.reset_index().assign(unit=unit,depth=d,measure=col))
            else:low=high=np.nan
            r.append([unit,d,col,label,len(b),len(av),b.library.nunique(),b.mouse.nunique(),av.alternative.mean(),av.exclusive.mean(),v.mean(),low,high,sum(v>0),sum(v<0),sum(v==0)])
        if d==1 and unit=='cell' and col=='both':
            put(a,'cell_matched.tsv.gz')
            ev=a.query('pair==1345')
            print('Evl A+B cells',len(ev),'with B upstream',int(ev.alternative.gt(0).sum()))
d=pd.DataFrame(r,columns='unit depth measure group sets genes libraries age_mouse alternative exclusive difference lo hi positive negative tied'.split())
put(d,'cell_stats.tsv')
put(pd.concat(details),'per_gene.tsv')
print(d.query('group=="all" and depth in [1,5] and measure!="local_start_supported" or (unit=="cell" and measure=="both" and depth==1)').round(5).to_string(index=False))
z=g.query('name=="Evl" and arm=="b"')
assert z.total.sum()==697 and z.both.sum()==54 and z.local_start_supported.sum()==458
b=z[(z.both>0)&(z.local_start_supported>0)]
print('EVL',len(z),len(b),b.library.nunique(),(b.upstream_with_start_tag>0).sum())
put(b,'evl_dual_origin.tsv')

