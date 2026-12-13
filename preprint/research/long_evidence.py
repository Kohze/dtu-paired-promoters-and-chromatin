from pathlib import Path
import pandas as pd,numpy as np,re,sys,gzip,json,hashlib
from collections import defaultdict,Counter
from scan import rc
p=Path(__file__).parent
def read(n):return pd.read_table(p/n)
def put(x,n):x.to_csv(p/n,index=False,sep='\t')
audit=read('long_audit.tsv')
dup=audit.set_index('run').loc[['SRR24230457','SRR29089093']]
for col in ['records','bases','ordered_hash','multiset_hash']:print(col,dup[col].nunique())
assert dup.ordered_hash.nunique()==1
t=read('panel.tsv')
roles=read('cell_roles.tsv')
look={(v.chrom,v.start,v.end):v for v in t.itertuples()}
assert len(look)==146
m=read('signatures.tsv').set_index('label')
def asig(s,label,at):
 ref=m.loc[label,'sequence']
 for n in range(1,101):
    if at-n<0 or at+n>len(s) or s[at-n:at+n]!=ref[100-n:100+n]:return n-1
 return 100
def tags(s):
 z=re.search('GGTATCAACGCAGAGTAC([ACGT]{20})T{10,}',rc(s)[:100])
 return z[1] if z else ''
def edges(pos,cigar):
 # Coordinates are one-based inclusive introns, q is the query offset at the splice.
 q=0;events=[]
 for j,g in re.findall(r'(\d+)([MIDNSHP=X])',cigar):
    n=int(j)
    if g=='N':events.append((pos,pos+n-1,q))
    if g in 'MDN=X':pos+=n
    if g in 'MIS=X':q+=n
 return events,pos-1
aa=[];ev=[];seen=set();supp=set();brefs=set()
with gzip.open(p/'fetal.sam.gz','rt') as f:
 for l in f:
    if l.startswith('@'):continue
    z=l.rstrip().split('\t')
    key=z[0];flag=int(z[1]);chrom=z[2];start=int(z[3]);mapq=int(z[4]);cigar=z[5];seq=z[9]
    run=key.split('.')[0]
    if flag&2048:supp.add(key)
    if flag&2304:continue
    assert key not in seen;seen.add(key)
    if run in ['SRR29089092','SRR29089093']:
        for x in (seq,rc(seq)):
            if m.loc['B','core'] in x:brefs.add(key)
    if flag&4:continue
    introns,end=edges(start,cigar)
    for i,(l,r,q) in enumerate(introns):
        v=look.get((chrom,l,r))
        if v is None:continue
        pos=start if v.strand=='+' else end
        delta=(pos-v.site)*(1 if v.strand=='+' else -1)
        ix=i if v.strand=='+' else len(introns)-i-1
        upstream=ix>0 and delta<=-500
        near=ix==0 and abs(delta)<=100
        s=seq if v.strand=='+' else rc(seq)
        off=q if v.strand=='+' else len(seq)-q
        strong=s[off-10:off+10]==v.core
        aa.append([run,key,v.pair,v.gene,v.arm,mapq,ix,delta,upstream,near,strong])
        if v.gene!='Evl':continue
        prev=introns[i-1] if i>0 else None
        a1=asig(seq,v.arm.upper(),q)
        bridge=prev is not None and prev[:2]==(108555214,108605910)
        a2=asig(seq,'U',prev[2]) if bridge else 0
        contig=max(asig(seq,'C',u) for u in range(q-105,q-96)) if q>105 else 0
        ev.append([run,key,v.arm,mapq,start,end,delta,ix,bridge,contig,a1,a2,prev[0] if prev else '',prev[1]if prev else '',tags(seq),len(seq),cigar])
assert len(seen)==audit.candidates.sum()
g=pd.DataFrame(aa,columns='run read pair gene arm mapq preceding offset upstream near exact'.split())
h=pd.DataFrame(ev,columns='run read arm mapq start end offset preceding bridge contiguous_anchor target_anchor upstream_anchor prior_start prior_end tag length cigar'.split())
for y in [g,h]:y['split']=y.read.isin(supp)
put(g,'mapped_panel.tsv.gz');put(h,'mapped_evl.tsv')
print('B exact absent from primary B alignments',brefs-set(h.query("arm=='b'").read))
print(h.groupby(['run','arm']).size())
q=h.query("arm=='b' and run in ['SRR29089092','SRR29089093'] and mapq>=30 and not split").copy()
q['route']=np.select([q.bridge&q.upstream_anchor.ge(10),q.contiguous_anchor.ge(10)&q.preceding.eq(0)],['upstream','continuous'],'other')
put(q,'evl_prenatal.tsv')
print(q.groupby(['run','route']).agg(n=('read','size'),tagged=('tag',lambda x:(x!='').sum()),tags=('tag',lambda x:len(set(x)-{''})),min_pos=('offset','min'),max_pos=('offset','max'),near=('offset',lambda x:(abs(x)<=100).sum()),exact=('target_anchor',lambda x:(x>=10).sum())))
print('all B records',h[h.arm=='b'].groupby(['run','split',h.mapq.ge(30)]).size())
t=g.query("run in ['SRR29089092','SRR29089093'] and mapq>=30 and not split and exact").copy()
t=t[~t.duplicated(['read','pair'],keep=False)].merge(roles,on=['pair','arm'],validate='m:1')
r=[]
for run,x in t.groupby('run'):
 v=x.groupby(['pair','gene','alt']).upstream.agg(['sum','size','mean']).unstack().dropna()
 for a in v.index:
    r.append([run,*a,*v.loc[a].values])
 print(run,len(v),v['mean'].mean(),(v['mean'][True]-v['mean'][False]).apply(np.sign).value_counts())
put(pd.DataFrame(r,columns='run pair gene ex_up alt_up ex_n alt_n ex_rate alt_rate'.split()),'prenatal_pairs.tsv')
