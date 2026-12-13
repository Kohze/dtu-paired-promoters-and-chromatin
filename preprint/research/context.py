from pathlib import Path
import pandas as pd,sys,re
from pyliftover import LiftOver
p=Path(__file__).parent
q=pd.read_table(p/'evl_m39.gtf',header=None)
q['name']=q[8].str.extract('transcript_name "([^"]+)"')
q['tx']=q[8].str.extract('transcript_id "([^"]+)"')
fa=Path(sys.argv[1])
idx={v[0]:list(map(int,v[1:])) for v in (l.split() for l in Path(str(fa)+'.fai').read_text().splitlines())}
f=fa.open('rb')
def dna(c,l,r):
 n,offset,width,line=idx[c]
 f.seek(offset+(l-1)//width*line+(l-1)%width)
 return f.read(r-l+10).replace(b'\n',b'')[:r-l+1].decode().upper()
base=Path(sys.argv[2])
fw=LiftOver(str(base/'mm39ToMm10.over.chain.gz'));back=LiftOver(str(base/'mm10ToMm39.over.chain.gz'))
def pos(k):
 h=fw.convert_coordinate('chr12',k-1)
 assert len(h)==1 and h[0][0]=='chr12' and h[0][2]=='+'
 v=back.convert_coordinate('chr12',h[0][1])
 assert len(v)==1 and v[0][:3]==('chr12',k-1,'+')
 return h[0][1]+1
r=[];orfs=[]
for n,g in q.groupby('name'):
 if g[2].eq('start_codon').sum()!=1:continue
 st=pos(g[g[2]=='start_codon'].iloc[0,3])
 if st not in [108555209,108605989]:continue
 blocks=[];mapped=[];coords=[]
 for l,u in g[g[2]=='exon'][[3,4]].values:
    x,y=pos(l),pos(u)
    if x>108648315:break
    assert y-x==u-l
    b=dna('chr12',x,y)
    assert len(b)==y-x+1
    blocks.append(b);mapped.append(f'{x}-{y}');coords.extend(range(x,y+1))
 seq=''.join(blocks)
 offset=coords.index(st)
 assert seq[offset:offset+3]=='ATG'
 r.append([n,g.tx.iloc[0],st,offset,','.join(mapped),seq[:offset+9]])
 for o in re.finditer('ATG',seq[:offset]):
    a=o.start();end=next((k for k in range(a+3,len(seq)-2,3)if seq[k:k+3]in ['TAA','TAG','TGA']),None)
    orfs.append([n,coords[a],a-offset,seq[a-3:a+4],(end-a)//3 if end else None,offset-end-3 if end else None,seq[a:end+3]if end else ''])
t=pd.DataFrame(r,columns='model transcript start main_offset blocks prefix'.split())
t.to_csv(p/'start_models.tsv',sep='\t',index=False)
v=pd.DataFrame(orfs,columns='model AUG position context codons gap sequence'.split())
v.to_csv(p/'upstream_starts.tsv',sep='\t',index=False)
print(t[['model','start','blocks']].to_string(index=False))
print(v.iloc[:,:6].to_string(index=False))
