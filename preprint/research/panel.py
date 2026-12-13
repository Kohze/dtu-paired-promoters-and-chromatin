from pathlib import Path
import pandas as pd,sys
p=Path(__file__).parent
fa=Path(sys.argv[1])
idx={v[0]:list(map(int,v[1:])) for v in (l.split() for l in Path(str(fa)+'.fai').read_text().splitlines())}
f=fa.open('rb',buffering=0)
def dna(c,l,r):
 n,offset,width,line=idx[c]
 f.seek(offset+(l-1)//width*line+(l-1)%width)
 return f.read(r-l+10).replace(b'\n',b'')[:r-l+1].decode().upper()
def rc(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
t=pd.read_table(p/'cell_edges.tsv')
rows=[]
for r in t.sort_values(['chrom','a_start']).itertuples():
 for side in 'ab':
    a,b=[getattr(r,side+k) for k in ('_start','_stop')]
    s=dna(r.chrom,a-48,a-1)+dna(r.chrom,b+1,b+48)
    if r.strand=='-':s=rc(s)
    rows.append([r.pair,r.name,side,r.chrom,r.strand,a,b,getattr(r,side+'_end'),s[38:58],s])
z=pd.DataFrame(rows,columns='pair gene arm chrom strand start end site core sequence'.split())
print(z[z.core.duplicated(keep=False)][['gene','arm','core','start','end']]);assert len(z)==146
print(z.query('gene=="Evl"')[['gene','arm','core']])
z.to_csv(p/'panel.tsv',sep='\t',index=False)

