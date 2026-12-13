"""Verify continuation summaries from the deposited AllInfo files, retaining cell identity."""
from pathlib import Path
import tarfile, gzip, hashlib, re, json, os, sys
from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict, Counter
import pandas as pd
from functools import lru_cache
folder=Path(__file__).resolve().parent
result=folder/'cells'
class Checked:
 def __init__(self,f):
    self.f=f;self.h=hashlib.sha256()
 def read(self,n):
    x=self.f.read(n);self.h.update(x);return x
@lru_cache(maxsize=250000)
def tagged(tag,chrom,strand,pos):
 m=re.fullmatch(r'(.+)_(\d+)_(\d+)_([+-])',tag)
 return bool(m and m[1]==chrom and m[4]==strand and int(m[2])-100<=pos<=int(m[3])+100)
def run(rec):
 library,path,digest,expected=rec
 dst=result/(library+'.tsv.gz')
 check=result/(library+'.json')
 if check.exists() and dst.exists() and json.loads(check.read_text())['output']==hashlib.sha256(dst.read_bytes()).hexdigest():return
 print('start',library,flush=True)
 edges=pd.read_table(folder/'cell_edges.tsv')
 lookup=defaultdict(dict)
 for x in edges.itertuples():
    for arm in 'ab':
        name=x.gene.split('.')[0].encode()
        key=f'{x.chrom}_{getattr(x,arm+"_start")}_{getattr(x,arm+"_stop")}_{x.strand}'.encode()
        lookup[name][key]=(x.pair,arm,x.chrom,x.strand,getattr(x,arm+'_end'))
 states={};reads=0
 with (folder/path).open('rb',buffering=8*2**20) as stream:
    obj=Checked(stream)
    with tarfile.open(fileobj=obj,mode='r|',bufsize=2**20) as tar:
        for member in tar:
            if not member.isfile():continue
            with gzip.open(tar.extractfile(member)) as f:
                for line in f:
                    reads+=1
                    rid,gene,rest=line.split(b'\t',2)
                    mapping=lookup.get(gene.split(b'.')[0])
                    if not mapping:continue
                    pop,cell,umi,chain,tss,pas,exons=rest.rstrip(b'\r\n').split(b'\t')
                    seq=[v for v in chain.split(b';%;') if v]
                    for i,edge in enumerate(seq):
                        if edge not in mapping:continue
                        pair,arm,chrom,strand,site=mapping[edge]
                        k=i if strand=='+' else len(seq)-1-i
                        outer=exons.split(b';%;')[1 if strand=='+' else -1]
                        assert outer.startswith(chrom.encode()+b'_')
                        pos=int(outer.split(b'_')[1 if strand=='+' else 2])
                        off=(pos-site)*(1 if strand=='+' else -1)
                        remote=k>0 and off<=-500
                        local=k==0 and abs(off)<=100 and tagged(tss.decode(),chrom,strand,site)
                        flags=16|int(remote)|(int(local)<<1)|(int(remote and tagged(tss.decode(),chrom,strand,pos))<<2)|(int(k>0)<<3)
                        ident=(pair,cell,umi)
                        states[ident]=states.get(ident,0)|(flags if arm=='a' else flags<<5)
    while obj.read(2**20):pass
    assert obj.h.hexdigest()==digest and reads==expected
 rows=Counter()
 for (pair,cell,umi),v in states.items():
    if v&31 and v>>5:continue
    arm='a' if v&31 else 'b'
    n=v&31 or v>>5
    label=('conflicting_origin' if n&3==3 else 'upstream_with_start_tag' if n&4 else 'upstream_continuation' if n&1 else 'local_start_supported' if n&2 else 'preceded_but_within_margin' if n&8 else 'unresolved')
    rows[pair,cell.decode(),arm,label]+=1
 df=pd.DataFrame([[library,*k,n] for k,n in rows.items()],columns='library pair cell arm origin molecules'.split())
 df.to_csv(dst,sep='\t',index=False)
 check.write_text(json.dumps(dict(library=library,reads=reads,source_sha256=digest,output=hashlib.sha256(dst.read_bytes()).hexdigest())))
 print('verified',library,reads,len(states),flush=True)
if __name__=='__main__':
 result.mkdir(exist_ok=True)
 jobs=pd.read_table(folder/'cell_sources.tsv')
 with ProcessPoolExecutor(3) as pool:list(pool.map(run,jobs.itertuples(index=False,name=None)))

