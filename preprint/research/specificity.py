from pathlib import Path
import sys,pandas as pd,ahocorasick
from collections import Counter
from isal import igzip
from scan import rc
p=Path(__file__).parent
probes=pd.read_table(p/'signatures.tsv')
def counts(path,genome):
 a=ahocorasick.Automaton()
 for v in probes.itertuples():
    for k in (10,12,16,20,25):
        seq=v.sequence[100-k:100+k]
        for w in [seq,rc(seq)]:
            assert w not in a;a.add_word(w,(v.label,k))
 a.make_automaton()
 n=Counter();hits=[]
 def collect(s,name):
    n.update(v for i,v in a.iter(s.upper()))
    return
 with (path.open('rb',buffering=2**23) if genome else igzip.open(path,'rb')) as f:
    name=None;b=[]
    for line in f:
        if line.startswith(b'>'):
            if name is not None:collect(b''.join(b).decode(),name)
            name=line[1:].split()[0];b=[]
        else:b.append(line.strip())
    if b:collect(b''.join(b).decode(),name)
 return n
root=Path(sys.argv[1])
g=counts(root/'genome.fa',True)
t=counts(root/'gencode.vM21.transcripts.fa.gz',False)
z=pd.DataFrame([[s,k,g[s,k],t[s,k]] for s in probes.label for k in (10,12,16,20,25)],columns='label anchor genome reference'.split())
z.to_csv(p/'signature_counts.tsv',sep='\t',index=False)
print(z[z.anchor<=12].to_string(index=False))
