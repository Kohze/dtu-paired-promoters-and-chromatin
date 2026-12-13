"""Extract candidate reads and check whole-run sequence overlap. Counts are read records."""
from pathlib import Path
import numpy as np,sys,hashlib,csv,ahocorasick,json,gzip
from isal import igzip
from concurrent.futures import ProcessPoolExecutor
from scan import Verify,rc
p=Path(__file__).parent
def table(fn):return list(csv.DictReader((p/fn).open(),delimiter='\t'))
def run(rec):
 r,folder=rec
 run=r['run_accession']
 src=folder/r['fastq_ftp'].split('/')[-1]
 proof=p/'long'/f'{run}.json'
 if not src.is_file():return
 dest=proof.with_suffix('.fa.gz')
 if proof.exists() and dest.exists() and json.loads(proof.read_bytes())['sha256']==hashlib.sha256(dest.read_bytes()).hexdigest():return
 a=ahocorasick.Automaton()
 keys=set()
 for v in table('panel.tsv')+table('signatures.tsv'):
    keys.add(v['core'])
    if v.get('gene','Evl')=='Evl':
        seq=v['sequence'];mid=len(seq)//2
        keys.update(seq[j:j+17] for j in range(mid-46,mid+31,8))
 for k in keys:
    a.add_word(k,True);a.add_word(rc(k),True)
 a.make_automaton()
 n=nt=hits=0
 hsh=np.empty(int(r['read_count']),dtype='V16')
 with src.open('rb',buffering=2**20*8) as raw,gzip.open(dest,'wb',compresslevel=3) as out:
    fd=Verify(raw)
    with igzip.IGzipFile(fileobj=fd,mode='rb') as f:
        for header in f:
            seq=f.readline().rstrip();sep=f.readline();quality=f.readline().rstrip()
            assert header.startswith(b'@') and sep.startswith(b'+') and len(seq)==len(quality)
            hsh[n]=hashlib.blake2b(seq,digest_size=16).digest()
            n+=1;nt+=len(seq)
            if next(a.iter(seq.decode('ascii')),None) is not None:
                out.write(b'>'+header[1:].split()[0]+b'\n'+seq+b'\n')
                hits+=1
 assert n==int(r['read_count']) and nt==int(r['base_count']) and fd.md.hexdigest()==r['fastq_md5']
 np.save(proof.with_suffix('.npy'),hsh)
 z=dict(run=run,records=n,bases=nt,md5=fd.md.hexdigest(),candidates=hits,ordered_hash=hashlib.sha256(hsh.tobytes()).hexdigest(),multiset_hash=hashlib.sha256(np.sort(hsh).tobytes()).hexdigest(),sha256=hashlib.sha256(dest.read_bytes()).hexdigest())
 proof.write_text(json.dumps(z,indent=2));print(run,n,hits,z['multiset_hash'],flush=True)
if __name__=='__main__':
 (p/'long').mkdir(exist_ok=True)
 with ProcessPoolExecutor(2) as pool:list(pool.map(run,[(r,Path(sys.argv[1]))for r in table('long_sources.tsv')]))
