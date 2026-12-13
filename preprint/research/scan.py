"""Read all 100-base fastq records, recording exact diagnostic sequences and mates."""
from pathlib import Path
from isal import igzip
import ahocorasick,sys,hashlib,time,csv,json
from concurrent.futures import ProcessPoolExecutor
p=Path(__file__).resolve().parent
def rc(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
class Verify:
 def __init__(self,f):
    self.f=f;self.md=hashlib.md5()
 def readinto(self,b):
    n=self.f.readinto(b);self.md.update(memoryview(b)[:n]);return n
 def read(self,n=-1):
    b=self.f.read(n);self.md.update(b);return b
def run(args):
 folder,r=args;name=r['file'];dest=p/'hits'
 out=dest/(name+'.tsv');proof=out.with_suffix('.json')
 markers=list(csv.DictReader((p/'signatures.tsv').open(),delimiter='\t'))
 ac=ahocorasick.Automaton()
 for row in markers:
    for side,seq in [('+',row['core']),('-',rc(row['core']))]:
        assert seq not in ac
        ac.add_word(seq,(row['label'],side,seq))
 ac.make_automaton()
 hitset=[];n=0;last=0
 print('starting',name,flush=True)
 with (Path(folder)/name).open('rb',buffering=2**20*4) as raw:
    fd=Verify(raw)
    with igzip.IGzipFile(fileobj=fd,mode='rb') as f:
        carry=b''
        while True:
            data=f.read(4*2**20)
            if not data:
                assert not carry
                break
            block=carry+data
            # Keep a complete number of lines, with the next block aligned to a header.
            cnt=block.count(b'\n')
            stop=len(block) if block.endswith(b'\n') else block.rindex(b'\n')+1
            for _ in range(cnt%4):stop=block.rindex(b'\n',0,stop-1)+1
            carry=block[stop:];b=block[:stop].decode('ascii')
            assert b.startswith('@')
            for pos,(label,side,seq) in ac.iter(b):
                i=b.rfind('\n',0,pos)+1
                j=b.index('\n',pos)
                if j-i!=100:continue
                start=b.rfind('\n',0,i-1)+1
                if not b[start:i-1].startswith('@'):continue
                rid=b[start+1:i-1].split(' ')[0]
                line=b[i:j]
                assert rid.startswith(r['run']+'.') and len(line)==100
                k=pos-len(seq)+1-i
                assert line[k:k+len(seq)]==seq
                hitset.append([r['run'],r['mate'],rid,label,side,k,line])
            n+=cnt//4
 assert n==int(r['spots']),(n,r['spots'])
 assert fd.md.hexdigest()==r['md5']
 with out.open('w',newline='') as f:
    z=csv.writer(f,delimiter='\t');z.writerow('run mate id label side position read'.split());z.writerows(hitset)
 proof.write_text(json.dumps(dict(file=name,n=n,md5=r['md5'],hits=len(hitset),output=hashlib.sha256(out.read_bytes()).hexdigest())))
 print('verified',name,n,len(hitset),flush=True)
if __name__=='__main__':
 (p/'hits').mkdir(exist_ok=True)
 jobs=list(csv.DictReader((p/'sources.tsv').open(),delimiter='\t'))
 with ProcessPoolExecutor(int(sys.argv[2])) as pool:
    list(pool.map(run,[(sys.argv[1],z)for z in jobs]))

