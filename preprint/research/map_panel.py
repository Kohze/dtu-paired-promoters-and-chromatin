from pathlib import Path
import subprocess,sys,gzip,json,csv,hashlib,shutil
p=Path(__file__).parent
records=list(csv.DictReader((p/'long_sources.tsv').open(),delimiter='\t'))
j=[json.loads((p/'long'/(k['run_accession']+'.json')).read_bytes())for k in records]
assert len(j)==6
assert len(set(d['run']for d in j))==6
with (p/'candidate.fa').open('wb') as f:
 for r,d in zip(records,j):
    q=p/'long'/(d['run']+'.fa.gz')
    assert hashlib.sha256(q.read_bytes()).hexdigest()==d['sha256']
    with gzip.open(q,'rb') as r0:shutil.copyfileobj(r0,f)
with (p/'long_audit.tsv').open('w',newline='') as f:
 z=csv.DictWriter(f,fieldnames=j[0],delimiter='\t');z.writeheader();z.writerows(j)
with (p/'mapping.log').open('wb') as f,(p/'z.sam').open('wb') as r:
 subprocess.run([sys.argv[1],'-ax','splice:hq','-ub','--eqx','-t','6',sys.argv[2],str(p/'candidate.fa')],stdout=r,stderr=f,check=True)
with (p/'z.sam').open('rb') as f,gzip.open(p/'fetal.sam.gz','wb',compresslevel=3) as r:shutil.copyfileobj(f,r)
print((p/'mapping.log').read_text()[-450:])
