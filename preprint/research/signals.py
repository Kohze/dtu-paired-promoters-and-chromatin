from pathlib import Path
import csv,shutil,sys
p=Path(__file__).parent
fa=Path(sys.argv[1])
_,n,offset,width,line=next(z.split() for z in Path(str(fa)+'.fai').read_text().splitlines() if z.startswith("chr12\t"))
def dna(l,r):
 with fa.open('rb') as f:
    f.seek(int(offset)+(l-1)//int(width)*int(line)+(l-1)%int(width))
    return f.read(r-l+10).replace(b'\n',b'')[:r-l+1].decode().upper()
rows=[]
for label,le,rs in [('A',108555213,108648315),('B',108606011,108648315),('U',108555213,108605911),('V',108555517,108605911),('W',108605469,108605911),('C',108605910,108605911)]:
 seq=dna(le-99,le)+dna(rs,rs+99)
 print(label,le,rs,seq[85:115],dna(le+1,le+2),dna(rs-2,rs-1),flush=True)
 if label not in ['C','W']:assert dna(le+1,le+2) in ['GT','GC'] and dna(rs-2,rs-1)=='AG'
 rows.append([label,le,rs,seq[90:110],seq])
with (p/'signatures.tsv').open('w',newline='') as f:
 z=csv.writer(f,delimiter='\t');z.writerow('label left_end right_start core sequence'.split());z.writerows(rows)
