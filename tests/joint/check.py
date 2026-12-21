from pathlib import Path
import csv,gzip,sys,json,hashlib
assert __debug__
def verify(path,root):
 a=json.loads((root/'report.json').read_text())
 c=a['channels']['CT'] if 'channels' in a else a
 ref=path.read_bytes().splitlines();seen=bytearray(len(ref)//4)
 keys=('selected','remainder','unresolved')+(('recovered',) if 'recovered' in c else ())
 for n,key in enumerate(keys,1):
  data=gzip.open(root/(key+'.fq.gz')).read().splitlines()
  assert len(data)==4*c[key]
  prev=-1
  for i in range(0,len(data),4):
   j=int(data[i][2:])
   assert prev<j and not seen[j] and ref[4*j:4*j+4]==data[i:i+4],(j,key,path)
   seen[j]=n;prev=j
 assert all(seen) and len(seen)==a['records']
 return seen
if __name__=='__main__':
 group=Path(sys.argv[1]); hashes={l.split()[0]:l.split()[2] for l in open('inputs/hashes.txt')}
 for row in csv.DictReader(open('inputs/cohort.tsv'),delimiter='\t'):
  run=row['run'];p=Path('inputs',run+'_both.fq')
  assert hashlib.sha256(p.read_bytes()).hexdigest()==hashes[p.stem]
  z=verify(p,group/run)
  (group/(run+'.calls')).write_bytes(z)
  print(row['sample'],row['treatment'],run,z.count(1),z.count(2),z.count(3),flush=True)
