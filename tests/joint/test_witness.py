from check import *
import subprocess,tempfile,shutil
from sim import generate
assert __debug__
def run(args,ok=True):
 p=subprocess.run(args,capture_output=True,timeout=120)
 assert (p.returncode==0)==ok,(args,p.returncode,p.stderr[-300:])
 return p
with tempfile.TemporaryDirectory() as tmp:
 t=Path(tmp);q=t/'q';w=t/'w';bad=t/'bad';exe='bin/fqdup'
 for tag in ['ds','ss']:
  d=t/tag;d.mkdir()
  z=generate(d,tag,'isolated',81140+int(tag=='ss'),8192,6)
  shutil.copyfile(d/'q',q);shutil.copyfile(d/'w',w)
  base=['--joint-split','--library-type',tag,'-i',q,'-p','2']
  args=base+['--witness-fastq',w]
  selected=d/'split';audit=d/'profile'
  run([exe,'split',*args,'-o',selected]);run([exe,'profile',*args,'-o',audit])
  r=(selected/'report.json').read_bytes()
  assert (audit/'report.json').read_bytes()==r
  a=json.loads(r);assert len(verify(q,selected))==8192 and a['recovered']>0 and a['selected']==0
  assert a['witness_fastq']['no_query_precursor_hit']>0
  run([exe,'split',*args,'-o',selected],False);assert (selected/'report.json').read_bytes()==r
  for method,driver in [('legacy','witness/bin/v2'),('plain',exe)]:run([driver,'split',*base,'-o',d/method])
  assert verify(q,d/'legacy')==verify(q,d/'plain') and (d/'legacy/report.json').read_bytes()==(d/'plain/report.json').read_bytes()
  # Append every query and its reverse complement plus copies of witnesses.
  raw=q.read_bytes().splitlines();dups=b''.join(b'@rc\n'+s.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]+b'\n+\n'+b'I'*len(s)+b'\n' for s in raw[1::4])
  with gzip.open(d/'aug.fq.gz','wb') as f:f.write(w.read_bytes()+q.read_bytes()+dups+w.read_bytes())
  run([exe,'split',*base,'--witness-fastq',d/'aug.fq.gz','-o',d/'aug'])
  assert verify(q,d/'aug')==verify(q,selected)
  x=json.loads((d/'aug/report.json').read_text())
  assert x['witness_fastq']['duplicates']==8*8192 and x['joint_split']==a['joint_split'] and x['recovered']==a['recovered']
  print(tag,'profile=split, query conservation, existing output protected, v2 unchanged, gzip and duplicates PASS',flush=True)
 for path in [w,q]:
  bad.write_bytes(path.read_bytes()+b'@x\nATCG\n+\nII\n')
  run([exe,'split',*base,'--witness-fastq',bad,'-o',t/'invalid'],False)
  assert not (t/'invalid').exists()
 bad.write_bytes(q.read_bytes()+dups);sym=t/'alias';sym.symlink_to(q)
 for flags in [base+['--witness-fastq',bad],base+['--witness-fastq',q],base+['--witness-fastq',sym],base+['--witness-fastq',t/'missing'],base[1:]+['--witness-fastq',w],args+['--witness-fastq',w],args+['--ss-overlap']]:
  run([exe,'split',*flags,'-o',t/'invalid'],False);assert not (t/'invalid').exists()
 print('same file, aliases, empty-after-exclusion, missing, malformed, incompatible and repeated arguments rejected PASS')
 # Recheck that an aborted scan never leaves any new stream behind.
 bad.write_bytes(w.read_bytes()+b'@bad\n'+b'A'*31+b'X\n+\n'+b'I'*32+b'\n')
 run([exe,'split',*base,'--witness-fastq',bad,'-o',t/'invalid'],False)
 assert not (t/'invalid').exists()
 print('invalid witness alphabet after valid records, outputs cleaned PASS')
