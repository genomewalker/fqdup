from pathlib import Path
import tempfile,subprocess,sys,json,gzip
from check import verify
assert __debug__
exe=str(Path('bin/fqdup').resolve())
def cmd(action,path,out,args,ok=True):
 p=subprocess.run([exe,action,'-i',str(path),'-p','2','-o',str(out),*args],capture_output=True,timeout=100)
 assert (p.returncode==0)==ok,(action, args,p.returncode,p.stderr[-340:])
with tempfile.TemporaryDirectory() as t:
 d=Path(t)
 for typ in ['ds','ss']:
  flags=['--joint-split','--library-type',typ]
  p=Path('controls',typ+'-damage-33201.fq')
  with gzip.open(d/'in.fq.gz','wb') as f:f.write(p.read_bytes())
  cmd('profile',d/'in.fq.gz',d/(typ+'-preview'),flags)
  cmd('split',d/'in.fq.gz',d/typ,flags)
  rpt=(d/typ/'report.json').read_bytes()
  assert rpt==(d/(typ+'-preview')/'report.json').read_bytes()==(Path('controls',p.stem+'-joint')/'report.json').read_bytes()
  calls=verify(p,d/typ);assert calls.count(1)>0
  b=json.loads(rpt)['joint_split']
  assert b['active'] and all(0<e['internal_hits']<e['internal_tested'] for e in b['ends'])
  cmd('split',p,d/typ,flags,False)
  assert rpt==(d/typ/'report.json').read_bytes()
  cmd('split',p,d/(typ+'-default'),['--library-type',typ])
  assert verify(p,d/(typ+'-default'))==verify(p,Path('controls',p.stem+'-baseline'))
  print(typ,'preview, gzip, conservation, self exclusion, output protection, default parity PASS',flush=True)
 for args in [['--joint-split'],flags+['--joint-split'],flags+['--ss-overlap'],flags+['--ct-policy','context']]:
  cmd('split',p,d/'invalid',args,False)
  assert not (d/'invalid').exists()
 bad=d/'bad.fastq';bad.write_bytes(p.read_bytes()+b'@malformed\nACGT\n+\nIII\n')
 cmd('split',bad,d/'invalid',flags,False)
 assert not (d/'invalid').exists()
 print('incompatible arguments and malformed FASTQ rejected PASS')
