from check import *
import subprocess,tempfile
from study import generate
assert __debug__
with tempfile.TemporaryDirectory() as td:
 tmp=Path(td)
 for t in ('ds','ss'):
  for scene in ('left','right'):
   p=tmp/(t+scene+'.fq')
   z=generate(p,t,scene,78600+(scene=='right')+2*(t=='ss'))
   args=['--library-type',t,'--joint-split','-i',p,'-p','2']
   for action in ('split','profile'):
    d=tmp/(action+t+scene)
    proc=subprocess.run(['bin/fqdup',action,*args,'-o',d],capture_output=True,check=True)
    obj=json.loads((d/'report.json').read_text())
    if action=='split':
     ref=obj
     states=verify(p,d)
     assert 0<states.count(1)<sum(z) and states.count(2)==0
    else:assert obj==ref
   ends=ref['joint_split']['ends']
   assert [e['active'] for e in ends]==[scene=='left',scene=='right']
   assert ends[int(scene=='left')]['selected_sites']==0
   print(t,scene,'PASS',states.count(1))
 # Every anchor is repeated. No direction should be activated and no reads lost.
 p=tmp/'repeated.fq';p.write_bytes(b''.join(b'@r%d\n'%i+b'ACGT'*16+b'\n+\n'+b'I'*64+b'\n' for i in range(5000)))
 d=tmp/'repeat'
 r=subprocess.run(['bin/fqdup','split','-i',p,'--joint-split','--library-type','ds','-o',d],capture_output=True)
 assert r.returncode==0,r.stderr[-250:]
 assert verify(p,d).count(3)==5000
 print('unassessed low complexity PASS')
