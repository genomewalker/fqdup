from check import *
import numpy as np,subprocess,tempfile
assert __debug__
def stress(scene,t,seed):
 rng=np.random.default_rng(seed)
 seq=rng.integers(0,4,500000,dtype=np.uint8)
 order=rng.permutation(len(seq))
 if scene=='preference':
  # Select fragments that already start with T. No conversion.
  hit=(seq[order]==3)
  order=order[hit|(rng.random(len(order))<.2)]
 x=seq[(order[:16384,None]+np.arange(64))%len(seq)]
 if scene=='repeat':
  x[:,5:21]=np.tile(np.arange(4),4)
 assert len(set(map(bytes,x)))==len(x)
 with tempfile.TemporaryDirectory() as td:
  p=Path(td)/'test.fq';d=Path(td)/'out'
  with open(p,'wb') as f:
   for i,s in enumerate(np.frombuffer(b'ACGT',dtype='S1')[x]):
    f.write(b'@r%d\n'%i+s.tobytes()+b'\n+\n'+b'I'*64+b'\n')
  subprocess.run(['bin/fqdup','split','-i',p,'-o',d,'--library-type',t,'--joint-split','-p','2'],capture_output=True,check=True)
  c=verify(p,d);r=json.loads((d/'report.json').read_text())['joint_split']
  print(scene,t,seed,(x[:,0]==3).mean(),c.count(1),c.count(2),c.count(3),r['excluded_windows'],r['complete'],flush=True)
  if scene=='repeat' and r['complete']:assert r['excluded_windows']>=len(x)
for i,t in enumerate(['ds','ss']):
 for j,scene in enumerate(['preference','repeat']):stress(scene,t,77500+10*i+j)
