from check import *
import numpy as np,subprocess,concurrent.futures,tempfile
assert __debug__
root=Path('sparse/study');root.mkdir(exist_ok=True)
def generate(p,t,scene,seed):
 rng=np.random.default_rng(seed);n=16384
 length=38 if scene=='short' else 64
 step=220 if scene in ('sparse','noisy') else (130 if scene=='short' else 25)
 L=n*step
 if scene=='isolated':
  x=rng.integers(0,4,(n,length),dtype=np.uint8)
 else:
  seq=rng.integers(0,4,L,dtype=np.uint8)
  starts=rng.choice(L,size=n,replace=False)
  x=seq[(starts[:,None]+np.arange(length))%L]
 rev=rng.random(n)<.5
 x[rev]=3-x[rev,::-1]
 noise=rng.random(x.shape)<(.01 if scene=='noisy' else .002)
 x[noise]=(x[noise]+rng.integers(1,4,noise.sum()))%4
 z=np.zeros(n,bool);exposed=rng.random(n)<.55
 if scene!='clean':
  for e in range(2):
   if (scene=='left' and e) or (scene=='right' and not e):continue
   b=2 if t=='ds' and e else 1
   for k in range(5):
    j=length-1-k if e else k
    ix=(x[:,j]==b)&exposed&(rng.random(n)<.55*.55**k)
    x[ix,j]=3 if b==1 else 0
    z|=ix
 y=np.frombuffer(b'ACGT',dtype='S1')[x]
 with p.open('xb') as f:
  for i,s in enumerate(y):f.write(b'@r%d\n'%i+s.tobytes()+b'\n+\n'+b'I'*length+b'\n')
 return z
def run(args):
 t,scene,seed=args;name=f'{t}-{scene}-{seed}';receipt=root/(name+'.tsv')
 rows=[]
 with tempfile.TemporaryDirectory() as td:
  p=Path(td)/'test.fq';z=generate(p,t,scene,seed)
  for label,exe,extra in [('v1','sparse/bin/prior',['--joint-split']),('v2','bin/fqdup',['--joint-split'])]+([('ordinary','bin/fqdup',[])] if scene=='sparse' else []):
   out=Path(td)/label
   cmd=[exe,'split','-i',p,'-o',out,'--library-type',t,'-p','2']+extra
   r=subprocess.run(cmd,capture_output=True,timeout=140)
   if r.returncode:raise RuntimeError((name,label,r.returncode,r.stderr[-500:]))
   c=np.array(verify(p,out))
   info=json.loads((out/'report.json').read_text()).get('joint_split',{})
   a=''.join(str(int(e['active'])) if e else '-' for e in info.get('ends',[])) if label=='v2' else 'na'
   rows.append(dict(prep=t,scene=scene,seed=seed,method=label,n=len(z),events=z.sum(),tp=int(z[c==1].sum()),fp=int((~z[c==1]).sum()),unresolved=int((c==3).sum()),active=a,input_sha=hashlib.sha256(p.read_bytes()).hexdigest(),output_sha=hashlib.sha256(bytes(c.astype(np.uint8))).hexdigest()))
 with receipt.open('x') as f:
  w=csv.DictWriter(f,fieldnames=rows[0],delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
 print(name,flush=True)
cases=[(t,s,64000+1000*i+j*100+k) for i,t in enumerate(('ds','ss')) for j,s in enumerate(('sparse','left','right','dense','clean','noisy','short','isolated')) for k in range(8 if s=='sparse' else 2)]
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(3) as pool:list(pool.map(run,cases))
