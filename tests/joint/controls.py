from pathlib import Path
import numpy as np,subprocess,csv,json,sys,gzip
from check import verify
assert __debug__
root=Path('controls');root.mkdir(exist_ok=True)
def generate(typ,scene,seed):
 rng=np.random.default_rng(seed)
 n=16384
 # Each circular-source fragment has a distinct start and orientation.
 # Average depth 2.5. Sparse stress uses a larger source.
 L=n*(220 if scene=='sparse' else 25)
 seq=rng.integers(0,4,L,dtype=np.uint8)
 starts=rng.choice(L,size=n,replace=False)
 x=seq[(starts[:,None]+np.arange(64))%L]
 rev=rng.random(n)<.5
 x[rev]=3-x[rev,::-1]
 truth=np.zeros(n,bool)
 # Background polymorphism and mistakes count as false if selected alone.
 noise=rng.random(x.shape)<.002
 x[noise]=(x[noise]+rng.integers(1,4,noise.sum()))%4
 exposed=rng.random(n)<.55
 if scene!='clean':
  for e in range(2):
   if scene=='one' and e:continue
   b=2 if typ=='ds' and e else 1
   for k in range(5):
    j=63-k if e else k
    ix=(x[:,j]==b)&exposed&(rng.random(n)<.55*.55**k)
    x[ix,j]=3 if b==1 else 0
    truth|=ix
 y=np.frombuffer(b'ACGT',dtype='S1')[x]
 p=root/(typ+'-'+scene+'-'+str(seed)+'.fq')
 with p.open('xb') as f:
  for i,s in enumerate(y):f.write(b'@r%d\n'%i+s.tobytes()+b'\n+\n'+b'I'*64+b'\n')
 return p,truth
def run(t,scene,seed):
 p,z=generate(t,scene,seed)
 out=[]
 for label,exe,extra in [('baseline','./candidate',[]),('joint','bin/fqdup',['--joint-split'])]:
  target=root/(p.stem+'-'+label)
  cmd=[exe,'split','-i',str(p),'-o',str(target),'--library-type',t,'-p','2']+extra
  with open(str(target)+'.log','wb') as log:subprocess.run(cmd,stdout=log,stderr=log,check=True)
  c=np.array(verify(p,target))
  take=c==1
  out.append([t,scene,seed,label,len(c),z.sum(),sum(z&take),sum(~z&take),sum(c==3)])
 with open(root/(p.stem+'.tsv'),'x') as f:csv.writer(f,delimiter='\t',lineterminator='\n').writerows(out)
 print(out,flush=True)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(sys.argv[3]))
