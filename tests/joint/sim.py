from check import *
import numpy as np,subprocess,tempfile,concurrent.futures
assert __debug__
def generate(d,t,scene,seed,n,mult):
 rng=np.random.default_rng(seed)
 length=64;L=n*220;m=n*mult
 seq=rng.integers(0,4,L,dtype=np.uint8)
 order=rng.permutation(L)
 if scene=='isolated':
  # Every query begins at least 220 nt from either neighbor.
  q=np.arange(n)*220
  starts=np.concatenate((q,order[order%220!=0][:m]))
 else:starts=order[:n+m]
 x=seq[(starts[:,None]+np.arange(64))%L]
 if scene=='mismatch':x[n:]=rng.integers(0,4,(m,length))
 rev=rng.random(n+m)<.5;x[rev]=3-x[rev,::-1]
 noise=rng.random(x.shape)<(.01 if scene=='noisy' else .002)
 x[noise]=(x[noise]+rng.integers(1,4,noise.sum()))%4
 z=np.zeros(n+m,bool);exposed=rng.random(n+m)<.55
 if scene!='clean':
  for e in range(2):
   b=2 if t=='ds' and e else 1
   for k in range(5):
    j=63-k if e else k
    ix=(x[:,j]==b)&exposed&(rng.random(n+m)<.55*.55**k)
    x[ix,j]=3 if b==1 else 0;z|=ix
 y=np.frombuffer(b'ACGT',dtype='S1')[x]
 for lo,hi,p in [(0,n,'q'),(n,n+m,'w')]:
  with (d/p).open('xb') as f:
   for i in range(lo,hi):f.write(b'@r%d\n'%i+y[i].tobytes()+b'\n+\n'+b'I'*64+b'\n')
 return z[:n]
def run(args):
 t,scene,seed,n,mult,root,combo=args;name=f'{t}-{scene}-{seed}'
 with tempfile.TemporaryDirectory() as tmp:
  d=Path(tmp);z=generate(d,t,scene,seed,n,mult);m=n*mult;rows=[]
  if combo:(d/'both').write_bytes((d/'q').read_bytes()+(d/'w').read_bytes())
  old=None
  for method,exe,path,extra in [('v2','witness/bin/v2','q',[]),('v3','bin/fqdup','q',['--witness-fastq',d/'w'])]+([('concat','witness/bin/v2','both',[])] if combo else []):
   out=d/method;opts=[exe,'split','-i',d/path,'-o',out,'--library-type',t,'--joint-split','-p','2']+extra
   proc=subprocess.run(opts,capture_output=True,timeout=240)
   if proc.returncode:raise RuntimeError((name,method,proc.returncode,proc.stderr[-400:]))
   c=np.array(verify(d/path,out))[:n];sel=c==1
   info=json.loads((out/'report.json').read_text())
   if method=='v2':old=c
   if method=='v3':
    a=info['witness_fastq'];assert a['input']==m and a['used']==m and a['two_sites']+a['replicated_first_base_only']==sel.sum()
   rows.append(dict(prep=t,scene=scene,seed=seed,method=method,n=n,m=m,events=z.sum(),tp=z[sel].sum(),fp=(~z[sel]).sum(),unresolved=(c==3).sum(),tp_from_unresolved=z[sel&(old==3)].sum(),fp_from_unresolved=(~z[sel&(old==3)]).sum(),lost_tp=z[~sel&(old==1)].sum(),external_only=info.get('witness_fastq',{}).get('no_query_precursor_hit',''),two_sites=info.get('witness_fastq',{}).get('two_sites',''),q_sha=hashlib.sha256((d/'q').read_bytes()).hexdigest(),w_sha=hashlib.sha256((d/'w').read_bytes()).hexdigest(),calls_sha=hashlib.sha256(c.tobytes()).hexdigest()))
  with (root/(name+'.tsv')).open('x') as out:
   w=csv.DictWriter(out,fieldnames=rows[0],delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
  print(name,*[(int(r['tp']),int(r['fp'])) for r in rows],flush=True)
if __name__=='__main__':
 pilot=sys.argv[1]=='pilot';root=Path('witness/dev' if pilot else 'witness/results');root.mkdir(exist_ok=True)
 if pilot:cases=[(t,s,84200+i*10+j,12288,6,root,False) for i,t in enumerate(('ds','ss')) for j,s in enumerate(('sparse','isolated'))]
 else:cases=[(t,s,87000+i*100+j*10+k,12288,6,root,k<2 and s in ('sparse','isolated')) for i,t in enumerate(('ds','ss')) for j,s in enumerate(('sparse','isolated','noisy','clean','mismatch')) for k in range(6 if j<2 else 2)]
 with concurrent.futures.ThreadPoolExecutor(3) as pool:list(pool.map(run,cases))
