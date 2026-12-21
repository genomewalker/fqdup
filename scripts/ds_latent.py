"""Experimental reference-free latent DS model. No reference or metadata inputs."""
import gzip
import sys
import numpy as np
from scipy.optimize import minimize

def reads(path):
    with open(path,'rb') as raw:
        opener=gzip.open if raw.read(2)==b'\x1f\x8b' else open
    with opener(path,'rb') as stream:
        for h in stream:
            seq,plus,q=(stream.readline().rstrip(b'\r\n') for _ in range(3))
            if not (h.startswith(b'@') and plus.startswith(b'+') and seq and len(seq)==len(q)):
                raise ValueError('invalid four-line FASTQ')
            yield seq if 30<=len(seq)<=300 and not seq.translate(None,b'ACGT') else None

def features(seqs):
    # Reorient purines and count precursor/product observations at each distance.
    length=max(map(len,seqs))
    x=np.zeros((len(seqs),2*length))
    for i,seq in enumerate(seqs):
        for j,b in enumerate(seq):
            d=j if b in b'CT' else len(seq)-1-j
            x[i,d+(length if b in b'TA' else 0)]+=1
    return x

def likelihood(x,grid):
    g,d,t=grid.T[:,:,None]
    w=d*np.exp(-np.arange(x.shape[1]//2)/t)
    a=np.log(g*(1-w))
    b=np.log(1-g+g*w)
    logp=x@np.hstack((a,b)).T
    logp-=logp.max(1,keepdims=True)
    return np.exp(logp), np.log1p(g*w/(1-g))

def fit(seqs):
    grid=np.array([(g,d,t) for g in np.arange(.15,.851,.025)
                   for d in (0,.08,.2,.4,.65) for t in ((1.,) if d==0 else (1.5,3.,5.,8.))])
    a,_=likelihood(features(seqs),grid)
    # Conditional-gradient support search with a fully optimized simplex
    # subproblem. The maximum directional derivative bounds residual log loss.
    active=[int(np.log(a).mean(0).argmax())]
    p=np.ones(1)
    for step in range(65):
        b=a[:,active]
        def fun(v):
            m=np.maximum(b@v,1e-250)
            return -np.log(m).mean(),-(b.T@(1/m))/len(m)
        if step:
            res=minimize(fun,p,method='SLSQP',jac=True,bounds=[(0,1)]*len(p),
                         constraints={'type':'eq','fun':lambda v:v.sum()-1,'jac':lambda v:np.ones_like(v)},
                         options={'ftol':1e-10,'maxiter':250})
            if not res.success:
                raise ArithmeticError(res.message)
            p=np.maximum(res.x,0)
            p/=p.sum()
        gains=a.T@(1/(b@p))/len(a)-1
        j=int(np.argmax(gains))
        if gains[j]<.0002:
            keep=p>1e-8
            return grid[active][keep],p[keep]/p[keep].sum(),gains[j]
        if j in active:
            break
        active.append(j)
        p=np.r_[p*.99,.01]
    raise ArithmeticError('mixture fit did not converge')

def predict(seqs,grid,p):
    x=features(seqs)
    a,gain=likelihood(x,grid)
    post=a*p
    events=-np.expm1(-(x[:,x.shape[1]//2:]@gain.T))
    return np.sum(post*events,axis=1)/post.sum(1)

def estimate(path):
    # Reservoir sampling keeps memory bounded irrespective of input depth.
    sample=[]
    rng=np.random.default_rng(41342)
    n=0
    for s in reads(path):
        if s is None:
            continue
        n+=1
        if n<=40000:
            sample.append(s)
        else:
            j=rng.integers(n)
            if j<len(sample):
                sample[j]=s
    resolved=False
    if n>=10000:
        grid,p,gap=fit(sample)
        # Compare observed C depletion and T excess in both orientations.
        # The background is the average inferred pre-conversion composition.
        gc=float(p@grid[:,0])
        mean=float(p@(grid[:,0]*grid[:,1]))/gc
        ends=np.array([list(s[:4]+s[-4:][::-1].translate(bytes.maketrans(b'ACGT',b'TGCA'))) for s in sample])
        loss=gc/2-(ends==67).reshape(-1,2,4).mean((0,2))
        gain=(ends==84).reshape(-1,2,4).mean((0,2))-(1-gc)/2
        resolved=(mean>.02 and min(*loss,*gain)>1.5/np.sqrt(len(sample))
                  and max(abs(loss-gain))<.015 and abs((loss+gain)[0]-(loss+gain)[1])<.025)
        print('eligible',n,'support',len(p),'gap',gap,'mean',mean,'resolved',resolved,file=sys.stderr)
    return (grid,p) if resolved else None

def run(path):
    model=estimate(path)
    if model is not None:
        grid,p=model
    resolved=model is not None
    import itertools
    stream=reads(path)
    count=0
    while True:
        batch=list(itertools.islice(stream,4096))
        if not batch:
            break
        valid=[s for s in batch if s is not None]
        pred=iter(predict(valid,grid,p)) if resolved and valid else None
        for seq in batch:
            count+=1
            print(count,next(pred) if pred is not None and seq is not None else 'NA',sep='\t')

if __name__=='__main__':
    run(sys.argv[1])

