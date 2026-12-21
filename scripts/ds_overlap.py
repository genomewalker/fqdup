"""Experimental overlap evidence for latent DS. Small-panel prototype."""
from collections import defaultdict
import sys
import numpy as np
from ds_latent import reads,estimate,features,likelihood
K=15
RC=bytes.maketrans(b'ACGT',b'TGCA')

def rc(s):
    return s.translate(RC)[::-1]

def evidence(seqs):
    # Index query anchors only. Terminal six bases are never used as seeds.
    targets=defaultdict(list)
    for i,s in enumerate(seqs):
        if len(s)<33:
            continue
        for sign,t in enumerate((s,rc(s))):
            if b'T' in t[:6] and len(set(t[6:6+K]))==4:
                targets[t[6:6+K]].append((i,sign))
    calls=defaultdict(dict)
    for j,s in enumerate(seqs):
        for other in (s,rc(s)):
            for pos in range(13,len(other)-K+1):
                key=other[pos:pos+K]
                hits=targets.get(key)
                if not hits or len(hits)>30:
                    continue
                start=pos-6
                for i,sign in hits:
                    if i==j:
                        continue
                    target=rc(seqs[i]) if sign else seqs[i]
                    # Require additional agreement outside the anchor and test sites.
                    end=min(len(target)-5,len(other)-start-3)
                    if end<6+K+4:
                        continue
                    if sum(x!=y for x,y in zip(target[6+K:end],other[pos+K:start+end]))>1:
                        continue
                    # At most one observation per relative start. Conflicting
                    # reads at the same offset contribute no vote.
                    group=calls[i,sign]
                    prefix=other[start:pos]
                    if group.setdefault(start,prefix)!=prefix:
                        group[start]=None
    result=defaultdict(list)
    for (i,sign),group in calls.items():
        target=rc(seqs[i]) if sign else seqs[i]
        for j in range(6):
            if target[j]!=84:
                continue
            votes=[s[j] for s in group.values() if s is not None]
            if not votes or len(set(votes))!=1 or votes[0] not in (67,84):
                continue
            # Finite evidence. An exact shared segment can still be a homolog
            # with a different allele. No organism or position is supplied.
            odds=10. if len(votes)==1 else 40.
            result[i].append((j,odds if votes[0]==67 else 1/odds))
    return result

def predict(seqs,grid,p,calls,offset=0):
    x=features(seqs)
    a,gain=likelihood(x,grid)
    post=a*p
    no_event=np.exp(-(x[:,x.shape[1]//2:]@gain.T))
    baseline=1-(post*no_event).sum(1)/post.sum(1)
    # No-event likelihood is unchanged in units of witness likelihood under
    # no conversion. Reweight total evidence once per distinct tested site.
    for i in range(len(seqs)):
        for j,odds in calls.get(i+offset,()):
            post[i]*=1+(odds-1)*(-np.expm1(-gain[:,j]))
    return 1-((a*p)*no_event).sum(1)/post.sum(1),baseline

def score(seqs,grid,p):
    calls=evidence(seqs)
    for k in range(0,len(seqs),4096):
        new,base=predict(seqs[k:k+4096],grid,p,calls,k)
        for i,(x,y) in enumerate(zip(new,base),k):
            yield i+1,float(np.clip(x,0,1)),float(np.clip(y,0,1)),len(calls.get(i,()))

if __name__=='__main__':
    seqs=list(reads(sys.argv[1]))
    if any(s is None for s in seqs) or not 10000<=len(seqs)<=100000:
        raise ValueError('prototype requires 10000 to 100000 eligible reads')
    model=estimate(sys.argv[1])
    if model is None:
        for i in range(len(seqs)):
            print(i+1,'NA','NA',0,sep='\t')
        sys.exit(0)
    grid,p=model
    for row in score(seqs,grid,p):
        print(*row,sep='\t')

