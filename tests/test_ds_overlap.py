import sys
import numpy as np
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from ds_overlap import rc, evidence, predict
from ds_latent import predict as baseline

target=b'TAAAAA'+b'ACGTTGCAAGGTCTACGTGCTACTTAGACGTACCTAGCAT'
w1=b'AAAACGCT'+b'C'+target[1:]+b'GCTCA'
w2=b'GACGTAAGG'+b'C'+target[1:]+b'AATCC'
conflict=w1[:8]+b'T'+w1[9:]
assert not evidence([target])
assert evidence([target,w1,w1])[0]==[(0,10.)]
assert evidence([target,w1,rc(w2)])[0]==[(0,40.)]
assert evidence([rc(target),w1,rc(w2)])[0]==[(0,40.)]
assert not evidence([target,w1,conflict]).get(0)
assert not evidence([target,w1[:15]+b'NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN']).get(0)
grid=np.array([[.3,0,1],[.5,.4,3],[.7,.2,6]])
p=np.array([.25,.25,.5])
x,y=predict([target],grid,p,{0:[(0,10.)]})
assert x[0]>y[0]
np.testing.assert_allclose(y,baseline([target],grid,p),atol=1.e-12)
# A single potential event with Bayes factor 10 has a closed form.
s=b'T'+b'C'*38
x,y=predict([s],grid,p,{0:[(0,10.)]})
np.testing.assert_allclose(x,10*y/(1+9*y),atol=1.e-12)
print('PASS independent offsets, conflicting reads, orientation, prior and likelihood reweighting')

