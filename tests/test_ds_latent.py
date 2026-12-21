from pathlib import Path
import sys
import gzip
import tempfile
import numpy as np
from itertools import product
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import ds_latent as ds

def direct(s,grid,p):
    total=clean=0
    for (g,d,t),weight in zip(grid,p):
        a=b=weight
        for j,c in enumerate(s):
            v=g*(1-d*np.exp(-(j if c in b'CT' else len(s)-1-j)/t))
            if c in b'CG':
                a*=v
                b*=v
            else:
                a*=1-v
                b*=1-g
        total+=a
        clean+=b
    return 1-clean/total

grid=np.array([[.3,0,1],[.5,.4,3],[.7,.2,6]])
p=np.array([.25,.25,.5])
seqs=[bytes(s) for n in range(1,6) for s in product(b'ACGT',repeat=n)]
np.testing.assert_allclose(ds.predict(seqs,grid,p),[direct(s,grid,p) for s in seqs],atol=1.e-12,rtol=0)
with tempfile.TemporaryDirectory() as tmp:
    path=Path(tmp)/'r.gz'
    path.write_bytes(gzip.compress(b'@unknown\n'+b'C'*30+b'\n+\n'+b'I'*30+b'\n'))
    assert list(ds.reads(path))==[b'C'*30]
    path.write_bytes(b'@r\nAAAA\n+\nI\n')
    try:
        list(ds.reads(path))
    except ValueError:
        pass
    else:
        raise AssertionError('malformed input')
print('PASS 1364 latent posteriors, gzip and malformed input')

