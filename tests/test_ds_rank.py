"""Run with python tests/test_ds_rank.py /path/to/fqdup."""
from pathlib import Path
import tempfile,subprocess,sys,gzip,random

def run(path,threads,ok=True):
    p=subprocess.run([sys.argv[1],"ds-rank","-i",str(path),"-p",str(threads)],
                     capture_output=True,text=True)
    assert (p.returncode==0)==ok,p.stderr
    return p.stdout

with tempfile.TemporaryDirectory() as tmp:
    path=Path(tmp)/"reads.fq"
    path.write_text("@r\nAAAA\n+\nIII\n")
    assert not run(path,1,False)
    assert not run(path,0,False)
    path.write_text("@r\nAAAA\n+\nIIII\n")
    assert run(path,1)=="1\tNA\tNA\t0\n"
    rng=random.Random(48483)
    with path.open("w") as out:
        for i in range(12000):
            s=list(rng.choices("ACGT",k=50))
            for j,b in enumerate(s):
                if b=="C" and rng.random()<.36*.75**j:
                    s[j]="T"
                if b=="G" and rng.random()<.36*.75**(49-j):
                    s[j]="A"
            out.write(f"@r{i}\n{''.join(s)}\n+\n{'I'*50}\n")
        for s in ("N"*50,"A"*29,"A"*301):
            out.write(f"@extra\n{s}\n+\n{'I'*len(s)}\n")
    gz=path.with_suffix(".fq.gz")
    gz.write_bytes(gzip.compress(path.read_bytes()))
    result=run(path,1)
    assert result==run(gz,4)
    rows=result.splitlines()
    assert len(rows)==12003
    for i,line in enumerate(rows,1):
        n,rank,prior,votes=line.split()
        assert int(n)==i
        if i<=12000:
            assert 0<=float(rank)<=1 and 0<=float(prior)<=1
            if int(votes)==0:
                assert rank==prior
        else:
            assert rank==prior=="NA" and votes=="0"
print("PASS native DS gzip, record order, invalid inputs, NA, rank fallback and thread parity")
