"""Run with python tests/test_ds_auto.py /path/to/fqdup."""
from pathlib import Path
import gzip
import random
import subprocess
import sys
import tempfile

def run(path,ok=True):
    p=subprocess.run([sys.argv[1],"ds-event","-i",str(path),"--auto"],capture_output=True,text=True)
    assert (p.returncode==0)==ok,p.stderr
    return p

with tempfile.TemporaryDirectory() as tmp:
    path=Path(tmp)/"test.fq"
    path.write_text("@r\nAAAA\n+\nIII\n")
    assert not run(path,False).stdout
    assert not run("-",False).stdout
    rng=random.Random(4798)
    for damage in (False,True):
        with path.open("w") as out:
            for i in range(20000):
                s=list(rng.choices("ACGT",k=50))
                if damage:
                    for j,b in enumerate(s):
                        if b=="C" and rng.random()<.45*.75**j:
                            s[j]="T"
                        if b=="G" and rng.random()<.45*.75**(49-j):
                            s[j]="A"
                out.write(f"@r{i}\n{''.join(s)}\n+\n{'I'*50}\n")
            for s in ("N"*50,"A"*29):
                out.write(f"@extra\n{s}\n+\n{'I'*len(s)}\n")
        result=run(path)
        scores=result.stdout.splitlines()
        assert len(scores)==20002 and scores[-2:]==["20001\tNA","20002\tNA"]
        if damage:
            assert "status=resolved" in result.stderr,result.stderr
            assert all(0<=float(row.split()[1])<=1 for row in scores[:-2])
        else:
            assert all(row.endswith("\tNA") for row in scores)
        gz=path.with_suffix(".fq.gz")
        gz.write_bytes(gzip.compress(path.read_bytes()))
        assert run(gz).stdout==result.stdout
print("PASS auto DS positive, null, short, ambiguous, malformed, stdin and gzip")

