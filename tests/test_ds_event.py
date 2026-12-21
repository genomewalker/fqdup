"""Run with python tests/test_ds_event.py /path/to/fqdup."""
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import sys, subprocess, math

with TemporaryDirectory() as work:
    path = Path(work)/'input.fq'
    alphabet = 'ACGT'
    reads = [''.join(r) for r in product(alphabet, repeat=3)]
    def write(seq):
        path.write_text(''.join(f'@r{i}\n{s}\n+\n{"I"*len(s)}\n' for i,s in enumerate(seq)))
    def run(*params, ok=True):
        p = subprocess.run([sys.argv[1], 'ds-event', '-i', str(path),
                            '--fraction', str(params[0]), '--dmax', str(params[1]),
                            '--decay-length', str(params[2]), '--gc', str(params[3])],
                           capture_output=True,text=True)
        assert (p.returncode == 0) == ok, p
        return p.stdout.splitlines()
    write(reads+['NTA'])
    for f,d,t,gc in [(.6,.4,2,.63),(1,.99,4,.2),(0,.3,1,.5),(.7,0,1,.5)]:
        lines = run(f,d,t,gc)
        assert len(lines)==65 and lines[-1]=='65\tNA'
        # Enumerate original molecules and all attainable observed strings.
        mass = {r:0. for r in reads}
        events = mass.copy()
        for src in reads:
            prior = math.prod((gc if b in 'GC' else 1-gc)/2 for b in src)
            mass[src] += prior*(1-f)
            choices = []
            for i,b in enumerate(src):
                if b in 'CG':
                    x = d*math.exp(-(i if b=='C' else 2-i)/t)
                    choices.append([(b,1-x),('T' if b=='C' else 'A',x)])
                else:
                    choices.append([(b,1)])
            for outcome in product(*choices):
                r = ''.join(b for b,_ in outcome)
                w = prior*f*math.prod(p for _,p in outcome)
                mass[r] += w
                if src!=r:
                    events[r] += w
        for i,r in enumerate(reads):
            n,p = lines[i].split()
            assert int(n)==i+1 and math.isclose(float(p),events[r]/mass[r],abs_tol=1e-11)
    for args in [(1,1,1,.5),(-1,.3,1,.5),(1,.3,0,.5),(1,.3,1,0),(1,.3,1,'nan')]:
        run(*args,ok=False)
    path.write_text('@r\nAAA\n+\nI\n')
    run(.5,.3,1,.5,ok=False)
    print('PASS 256 exhaustive posteriors, ambiguity, invalid parameters and malformed FASTQ')

