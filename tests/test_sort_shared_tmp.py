"""Run with python tests/test_sort_shared_tmp.py /path/to/fqdup."""
from pathlib import Path
import tempfile,subprocess,sys,gzip
from concurrent.futures import ThreadPoolExecutor
exe=Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory() as root:
    tmp=Path(root)
    sentinel=tmp/'chunk_0.sorted.fq'
    sentinel.write_bytes(b'other job')
    def job(j):
        data=[f'@{j}_{i:06d}\n{"ACGT"*15}\n+\n{"I"*60}\n'.encode() for i in range(15000)]
        src=tmp/f'in{j}.fq'
        out=tmp/(f'out{j}.fq'+('.gz' if j%2 else ''))
        src.write_bytes(b''.join(reversed(data)))
        args=[str(exe),'sort','-i',str(src),'-o',str(out),'--max-memory','128M','-p','2']
        if j%2:
            args+=['-t',str(tmp)]
        result=subprocess.run(args,cwd=tmp,capture_output=True)
        assert result.returncode==0,result.stderr[-500:]
        raw=gzip.decompress(out.read_bytes()) if j%2 else out.read_bytes()
        assert raw==b''.join(data)
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(job,range(4)))
    assert sentinel.read_bytes()==b'other job'
    res=subprocess.run([str(exe),'sort','-i','in0.fq','-o','missing/output.fq','-p','1','--max-memory','128M'],cwd=tmp,capture_output=True)
    assert res.returncode!=0
    assert not list(tmp.glob('.fqdup-sort-*'))
print('PASS concurrent default and shared -t, sentinel, cleanup on success and output failure')
