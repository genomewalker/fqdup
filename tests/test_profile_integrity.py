#!/usr/bin/env python3
"""Exercise profile eligibility, missing fits, model integrity and replay.

Run with python3 tests/test_profile_integrity.py /path/to/fqdup.
"""
import json
import math
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile


def fixture():
    rng = random.Random(632509)
    rows = []
    for i in range(160000):
        length = rng.choice([30, 35, 50, 75, 100])
        damage = .45 if i < 80000 else 0
        seq = rng.choices('ACGT', k=length)
        for j in range(15):
            if seq[j] == 'C' and rng.random() < damage * math.exp(-j / 4):
                seq[j] = 'T'
            if seq[-1-j] == 'G' and rng.random() < damage * math.exp(-j / 4):
                seq[-1-j] = 'A'
        rows.append((length, '@r{}\n{}\n+\n{}\n'.format(i, ''.join(seq), 'I' * length)))
    rows.reverse()
    rng.shuffle(rows)
    return rows


def run(exe, work):
    def invoke(cmd, *args, fail=False, scores=None):
        env = os.environ.copy()
        env.pop('FQDUP_SPLIT_SCORES', None)
        if scores:
            env['FQDUP_SPLIT_SCORES'] = scores
        p = subprocess.run([exe, cmd, '-p', '2', *args], cwd=str(work), env=env,
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if (p.returncode != 0) != fail or p.returncode < 0:
            raise RuntimeError((args, p.returncode, p.stderr[-500:]))

    invoke('profile', '-i', 'missing.fq', '--json', 'bad.json', fail=True)
    assert not (work / 'bad.json').exists()
    rows = fixture()

    def write(name, records):
        (work / name).write_text(''.join(seq for _, seq in records))

    def profile(name, *args):
        invoke('profile', '-i', name, '--json', 'out.json', *args)
        return json.loads((work / 'out.json').read_text())

    write('mixed', rows)
    small = sorted(rows[:24000], key=lambda x: x[0])
    write('asc', small)
    write('desc', reversed(small))
    write('short', [x for x in small if x[0] <= 50])
    write('tiny', small[:9999])
    write('extra', small[:10000])
    fit = profile('tiny')['characterization']['damage_magnitude_recommended']
    assert fit['absolute_estimate'] is None and not fit['absolute_estimate_valid']
    assert not fit['decay_identified']
    for first, second in [('tiny', 'extra'), ('extra', 'tiny')]:
        invoke('profile', '-1', first, '-2', second, '--json', 'bad.json', fail=True)
        assert not (work / 'bad.json').exists()
    for flag in ['--model-bin-out', '--damage-json-out']:
        invoke('profile', '-i', 'tiny', flag, 'absent/out', fail=True)

    def measures(j):
        d = j['channels']['deamination']
        m = j['characterization']['damage_magnitude_recommended']
        return (j['identity']['n_reads'], d['n_length_strata'], d['estimate'],
                d['d_max_5prime_raw_ungated'], m['absolute_estimate'])

    opts = ['--adapter-scan-reads', '5000']
    a = measures(profile('asc', *opts))
    assert a[1] > 1 and a == measures(profile('desc', *opts))
    short = measures(profile('short'))
    assert short[0] < len(small)
    for extra in [[], ['--no-oxog']]:
        assert short == measures(profile('asc', '--max-length', '50', *extra))

    profile('mixed', '--model-bin-out', 'model.bin', '--damage-json-out', 'model.json')
    json.loads((work / 'model.json').read_text())
    for tag, options in [('direct', []), ('binary', ['--model-bin', 'model.bin']),
                         ('scalar', ['--damage-json', 'model.json']),
                         ('empirical', ['--split-model', 'empirical'])]:
        invoke('split', '-i', 'mixed', *options, '--out-damaged', tag + '.d',
               '--out-undamaged', tag + '.u', scores=tag + '.scores')
        for suffix in ['.d', '.u', '.scores']:
            data = (work / (tag + suffix)).read_bytes()
            assert data and data == (work / ('direct' + suffix)).read_bytes(), (tag, suffix)
    assert len((work / 'direct.scores').read_bytes().splitlines()) == len(rows)
    data = (work / 'model.bin').read_bytes()
    assert data[:8] == b'FQDM\x03\0\0\0'
    for invalid in [data[:150], data + b'x', data[:4] + b'\x02' + data[5:]]:
        (work / 'invalid').write_bytes(invalid)
        invoke('split', '-i', 'mixed', '--model-bin', 'invalid', '--out-damaged', 'bad', fail=True)
    invoke('split', '-i', 'tiny', '--model-bin', 'model.bin', '--out-damaged', 'bad', fail=True)

    # A model is scoped to the complete sequence stream. Digest overrides
    # never disable schema or parameter validation.
    source = (work / 'mixed').read_bytes()
    os.link(work / 'mixed', work / 'hard')
    (work / 'sym').symlink_to(work / 'mixed')
    for name in ('mixed', 'hard', 'sym'):
        invoke('profile', '-i', 'mixed', '--json', name, fail=True)
        invoke('split', '-i', 'mixed', '--out-damaged', name, fail=True)
        assert (work / 'mixed').read_bytes() == source
    invoke('split', '-i', 'mixed', '--out-damaged', 'd', '--out-undamaged', './d', fail=True)
    invoke('split', '-i', 'mixed', '--out-damaged', 'd', scores='d', fail=True)
    for value in ('nan', 'inf', '1abc', 'oops'):
        invoke('split', '-i', 'mixed', '--split-threshold', value, '--out-damaged', 'd', fail=True)
    model = json.loads((work / 'model.json').read_text())
    for bad in [{}, dict(model, schema='unknown'), dict(model, pi_point=2),
                dict(model, lambda_5prime=float('nan')), dict(model, pi_state=1.5),
                dict(model, input_digest=''), dict(model, ss_mode=2)]:
        (work / 'bad.model').write_text(json.dumps(bad))
        invoke('split', '-i', 'mixed', '--damage-json', 'bad.model', '--allow-model-mismatch',
               '--out-damaged', 'bad', fail=True)
    invoke('split', '-i', 'mixed', '--damage-json', 'out.json', '--out-damaged', 'd', fail=True)
    invoke('split', '-i', 'mixed', '--model-bin', 'model.bin', '--out-damaged', 'd',
           scores='missing/scores', fail=True)
    assert not (work / 'd').exists()
    (work / 'broken').write_text(rows[0][1] + '@partial\nACGT\n+\n')
    (work / 'prior').write_text('preserve')
    invoke('split', '-i', 'broken', '--model-bin', 'model.bin', '--allow-model-mismatch',
           '--out-damaged', 'prior', fail=True)
    assert (work / 'prior').read_text() == 'preserve'
    for bad in ['@r\nACGT\n+\nI\n', '@r\nACGT\nbad\nIIII\n', 'r\nACGT\n+\nIIII\n']:
        (work / 'malformed.fq').write_text(bad)
        invoke('profile', '-i', 'malformed.fq', '--json', 'malformed.json', fail=True)
        invoke('split', '-i', 'malformed.fq', '--model-bin', 'model.bin', '--allow-model-mismatch',
               '--out-damaged', 'prior', fail=True)
        assert (work / 'prior').read_text() == 'preserve'
    write('ties', [rows[0]] * 1000)
    def controlled(state, point, *args, fail=False):
        m = dict(model, pi_state=state, pi_point=point, pi_lo=point, pi_hi=point,
                 pi_detected=0)
        (work / 'control').write_text(json.dumps(m))
        invoke('split', '-i', 'ties', '--damage-json', 'control', '--allow-model-mismatch',
               '--out-damaged', 'ties.d', '--out-undamaged', 'ties.u', *args, fail=fail)
    controlled(5, .02)
    assert (work / 'ties.d').read_text() == rows[0][1] * 20
    assert (work / 'ties.u').read_text() == rows[0][1] * 980
    controlled(5, .0001)
    assert not (work / 'ties.d').stat().st_size
    controlled(3, -1, fail=True)
    controlled(3, -1, '--out-unresolved', 'ties.x')
    assert (work / 'ties.x').read_bytes() == (work / 'ties').read_bytes()
    assert not (work / 'ties.u').stat().st_size
    # The first 200,000 reads must no longer hide a changed suffix.
    (work / 'prefix').write_bytes(source + source)
    profile('prefix', '--model-bin-out', 'prefix.bin')
    with (work / 'prefix').open('ab') as stream:
        stream.write(rows[0][1].encode())
    invoke('split', '-i', 'prefix', '--model-bin', 'prefix.bin', '--out-damaged', 'd', fail=True)

    # A strong 3' T excess must not be accumulated as the 3' A channel.
    rng = random.Random(125173)
    with (work / 'ss').open('w') as stream:
        for i in range(100000):
            n = rng.choice([35, 45, 60, 75, 90])
            seq = rng.choices('ACGT', k=n)
            if i % 5 < 2:
                for base in ('G', 'C'):
                    s = seq[:]
                    for j in range(15):
                        for pos, ref, alt in [(j, 'C', 'T'), (-1-j, base, 'A' if base == 'G' else 'T')]:
                            if s[pos] == ref and rng.random() < .45 * math.exp(-.32*j):
                                s[pos] = alt
                seq = s
            stream.write('@r{}\n{}\n+\n{}\n'.format(i, ''.join(seq), 'I' * n))
    for mode in ('auto', 'ss'):
        profile('ss', '--library-type', mode, '--damage-json-out', mode + '.json')
        model = json.loads((work / (mode + '.json')).read_text())
        assert model['ss_mode'] and model['pi_point'] > 0
        invoke('split', '-i', 'ss', '--library-type', mode, '--out-damaged', mode + '.d')
        invoke('split', '-i', 'ss', '--damage-json', mode + '.json', '--out-damaged', mode + '.replay')
        assert (work / (mode + '.d')).read_bytes() == (work / (mode + '.replay')).read_bytes()
    assert (work / 'ss.d').read_bytes() == (work / 'auto.d').read_bytes()
    assert (work / 'ss.d').stat().st_size > 0


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as tmp:
        run(str(Path(sys.argv[1]).resolve()), Path(tmp))
    print('profile integrity and replay passed')
