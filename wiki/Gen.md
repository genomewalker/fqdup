# fqdup gen

Use `fqdup gen` to check how [`fqdup profile`](Damage.md) responds to a known mixture of simulated reads. Each read is independent. The simulation omits paired overlap, capture enrichment and shared PCR ancestry.

```bash
fqdup gen -o sim.fq.gz -n 10000 --seed 17
fqdup profile -i sim.fq.gz -o simulated
```

Open `simulated/profile.html` to compare the estimated terminal curves with the settings used to generate the reads. The curves vary across finite samples, even at the same damage rates.

## Generating a read

The generator first assigns the read to the ancient class with probability `--f-damaged`. It then draws each base independently using `--gc`. Read length is fixed, but the observed GC fraction varies among reads.

The header records this initial draw as `@SYN:<index>:damaged` or `@SYN:<index>:undamaged`. For example, an ancient read can carry the `damaged` label even if none of its bases change. A modern read can still acquire a background substitution.

The order of the draws matters when two processes can change the same base. The letters below identify the [damage channels in the profile JSON](Damage.md#damage-type-channels-json-only).

1. **Depurination (channel E).** At position zero of an ancient read, `--depur` gives the probability of replacing C or T with a purine. The relative frequencies of A and G determine which purine is drawn.
2. **Background substitutions.** At each C or G in either class, the generator first tries C→T or G→A. Once a substitution succeeds, processing moves to the next base.
3. **Deamination (channel A).** On ancient reads, both `ds` and `ss` allow 5′ C→T and 3′ G→A. For `ss`, a C that survives the 5′ draw also gets a 3′ C→T draw. Each probability decays exponentially with distance from its end, starting at the specified amplitude at position zero.
4. **8-oxoG (channel D).** Each remaining G in an ancient read has probability `--oxog` of changing to T. Increasing G→A therefore leaves fewer sites available for G→T.

## CLI flags

| Flag | Effect | Default |
|---|---|---|
| `-o, --output FILE` | Output FASTQ path (`.gz` or plain, by extension) | required |
| `-n, --reads N` | Number of reads | 1000000 |
| `--seed N` | PRNG seed (`mt19937_64`) | 1 |
| `--read-len N` | Fixed read length | 60 |
| `--gc FLOAT` | GC content fraction | 0.45 |
| `--f-damaged FLOAT` | Fraction of reads drawn as "ancient" | 0.70 |
| `--lib-type ds\|ss` | Enables the additional 3′ C→T draw for `ss` | ds |
| `--dmg5-max FLOAT` | 5' C→T amplitude at position 0 | 0.18 |
| `--dmg5-lambda FLOAT` | 5' C→T decay rate | 0.35 |
| `--dmg3-ga-max FLOAT` | 3' G→A amplitude | `--dmg5-max` |
| `--dmg3-ga-lambda FLOAT` | 3' G→A decay rate | `--dmg5-lambda` |
| `--dmg3-ct-max FLOAT` | 3' C→T amplitude (adds to Channel A on `ss`) | 0 on `ds`, `--dmg5-max` on `ss` |
| `--dmg3-ct-lambda FLOAT` | 3' C→T decay rate | `--dmg5-lambda` |
| `--oxog FLOAT` | Per-G G→T probability (Channel D) | 0.0 |
| `--depur FLOAT` | Position-0 purine-enrichment rate on ancient reads (Channel E) | 0.0 |
| `--bg-ct FLOAT` | Background C→T rate, all reads, all positions | 0.001 |
| `--bg-ga FLOAT` | Background G→A rate, all reads, all positions | 0.001 |
| `--q-score N` | Constant Phred quality written for every base | 40 |

Use a read length of at least 1, a Phred score from 0 to 93 and probabilities from 0 to 1. Resolved decay rates must be positive. Negative values for the 3′ amplitudes and decay rates select their automatic defaults.

## Input / output

The seeded generator needs no input file. A `.gz` output name selects gzip level 6. Other names produce plain FASTQ. The summary on standard output reports the requested ancient fraction, library type and damage settings. Count the header labels to measure the fraction actually drawn.

[Inspect a damage profile](Damage.md) · [Command reference](Usage.md)
