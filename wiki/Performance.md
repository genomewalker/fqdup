# Performance

## Paired-end merging

If you plan to merge gzipped reads, check the timings for compressed
input. In the [December retest](Merge-benchmarks.md#real-libraries-10-million-pairs-each),
fqdup had the shorter median time on both plain FASTQ libraries.
AdapterRemoval 3 had the shorter median on both gzip inputs. In the
[earlier experiment](Merge-benchmarks.md#speed-and-memory), fqdup had
the shorter median in all four comparisons. Both experiments used
10 million pairs per library and wrote uncompressed FASTQ.

For accuracy, see the [independent holdout](Merge-benchmarks.md#independent-holdout-m).
It compares 21 configurations of 11 programs on 400,000 simulated pairs
with known fragment sequences. The real libraries used for timing have
no such reference.

## Historical deduplication benchmarks

Sample `a88af16f35` contained 25.8 million ancient DNA reads merged
with fastp. Mean read length was about 91 bp. The reported 5′ damage
parameters were `d_max_5 ≈ 0.193` and `lambda_5 ≈ 0.25`. The files
were on NFS.

### How grouping and correction changed cluster counts

The first row gives the output of extension grouping. The next three
rows compare alternative ways of deduplicating those 5,582,073 reads.
These measurements predate the unified command.

| Historical configuration | Output groups or clusters | Wall time |
|------|----------------|-----------|
| Extension grouping of 25.8 million reads | 5,582,073 | ~25 s |
| Exact hashing | 3,531,821 | ~22 s |
| Damage-aware collapsing alone | 3,511,607 | ~31 s |
| Damage-aware collapsing with error correction | 3,510,151 | ~33 s |

Grouping reduced 25.8 million reads to 5.58 million groups, a reduction
of about 78.4%. Among the three deduplication runs, damage-aware
collapsing reduced the cluster count by 20,214 (0.57%) relative to exact
hashing. Adding error correction reduced it by another 1,456 (0.04%).
The counts alone cannot tell us how many differences arose from
deamination or PCR errors.

The run with damage estimation took about nine seconds longer than
the exact-hash run. Adding correction took about two more seconds.
These are differences between run times, so do not sum the three rows.

In v2.3.0, `derep` enables error correction by default. To compare
damage-aware collapsing with and without correction today, use
`--damage collapse` for the corrected run and
`--damage collapse --no-error-correct` for the other. Adding
`--error-correct` to the first command leaves its settings unchanged.

---

## Memory

Run a pilot on reads from the same library. Keep read length, thread
count and output compression fixed. Two libraries with similar compressed
file sizes can have very different numbers of distinct sequences, so
measure peak resident memory and temporary disk use separately.

| Stage | Quantity to measure | Planning consequence |
|---|---|---|
| `sort` | Bytes of uncompressed records | Set `--max-memory` and reserve temporary disk space. |
| `extend` | Distinct interior words in both orientations | A diverse library can have a much larger graph than a deeply sequenced target. |
| `derep` | Number of distinct sequences, total retained bases and candidate list lengths | Repeated reads increase counts. Novel reads also increase the size of the index. |

A simple calculation gives the space needed for the bases alone.
Suppose $\mathrm{U}$ distinct sequences have mean length $\mathrm{L}$
and contain only A, C, G and T. At two bits per base, four bases fit
in one byte. Ignoring padding, the sequences occupy

$$
\mathrm{M_{\mathrm{bases}}=\frac{U \times L}{4}\ \mathrm{bytes}.}
$$

For 12.5 million distinct sequences averaging 65 bases, the bases alone
take 203,125,000 bytes, about 203 MB. Offsets, qualities, counts,
ambiguity markers and the index all add to that figure. Use the pilot
to measure peak resident memory.

## Throughput and I/O

Time the command with the input and output compression you plan to use.
Divide the input count by elapsed seconds to report pairs per second
for paired input or reads per second for single input. Record the machine,
thread count, storage and whether the inputs were cached. On Linux,
GNU `time` also reports maximum resident set size and CPU time.

```bash
/usr/bin/time -v fqdup sort -i reads.fq.gz -o sorted.fq.gz \
    --max-memory 8G -t . -p 4
```

On Linux, divide the sum of user and system CPU time by elapsed time.
For example, 80 CPU seconds over 10 elapsed seconds means the process
occupied eight logical CPUs on average. To measure speedup, compare
elapsed times for the same workload at different thread counts.

[December merge timings](Merge-benchmarks.md#real-libraries-10-million-pairs-each) · [Earlier merge timings](Merge-benchmarks.md#speed-and-memory) · [Command reference](Usage.md)
