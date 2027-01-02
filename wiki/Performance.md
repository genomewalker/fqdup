# Memory and runtime

[Sort](Sort.md) processes every record. For [derep](Derep.md), the number of distinct sequences also matters.

## Memory

| Step | What grows with the data? | What to measure |
|---|---|---|
| `merge` | Paired input, intermediate data and the requested output streams | Peak resident memory and peak temporary disk use separately |
| `sort` | Bytes in headers, sequences and qualities before compression | Run size, temporary files and memory above the `--max-memory` sort budget |
| `extend` | Different interior words and graph connections | Number of distinct words in both orientations |
| `derep` | Groups, retained bases, counts, candidate lists and requested membership data | Distinct sequences after filtering and peak memory of the selected model |

The [sequence arena](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/arena.hpp#L389-L419) packs four bases per byte. Each of the $U$ sequences starts on a byte boundary. For lengths $\ell_i$, the packed bases occupy

$$
B_{\mathrm{bases}}=\sum_{i=1}^{U}\left\lceil\frac{\ell_i}{4}\right\rceil.
$$

A 65 bp sequence takes 17 bytes. For 12.5 million such sequences the payload is 212.5 MB. Offsets, lengths, eligibility flags, counts and the index require additional memory.

### Pair report

For $P$ raw pairs and $M$ merged records, [report_pair_links](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/pair_links.cpp#L190-L222) marks missing pairs in a bitmap and collects up to four 64-bit keys per missing pair. The bitmap takes about $P/8$ bytes. Before deduplication the key payload satisfies

$$
B_{\mathrm{keys}}\leq 32(P-M)\ \text{bytes}.
$$

For 10 million raw pairs and 5,513,418 merged reads this gives 1.25 MB for the bitmap and at most 143.57 MB for keys. The program indexes matching donors and [rereads the mates](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/pair_links.cpp#L266-L290) to score one missing pair at a time.

We measured both commands on the same node with six threads and plain FASTQ files. Both runs wrote representatives and a cluster file. The second also wrote 4,486,582 rows to the report.

```bash
/usr/bin/time -v fqdup derep -p 6 -i merged.fq --family-model oriented \
    -o plain.fq --cluster-format plain.fqcl
/usr/bin/time -v fqdup derep -p 6 -i merged.fq --family-model oriented \
    -o linked.fq --cluster-format linked.fqcl \
    --mate1 R1.fq --mate2 R2.fq --pair-links links.tsv
cmp plain.fq linked.fq
cmp plain.fqcl linked.fqcl
```

| Output requested | Wall time (s) | Peak RSS (KiB) | Peak RSS (GiB) |
|---|---:|---:|---:|
| FASTQ and families | 61.14 | 1,082,784 | 1.03 |
| Same files and pair report | 113.30 | 1,104,660 | 1.05 |

Both `cmp` checks passed. The report added 21.4 MiB to peak RSS and 52.16 seconds to elapsed time in this single comparison with fqdup 3.0.0.

## Paired-end merging

Compare [merge benchmarks](Merge-benchmarks.md) in input pairs per second. Record the compression settings, mate evidence option and output counts. A program that discards more reads also writes less data.

## Throughput and I/O

Measure wall time, CPU time and peak resident memory with GNU `time`.

```bash
/usr/bin/time -v fqdup sort -i reads.fq.gz -o sorted.fq.gz \
    --max-memory 8G -t . -p 4
```

For $N$ input records, elapsed seconds $t_p$ at $p$ threads, user CPU seconds $u$ and system CPU seconds $s$, calculate

$$
\text{records per second}=\frac{N}{t_p},\qquad
\text{mean CPUs in use}=\frac{u+s}{t_p}.
$$

A run using 80 CPU seconds in 10 seconds averages eight logical CPUs. Measuring speedup $t_1/t_p$ also requires a single-thread run.

The shared FASTQ reader inflates gzip on one thread with ISA-L when available and zlib otherwise. For compressed output the shared writer can use several threads with BGZF through htslib. Otherwise it uses ISA-L or zlib. The packaged paired-end merger has its own I/O path.

Repeat the measurement with the same records uncompressed. Keep the output format, node, disk, thread count and cache conditions fixed. A large change suggests testing decompression separately before assigning more threads to sequence processing.

[Choose a command](Usage.md) · [Read the merge comparison](Merge-benchmarks.md)
