# How much memory will I need?

Take two libraries with the same number of reads and the same mean read length. In one we have sequenced many copies of a few fragments. In the other almost every fragment occurs once. Which one takes more memory to sort? Which one takes more memory to deduplicate?

[Sorting](Sort.md) works on all the records. [Deduplication](Derep.md) also has to index the distinct sequences. Start with the number of records, then count how many different sequences and words we have to store.

## Memory

| Step | What grows with the data? | What to measure |
|---|---|---|
| `merge` | Paired input, intermediate data and the requested output streams | Peak resident memory and peak temporary disk use separately |
| `sort` | Bytes in headers, sequences and qualities before compression | Run size, temporary files and memory above the `--max-memory` sort budget |
| `extend` | Different interior words and graph connections | Number of distinct words in both orientations |
| `derep` | Groups, retained bases, counts, candidate lists and requested membership data | Distinct sequences after filtering and peak memory of the selected model |

Let $U$ be the number of distinct sequences and $\ell_i$ their lengths. With A, C, G and T we need two bits per base. If we pack all sequences consecutively, the minimum number of whole bytes for this encoding is

$$
B_{\mathrm{bases}}=\left\lceil\frac{\sum_{i=1}^{U}\ell_i}{4}\right\rceil.
$$

If each sequence starts at a byte boundary we instead sum $\lceil\ell_i/4\rceil$ over sequences. For 12.5 million sequences of exactly 65 bases this gives 212.5 MB instead of 203.125 MB. We still have to account for offsets, ambiguous calls, qualities, counts and the index. Neither number predicts the resident memory of the process.

### What does the pair report cost?

Suppose we have $P$ raw pairs and $M$ merged records. To report on the $P-M$ missing pairs, the oriented model marks the ordinals of the merged pairs in a bitmap. It collects at most four 64-bit search keys per missing pair. It sorts and deduplicates these keys and indexes matching donors. It can then read the mates again and score one missing pair at a time.

The bitmap needs approximately $P/8$ bytes. Before collapsing equal keys the key payload is at most

$$
B_{\mathrm{keys}}\leq 4\times 8\times(P-M)\ \text{bytes}.
$$

With 10 million raw pairs and 5,513,418 merged reads this gives 1.25 MB for the bitmap and at most 143.57 MB of keys. The donor lists, vector capacity and existing family data are separate. These allocations reach their maxima at different times.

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

The two `cmp` checks gave identical files. Peak RSS increased by 21.4 MiB. The extra passes over the input cost time, particularly when we have to decompress it again. These are single measurements with the fqdup 3.0.0 code. Use them to plan a test with your library.

## Paired-end merging

For [merge benchmarks](Merge-benchmarks.md) we count **input pairs**. If a method retains fewer reads it may spend less time writing output. Compare the number of merged fragments, the two unmerged files and the orphans as well as elapsed time. Record which files were compressed and whether mate evidence was requested.

## Throughput and I/O

On Linux, use GNU `time` on the command you plan to run. Here we request four workers and put the temporary runs in the current directory.

```bash
/usr/bin/time -v fqdup sort -i reads.fq.gz -o sorted.fq.gz \
    --max-memory 8G -t . -p 4
```

For $N$ input records, elapsed seconds $t_p$ at $p$ threads, user CPU seconds $u$ and system CPU seconds $s$, calculate

$$
\text{records per second}=\frac{N}{t_p},\qquad
\text{mean CPUs in use}=\frac{u+s}{t_p}.
$$

Speedup is $t_1/t_p$. If a run uses 80 CPU seconds in 10 seconds of wall time, it occupies eight logical CPUs on average. We still need the single-thread time to calculate speedup.

The shared FASTQ reader inflates gzip on one thread with ISA-L when available and zlib otherwise. For compressed output the shared writer can use several threads with BGZF through htslib. Otherwise it uses ISA-L or zlib. The packaged paired-end merger has its own I/O path.

Repeat the measurement with the same records uncompressed. Keep the output format, node, disk, thread count and cache conditions fixed. A large change suggests testing decompression separately before assigning more threads to sequence processing.

[Choose a command](Usage.md) · [Read the merge comparison](Merge-benchmarks.md)
