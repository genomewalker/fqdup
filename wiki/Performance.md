# Performance

## Paired-end merging

The [merge benchmark](Merge-benchmarks.md) compares 21 configurations
of 11 programs on 400,000 simulated pairs. Its separate
[real-data measurements](Merge-benchmarks.md#speed-and-memory) compare
fqdup with AdapterRemoval 3 on 10 million pairs per library. They report
elapsed time, run-to-run variation and process-tree memory for plain
and compressed input.

## Historical deduplication benchmarks

All benchmarks were run on sample `a88af16f35`, 25.8 M fastp-merged reads
(from paired-end sequencing), mean read length ~91 bp, ancient DNA with
`d_max_5 ≈ 0.193`, `lambda_5 ≈ 0.25`. Storage: NFS-mounted.

### Full pipeline: deduplication quality

The full pipeline runs three steps. Numbers shown are for the merged read file
at each stage. These historical measurements predate the unified command.

| Step | Unique clusters | Wall time |
|------|----------------|-----------|
| extension grouping (25.8 M merged reads in) | 5,582,073 | ~25 s |
| `derep` standard (exact hash) | 3,531,821 | ~22 s |
| `derep --damage collapse` | 3,511,607 | ~31 s |
| `derep --damage collapse --error-correct` | 3,510,151 | ~33 s |

- extension grouping reduces 25.8 M merged reads to 5.58 M unique (78.4% structural dedup)
- `derep --damage collapse` merges a further 20,214 clusters split by terminal
  deamination (−0.6% vs standard)
- `--error-correct` absorbs 1,456 PCR-error clusters (−0.04% vs damage-auto only;
  C↔T and G↔A mismatches are protected as potential damage signal)

Pass 0 (full-scan damage estimation) adds ~9 seconds. Phase 3 (error
correction) adds ~2 seconds, it runs in memory on the Pass 1 index with no
additional I/O.

---

## Memory

Choose a pilot from the same library and keep read length, thread count and output compression fixed. Peak resident memory includes indexes and temporary buffers. Compressed file size alone predicts neither.

| Stage | Quantity to measure | Planning consequence |
|---|---|---|
| `sort` | Bytes of uncompressed records | Set `--max-memory` and reserve temporary disk space. |
| `extend` | Distinct interior words in both orientations | A diverse library can have a much larger graph than a deeply sequenced target. |
| `derep` | Number of distinct sequences, total retained bases and candidate list lengths | Repeated reads increase counts. Novel reads also increase the size of the index. |

For $\mathrm{U}$ distinct sequences of mean length $\mathrm{L}$, storing only four unambiguous bases at two bits per base takes approximately

$$
\mathrm{M_{\mathrm{bases}}=\frac{UL}{4}\ \mathrm{bytes}.}
$$

With 12.5 million unique 65-base sequences this is about 203 MB before offsets, qualities, counts, ambiguity markers and index entries. It is a storage example, not a prediction of peak RSS.

## Throughput and I/O

Measure the command that actually produces the files you plan to keep. Report pairs per second for paired input and reads per second for single input. Record the thread count, machine, storage, compression and whether the inputs were cached.

```bash
/usr/bin/time -v fqdup sort -i reads.fq.gz -o sorted.fq.gz \
    --max-memory 8G -t . -p 4
```

On Linux, compare elapsed time, user plus system CPU time and maximum resident set size. Eight seconds of CPU per second of elapsed time means an average of eight occupied logical CPUs. It does not guarantee eightfold speedup.

[Merge comparisons](Merge-benchmarks.md#speed-and-memory) · [Command reference](Usage.md)
