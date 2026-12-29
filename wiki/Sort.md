# fqdup sort

`fqdup sort` orders FASTQ records by read identifier. Use it before joining files by ID or when starting the [merged-only workflow](Shotgun-and-capture.md#start-from-merged-reads-alone). With a saved `evidence.bin`, keep the original merge order and skip this step.

```bash
fqdup sort -i merged.fq.gz -o sorted.fq.gz --max-memory 8G -t . -p 4
```

Choose a temporary directory with `-t` and allow space for uncompressed reads. The memory budget controls chunk size. Leave additional memory for decompression buffers, worker queues and the output writer.

## Which records come first?

The key excludes the leading `@` and stops at the first space or tab. Header comments stay in the output.

| Order | First | Second |
|---|---|---|
| Default, lexicographic | `read10` | `read2` |
| `-N`, numeric suffix | `read2` | `read10` |

Equal keys retain input order. For example, `@read7 lane1` and `@read7 lane2` both sort as `read7`. If two files list those records in opposite orders, sorting leaves them mismatched. Before joining, check that IDs and their multiplicities agree and use the same ordering on every input.

## External merge sort

The reader fills a chunk, sorts it and writes the result to temporary storage. A heap keeps the first unread record from each sorted run. After writing the smallest key, the merger takes another record from that run. Earlier runs win ties.

With $\mathrm{n}$ records and $\mathrm{C}$ sorted runs, merging multiple runs takes $\mathrm{O(n\log C)}$ comparisons and keeps $\mathrm{O(C)}$ run heads. A larger chunk budget can reduce the number of runs. All records still have to be read and written.

[Extend for grouping](Extend.md) · [Group duplicates](Derep.md)
