# fqdup sort

`fqdup sort` orders FASTQ records by read identifier. Use it before joining files by ID or when starting the [merged-only workflow](Shotgun-and-capture.md#start-from-merged-reads-alone). With a saved `evidence.bin`, keep the original merge order and skip this step.

```bash
fqdup sort -i merged.fq.gz -o sorted.fq.gz --max-memory 8G -t . -p 4
```

Use `-t` to put the temporary files on a filesystem with room for uncompressed reads. The working memory budget controls chunking. Allow additional room for decompression buffers, worker queues and the output writer.

## Which records come first?

The key excludes the leading `@` and stops at the first space or tab. Header comments stay in the output.

| Order | First | Second |
|---|---|---|
| Default, lexicographic | `read10` | `read2` |
| `-N`, numeric suffix | `read2` | `read10` |

Equal keys retain input order. For synchronized joins, use the same ordering on every input. Check that the identifier sets match. Sorting cannot replace a missing mate or distinguish identifiers that differ only after whitespace.

## External merge sort

The reader fills a bounded chunk, sorts its records and writes the sorted run to temporary storage. The merge keeps the next record of each run in a heap. After emitting the smallest key, it replaces that entry from the same run. Earlier runs win ties.

With $\mathrm{n}$ records and $\mathrm{C}$ sorted runs, the merge uses $\mathrm{O(n\log C)}$ comparisons and keeps $\mathrm{O(C)}$ run heads. Increasing the chunk budget reduces the number of runs. It cannot remove the need to read and write the records.

[Extend for grouping](Extend.md) · [Group duplicates](Derep.md)
