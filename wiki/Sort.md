# fqdup sort

We have `merged.fq.gz` and want to [group duplicate fragments](Derep.md).
Two reads have the same identifier and different lane comments. Will
sorting let us find the right record in another file?

First check what came with the FASTQ. If we have the matching
[`evidence.bin`](Merge.md#what-the-evidence-file-contains), we keep
`merged.fq` in its original order and go straight to `derep --evidence`.
For the [merged-only workflow](Shotgun-and-capture.md#start-from-merged-reads-alone)
we can start here.

```bash
fqdup sort -i merged.fq.gz -o sorted.fq.gz --max-memory 8G -t . -p 4
```

We now have one FASTQ ordered by identifier. The sequences, quality
strings and header comments travel with their records. Sorting leaves
all copies in the file.

## Which records come first?

Let's make the problem small enough to see the whole answer.

```bash
printf '@read7 lane2\nA\n+\nI\n@read10\nC\n+\nI\n@read2\nG\n+\nI\n@read7 lane1\nT\n+\nI\n' > lanes.fq
fqdup sort -i lanes.fq -o lexical.fq --max-memory 1M -p 1
fqdup sort -i lanes.fq -o numeric.fq --max-memory 1M -p 1 -N
paste <(awk 'NR % 4 == 1' lexical.fq) <(awk 'NR % 4 == 1' numeric.fq)
```

The left column uses the default comparison. The right column uses `-N`.

```text
@read10       @read2
@read2        @read7 lane2
@read7 lane2  @read7 lane1
@read7 lane1  @read10
```

We remove the leading `@` for comparison and stop at the first space or
tab. Both lane records have the key `read7`. Lane 2 came first in the
input and stays first in both columns. If the second file lists lane 1
first, joining the sorted files row by row assigns the wrong sequence
to each lane. We need a shared identifier that distinguishes the lanes
or we can work on each lane separately. For raw mates we keep the
original synchronized pairs together for [merge](Merge.md).

To look for repeated identifiers in our default sort, we can count
adjacent equal tokens. This prints the multiplicity followed by the ID.

```bash
gzip -dc sorted.fq.gz | awk 'NR % 4 == 1 {print substr($1,2)}' | uniq -cd
```

Before joining files, compare IDs and multiplicities on both sides.
Use the same comparison on every input. An ID ending in `/1` stays
distinct from one ending in `/2`.

### How numeric suffixes work

In default order we compare the full token $s$ lexicographically,
so `read10` precedes `read2`. With `-N` we split $s$ into a prefix $u$
and its longest trailing string of decimal digits. Strip leading
zeroes from the digits, leaving one zero for an all-zero suffix.
Call the result $v$. An absent suffix stays empty.

If $i$ is the record's position in the input, the effective keys are

$$
K_{\mathrm{default}}=(s,i),\qquad
K_{\mathrm{natural}}=(u,|v|,v,i).
$$

Compare tuple fields from left to right, using byte order for strings.
Length followed by digit order compares integers of any width without
converting to a machine integer. Thus `read` precedes `read0`, and
`read007` and `read7` tie before we consider input position. The
`2` in `lane2_read10` stays in the prefix. Only the final `10` enters
the numeric comparison.

## External merge sort

### How much fits in memory?

The memory option gives a budget for sorting chunks. Let $x$ be the
integer supplied, $M$ the resulting number of whole MiB, and $p$ the
thread count. Suffixes are case insensitive.

$$
M=\begin{cases}
\lfloor x/1024\rfloor & \text{K},\\
x & \text{bare integer or M},\\
1024x & \text{G},\\
1024^2x & \text{T}.
\end{cases}
\qquad
B=\left\lfloor\frac{2^{20}M}{p}\right\rfloor.
$$

We need $M\ge1$ and $p\ge1$. Each buffer gets $B$ bytes. Our first
command gives each of four buffers 2 GiB. With `1536K` the entire
budget would be just 1 MiB after rounding.

For a record $r$ the sorter charges the byte lengths of its four
fields, excluding line endings, plus a descriptor and one sort index.

$$
w(r)=|h_r|+|s_r|+|p_r|+|q_r|
+\mathrm{sizeof}(\mathrm{ChunkRecord})+\mathrm{sizeof}(\mathrm{size\_t}).
$$

Here the third length includes the `+` and any text on that line.
The two object sizes depend on the build. We keep adding records
while $\sum_r w(r)\le B$. The first record that would exceed the
allowance starts the next chunk. If $w(r)>B$ even for an empty chunk,
increase `--max-memory` or reduce `-p`. This can matter for long reads.

### Why the lanes stay in order

The reader numbers chunks in input order. Up to $p-1$ workers sort
earlier chunks by key and position within the chunk. The reader sorts
the final chunk itself. With one thread it sorts every chunk. Each
sorted chunk becomes a plain FASTQ file called a run.

The merge opens the runs and puts the first unread record from each
in a heap. We write the smallest key, then take the next record from
that same run. For a tie, the lower run number wins. Even if the two
`read7` records fall in different chunks and the second worker finishes
first, lane 2 still comes out first. For one run and a plain output
file, the program tries to hard-link the run to the destination.

For $C$ nonempty runs of sizes $n_j$ with $n=\sum_j n_j$, sorting
takes $O(\sum_j n_j\log n_j)$ key comparisons. Merging $C>1$ runs
takes $O(n\log C)$ comparisons and keeps $O(C)$ run heads. Allow
open files for all runs and additional memory for file buffers, the
heap, the writer and allocator overhead. Process memory can exceed
the chunk budget.

## Options and temporary files

| Option | What we supply |
|---|---|
| `-i, --input FILE` | Required input FASTQ, plain or gzip |
| `-o, --output FILE` | Required output FASTQ, gzip for a `.gz` name |
| `--max-memory SIZE` | Required chunk budget, integer with optional `K`, `M`, `G` or `T` |
| `-p, --threads N` | Positive integer, defaults to hardware concurrency with a fallback of one |
| `-t, --temp-dir DIR` | Writable directory, defaults to the current directory |
| `-N, --natural` | Compare trailing digits numerically, off by default |
| `-h, --help`, `--help-advanced` | Show usage or additional options |

Allow space under `-t` for roughly the uncompressed FASTQ and room
for the output on its destination filesystem. Runs go in a private
`.fqdup-sort-XXXXXX` directory. Look in `fqdup-sort.log` under `-t`
for the per-buffer allowance and number of sorted runs. If we run
out of file descriptors, increasing the chunk budget can reduce
the number of runs we need to open together.

[Extend for grouping](Extend.md) · [Group duplicates](Derep.md)
