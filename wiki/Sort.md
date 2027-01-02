# fqdup sort

Sort a [merged shotgun FASTQ](Shotgun-and-capture.md#start-from-merged-reads-alone)
by read ID. Each record keeps its comments, sequence and qualities.
All copies remain in the output.

```bash
fqdup sort -i merged.fq.gz -o sorted.fq.gz --max-memory 8G -t . -p 4
```

If you have [mate evidence](Merge.md#what-the-evidence-file-contains),
keep the merged FASTQ in its original order for [`derep --evidence`](Derep.md).
Keep raw pairs synchronized for [merge](Merge.md).

<a name="which-records-come-first"></a>
## Record order

Compare the default order (left) with `-N` (right).

```bash
printf '@read7 lane2\nA\n+\nI\n@read10\nC\n+\nI\n@read2\nG\n+\nI\n@read7 lane1\nT\n+\nI\n' > lanes.fq
fqdup sort -i lanes.fq -o lexical.fq --max-memory 1M -p 1
fqdup sort -i lanes.fq -o numeric.fq --max-memory 1M -p 1 -N
paste <(awk 'NR % 4 == 1' lexical.fq) <(awk 'NR % 4 == 1' numeric.fq)
```

```text
@read10       @read2
@read2        @read7 lane2
@read7 lane2  @read7 lane1
@read7 lane1  @read10
```

The [ID](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/sort.cpp#L54-L58) excludes the leading `@` and ends at the first space
or tab. Both lane records have ID `read7`, so lane 2 stays first.
If another file lists lane 1 first, a row-by-row join will swap the lanes.
Use distinct IDs or process lanes separately. Suffixes `/1` and `/2`
remain distinct.

Before joining, compare IDs and multiplicities using the same sort order.
This command lists repeated IDs in a default sort.

```bash
gzip -dc sorted.fq.gz | awk 'NR % 4 == 1 {print substr($1,2)}' | uniq -cd
```

### How numeric suffixes work

The [comparator](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/sort.cpp#L62-L91) uses the full ID $s$ by default.
With `-N`, let $u$ be the prefix before the final run of decimal digits.
Strip leading zeroes from that run to get $v$, keeping one zero for an
all-zero suffix. A missing suffix stays empty. For input position $i$,
the effective keys are

$$
K_{\mathrm{default}}=(s,i),\qquad
K_{\mathrm{natural}}=(u,|v|,v,i).
$$

Strings compare in byte order. Comparing length before digits handles
arbitrarily long numbers. With `-N`, `read` precedes `read0`, `read007`
ties with `read7`, and only `10` is numeric in `lane2_read10`.

## External merge sort

<a name="how-much-fits-in-memory"></a>
### Memory budget

For integer $x$, the [size parser](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/sort.cpp#L32-L51) converts case-insensitive
units to whole MiB $M$. The [buffer allowance](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/sort.cpp#L184-L188) is $B$ bytes
per thread for $p$ threads, with $M,p\ge1$.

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

For example, `8G -p 4` allows 2 GiB per buffer. `1536K` rounds down
to 1 MiB total.

The [chunk buffer](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/sort.cpp#L118-L133) charges the four FASTQ field lengths
without line endings, including the full `+` line, plus two build-dependent sizes.

$$
w(r)=|h_r|+|s_r|+|p_r|+|q_r|
+\mathrm{sizeof}(\mathrm{ChunkRecord})+b_{\mathrm{index}}.
$$

Here $b_{\mathrm{index}}$ is `sizeof(size_t)`. A chunk holds records while $\sum_r w(r)\le B$. The first record that
would exceed $B$ [starts the next chunk](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/sort.cpp#L247-L255). If one record exceeds
$B$, increase `--max-memory` or reduce `-p`.

### Why the lanes stay in order

The reader [numbers runs in input order](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/sort.cpp#L226-L255). Up to $p-1$ workers
sort earlier chunks. The reader sorts the last chunk, or all chunks with
`-p 1`. Each [run](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/sort.cpp#L136-L148) is plain FASTQ with ties broken by input
position. The [heap merge](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/sort.cpp#L269-L308) breaks ties by run number.
For one run and plain file output, it tries a hard link first.

**Theoretical bounds.** For $C$ nonempty runs of sizes $n_j$ and
$n=\sum_j n_j$, sorting takes $O(\sum_j n_j\log n_j)$ key comparisons.
Merging $C\gt1$ runs takes $O(n\log C)$ comparisons and keeps $O(C)$ run
heads. File buffers, the heap, the writer and allocation overhead can
push memory use above the chunk budget.

## Options and temporary files

| Option | Meaning |
|---|---|
| `-i, --input FILE` | Required input FASTQ, plain or gzip |
| `-o, --output FILE` | Required output FASTQ, gzip for a `.gz` name |
| `--max-memory SIZE` | Required chunk budget, integer with optional `K`, `M`, `G` or `T` |
| `-p, --threads N` | Positive integer, defaults to hardware concurrency with a fallback of one |
| `-t, --temp-dir DIR` | Writable directory, defaults to the current directory |
| `-N, --natural` | Compare trailing digits numerically, off by default |
| `-h, --help`, `--help-advanced` | Show usage or additional options |


Reserve space under `-t` for roughly the uncompressed FASTQ, plus space
at the destination for output. Runs use a [private directory](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/sort.cpp#L155-L166)
named `.fqdup-sort-XXXXXX`. Check `fqdup-sort.log` under `-t` for the
buffer allowance and run count. All runs open together. A larger budget
can reduce the number of file descriptors needed.

[Extend for grouping](Extend.md) · [Group duplicates](Derep.md)
