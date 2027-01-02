# `.fqcl` — fqdup cluster genealogy format

[`derep`](Derep.md) saves one tree per surviving family. Each edge
records a substitution and the number of reads below it. Consecutive
edges can describe the same reads.

This [35-read example](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/tests/derep_prior.sh#L40-L58) uses 31 copies of the root at Phred 40
(`I`) and four other reads at Phred 10 (`+`). Positions start at zero.

```bash
awk '
function change(s,p,b) { return substr(s,1,p) b substr(s,p+2) }
function reads(name,s,n,q,   i,j,qual) {
    for (j=1; j<=length(s); j++) qual=qual q
    for (i=1; i<=n; i++) printf "@%s.%d note\n%s\n+\n%s\n",name,i,s,qual
}
BEGIN {
    s="CAGCAAGCTGACCCGTTCTGCAGCATGGCCATTTGCGACATACTCCGCGTGCAAGGTACT"
    x=change(change(s,24,"T"),34,"C")
    reads("root",s,31,"I")
    reads("child",x,2,"+")
    reads("sibling",change(s,18,"A"),1,"+")
    reads("grandchild",change(x,40,"A"),1,"+")
}' > tree.fq

fqdup derep -i tree.fq -o dedup.fq.gz -c counts.gz -p 2 \
    --damage off --no-revcomp --errcor-legacy-veto \
    --errcor-snp-threshold 0.9 --cluster-format run.fqcl
gzip -dc counts.gz
```

The [test settings](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/tests/derep_prior.sh#L169-L178) disable damage masking and reverse
complementation so you can compare bases directly with `tree.fq`.
Choose the [family model](Family-models.md) for your library separately.

## Reading a cluster

```bash
fqdup view -i run.fqcl
fqdup view -i run.fqcl --cluster 0
fqdup view -i run.fqcl --cluster 0 --json
fqdup view -i run.fqcl --dump-members
```

Node 0 is the root. Each indented change applies to its immediate parent.
The table identifies each node by the final change on its path.

| Last change | Changes relative to the root | Subtree weight | Reads ending here |
|---|---|---:|---:|
| Root | None | 35 | 31 |
| T→A at 18 | 18 | 1 | 1 |
| A→T at 24 | 24 | 3 | 0 |
| G→C at 34 | 24, 34 | 3 | 2 |
| T→A at 40 | 24, 34, 40 | 1 | 1 |


The [writer](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L1004-L1033) sums weights from children to parents.
Let $W(v)$ be the incoming edge's `n_reads`, with $W(0)$ equal to
`n_members`. To recover support at node $v$, subtract the weights of
its immediate children $C(v)$.

$$
w(v)=W(v)-\sum_{u\in C(v)} W(u).
$$

The root contributes $35-1-3=31$ reads. The two-edit child needs
an intermediate node at 24 with $3-3=0$ reads of its own. All three
reads with T at 24 also carry C at 34. Two end there and one continues
to 40. Counting each read once gives $31+1+0+2+1=35$.

### Following a member to its sequence

The first [member string](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L1003-L1033) identifies the representative.
The others have the form `groupID@terminalNode`. For `17@3`, find
node 3 and trace its parents back to 0. Starting from the decoded root,
apply those edits in root-to-child order, checking each reference base.
The group ID is local to the run. Intermediate nodes have no member string.

For length $L$, the writer compares the interior $[a,b)$ with $b=L-k_3$.
The [mask widths](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/damage_keys.hpp#L76-L83) are zero when masking is off. Otherwise,
let $m$ count consecutive enabled positions from distance zero to the
first disabled position or the end of the mask. Then
$a=\min(m,L)$ and $k_3=\min(m,L-a)$, so the excluded ends never overlap.

A strand flip [toggles the parent's orientation](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L1006-L1014) for the
child. For packed codes $s_i$ and orientation bit $r$ relative to the
root, the [comparison](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L867-L884) at $a\le i\lt b$ uses

$$
B(s,r,i)=
\begin{cases}
s_i & r=0,\\
3-s_{a+b-1-i} & r=1.
\end{cases}
$$

The [edit writer](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L881-L900) visits unequal positions in increasing
order. It requires equal lengths and a positive edit count matching
the recorded Hamming distance $d$. Each link yields $d$ edges with
the same subtree weight, $d-1$ intermediate nodes and one terminal
node. Only the first edge can carry the score. Masked ends contribute
no edits.

## Count replay and genealogy

Keep `dedup.fq.gz` and `run.fqcl` together. Use `--prior-fqcl` to
carry counts into another plain deduplication run.

```bash
fqdup derep -i dedup.fq.gz --prior-fqcl run.fqcl \
    -o replay.fq.gz -c replay.counts.gz --damage off \
    --cluster-format replay.fqcl
gzip -dc replay.counts.gz
fqdup view -i replay.fqcl --cluster 0
```

The single input record now has weight 35. The new tree has no edges.
Keep the original file to inspect the four groups.

For a family of retained rows $R$, let $q_j$ be the [row weight](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L597-L617),
one or the imported count. Let $G$ contain its groups before PCR
correction. The [stored counts](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L989-L1023) are $N_{\mathrm{members}}$ (`n_members`) and $N_{\mathrm{groups}}$ (`n_after_damage`).

$$
N_{\mathrm{members}}=\sum_{j\in R}q_j=\sum_v w(v),
\qquad
N_{\mathrm{groups}}=|G|.
$$

The example changes from $(35,4)$ to $(35,1)$ on replay.
`view --cluster N --json` omits `n_after_damage`. In a tree written by
`derep`, counting member strings including the representative gives
the same group count.

The [representative ID](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L392-L409) uses `XXH3_128` ($H_{128}$) on the exact FASTQ header $H$
including `@` and description, sequence $S$ and quality string $Q$.

$$
h=H_{128}(H\Vert\mathrm{LF}\Vert S\Vert\mathrm{LF}\Vert Q).
$$

$\Vert$ concatenates bytes. LF is byte 10. The hash omits the plus
line and final newline. The ID starts with `fqdup:rep:v1:` followed
by the high and low words, each 16 zero-padded lowercase hexadecimal
digits.

[Replay](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L411-L451) matches the fingerprint and sequence length once
per record. Reordering intact records is safe. Changing a description
or quality can break the match. Missing, invalid or duplicate IDs,
zero weights, inconsistent ordinals, repeated or unmatched rows and
[unused records](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L547-L550) cause errors. Older version 3 files without
fingerprints remain viewable. Length filters apply after matching.

Use plain `derep` for replay, without [extension groups](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L1786-L1787)
or [models requiring original reads](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L1900-L1907).
Writing `--cluster-format` requires substitution-only PCR correction
and conflicts with `--no-error-correct`, `--errcor-adj-len` and
`--errcor-rescue-indels`.

## Version 3 wire format

The [reader](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/cluster_format.cpp#L469-L498) accepts version 3. Integer widths are in bits,
lengths in bytes unless marked as bases. The [writer](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/cluster_format.cpp#L126-L140) uses
native byte order, little-endian on supported hosts.

| Region | Fields in order |
|---|---|
| Header | u32 magic, u32 version 3, u64 metadata length, JSON padded with spaces |
| Each frame | u32 byte count following this field, u8 type, payload |
| Footer | u64 absolute frame offsets, u64 cluster count, u32 CRC, u32 magic |


Both [magic fields](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/cluster_format.hpp#L27-L29) equal `0x4C434651`. The little-endian
bytes are `51 46 43 4C` (ASCII `QFCL`).

Read the stored metadata length. The [header](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/cluster_format.cpp#L355-L378) reserves
8,192 bytes for [JSON](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/cluster_format.cpp#L302-L337) including input path, version,
counts, library type, damage fit, masks, correction settings, search
losses and optional QC. The writer [updates counts on close](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/cluster_format.cpp#L420-L444).
[Surviving roots](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L977-L995) get consecutive cluster IDs from zero
in increasing internal root ID order.

For a file of $F$ bytes, the last 16 bytes give cluster count $N$,
CRC and trailing magic. From the [footer layout](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/cluster_format.cpp#L483-L510), the
offset entry for cluster $j$ starts at $F-16-8N+8j$ for $0\le j\lt N$.
Seek to its value to read the frame length, which includes the type byte.
[CRC-32](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/cluster_format.cpp#L284-L298) covers only the $8N$ offset bytes, with reflected
polynomial `0xEDB88320` and initial and final XOR values `0xFFFFFFFF`.
Use a separate checksum for the whole file.

### Full payload and base packing

[Type 0](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/cluster_format.cpp#L208-L240) stores these fields in order.

1. u64 cluster ID, then four u32 values for flags, `n_members`,
   `n_after_damage` and length $L$ in bases.
2. [Packed sequence](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L986-L996) in $\lceil L/4\rceil$ bytes.
3. u32 quality length followed by that many bytes. `derep` leaves it empty.
4. u32 edge count followed by [20 bytes per edge](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/cluster_format.hpp#L45-L54). Each edge
   stores u32 source, u32 destination, u16 zero-based position, u8
   reference code, u8 alternate code, u32 subtree weight and a float32
   score. NaN marks an unevaluated score.
5. [Two eight-byte tracks](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/cluster_format.hpp#L57-L60) for 5′ C→T then 3′ G→A, each
   fraction scaled by 255. [`derep`](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L996-L1001) leaves both zero.
   The [viewer](View.md) counts substitutions directly.
6. u32 member string count, then a u32 byte length and the bytes of
   each string without a terminator.

For packed bytes $P$ and $0\le i\lt L$, the [decoder](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/cluster_format.cpp#L461-L467) uses

$$
s_i=\left\lfloor
\frac{P_{\lfloor i/4\rfloor}}{2^{6-2(i\bmod 4)}}
\right\rfloor\bmod 4.
$$

Codes 0 through 3 mean A, C, G and T. For example, the root starts
with `CAGC`, giving $1\cdot64+0\cdot16+2\cdot4+1=73$. Its 60 bases
occupy 15 bytes.

| Flag | Meaning |
|---|---|
| `0x01` | Member identifiers present |
| `0x02` | Quality data present |
| `0x04` | A correction link used reverse complementation |
| `0x08` | Root cannot be used as a sequence key |


N and A can share packed bits. [Flag `0x08`](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/cluster_format.hpp#L76-L82) excludes the
tree from sequence searches and bundles while preserving counts and IDs.
Recreate older files if they lack the flag and ambiguity matters.
Even a usable root may differ in orientation or masked positions from
the representative.

### Compact and compressed frames

[Type 1](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/cluster_format.cpp#L169-L204) stores a u64 cluster ID, u16 length in bases,
packed sequence, u16 string length and optional string. Both counts
are implicitly one. A nonempty string sets `0x01`. The
[eligibility test](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/cluster_format.cpp#L149-L161) requires weight one, no edges or
qualities, zero tracks, no other flags and at most one string. Both
lengths must fit in 16 bits. A flagged ambiguous singleton needs a
full payload.

With the [default `zstd` setting](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/cluster_format.hpp#L109-L112), full payloads of at
least [512 bytes](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/cluster_format.hpp#L35-L42) use [type 2](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/cluster_format.cpp#L394-L414). A u32 uncompressed
byte count precedes the level 3 Zstandard stream. Decompress it to
read the type 0 layout.

[Inspect a cluster](View.md) · [Family decisions](Family-models.md)
