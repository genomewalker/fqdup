# `.fqcl` — fqdup cluster genealogy format

We have 35 reads and [derep](Derep.md) has kept one. Three reads carry a T
where the representative has an A. Two branches of the tree each say
`n_reads=3`. Do we have three observations of the T or six?

Let's make the small FASTQ used in `tests/derep_prior.sh`. We give all 31
copies of the most frequent sequence Phred 40 (`I`) and the other four
reads Phred 10 (`+`). The positions in the example start at zero.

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

We use the test's correction settings to reproduce its tree. Turning off
damage masking and reverse complementation lets us check the bases directly
against `tree.fq`. Choose the [family model](Family-models.md) for your
library separately.

## Reading a cluster

```bash
fqdup view -i run.fqcl
fqdup view -i run.fqcl --cluster 0
fqdup view -i run.fqcl --cluster 0 --json
fqdup view -i run.fqcl --dump-members
```

The root is node 0. Read each line of the tree as one change to its
immediate parent. Follow the indentation to see which changes travel
together. Here we label the nodes by the last change on the path so
we can find them regardless of the order of the two branches.

| Last change | Changes relative to the root | Subtree weight | Reads ending here |
|---|---|---:|---:|
| Root | None | 35 | 31 |
| T→A at 18 | 18 | 1 | 1 |
| A→T at 24 | 24 | 3 | 0 |
| G→C at 34 | 24, 34 | 3 | 2 |
| T→A at 40 | 24, 34, 40 | 1 | 1 |

Let $W(v)$ be the incoming edge's `n_reads` for node $v$, with
$W(0)$ equal to `n_members`. For the set $C(v)$ of immediate children,
the weight belonging to the node itself is

$$
w(v)=W(v)-\sum_{u\in C(v)} W(u).
$$

The root contributes $35-1-3=31$. The first change on the longer path
contributes $3-3=0$. We needed an intermediate node because the two
`child` reads differ from the root at **two** positions. The next node
contributes $3-1=2$ and the leaf contributes one. Thus $31+1+0+2+1=35$.
We saw the T at position 24 three times, always with the C at 34. We
should leave the sequence with just the T out of a list of observed
haplotypes. Whether these observations reflect a variant or a copying
error needs evidence beyond the tree.

### Following a member to its sequence

The first string in `member_ids` identifies the representative. Each
other string has the form `groupID@terminalNode`. The first number is an
internal group ID in this run. For `17@3`, start at node 3, follow the
incoming edges back to 0 and reverse the list. Starting with the decoded
root, check each reference base against the current sequence and replace
it with the alternate base. The index of the string in the list does
not tell us the node number. For example, a two-edit child can use nodes
1 and 2, followed by a sibling at node 3. Only 0, 2 and 3 then identify
observed groups.

For a root of length $L$ bases the writer compares the interior
$[a,b)$, where $a$ is the masked width at the left and $b=L-k_3$ for
right width $k_3$. With masking off, $a=0$ and $b=L$. Otherwise the
writer counts consecutive enabled mask positions starting at distance
zero, stopping at the first disabled position or the end of the mask.
For a run of $m$ enabled positions it takes $a=\min(m,L)$ and
$k_3=\min(m,L-a)$. This leaves no overlap between excluded ends.

A strand flip on a link toggles the orientation inherited from its
parent. For packed base codes $s_i$ in a group and orientation bit $r$
relative to the root, the code compared at $a\le i<b$ is

$$
B(s,r,i)=
\begin{cases}
s_i & r=0,\\
3-s_{a+b-1-i} & r=1.
\end{cases}
$$

The writer visits positions in increasing order and emits one edge for
each unequal pair of oriented codes. It requires equal lengths and a
positive number of edits equal to the recorded Hamming distance. For a
link with $d$ differences we get $d$ edges of the same subtree weight,
$d-1$ intermediate nodes and one terminal node. Only the first edge
can carry the link's score. Masked end differences have no edges.

## Count replay and genealogy

Keep `dedup.fq.gz` and `run.fqcl` together. To carry the 35 observations
into a new plain deduplication run, we can use

```bash
fqdup derep -i dedup.fq.gz --prior-fqcl run.fqcl \
    -o replay.fq.gz -c replay.counts.gz --damage off \
    --cluster-format replay.fqcl
gzip -dc replay.counts.gz
fqdup view -i replay.fqcl --cluster 0
```

Here the new input has one record of weight 35. The new tree has no
edges. Keep `run.fqcl` to inspect the four original groups.

For a family of surviving input rows $R$, let $q_j$ be 1 for an ordinary
row or its imported positive count on replay. If $G$ is the set of groups
in that family after initial grouping and before PCR correction, then

$$
\text{n_members}=\sum_{j\in R}q_j=\sum_v w(v),
\qquad
\text{n_after_damage}=|G|.
$$

In our two files these pairs of counts are $(35,4)$ and $(35,1)$.
`n_after_damage` is stored in the file and omitted from `view --cluster N --json`. In a tree written by this `derep` we can also count the member
strings, including the representative. A family with one group can have
many reads.

The representative string starts with `fqdup:rep:v1:`. For the exact
FASTQ header $H$ including the leading `@` and description, sequence
$S$ and quality string $Q$, the identifier uses

$$
h=\operatorname{XXH3\_128}(H\Vert\mathrm{LF}\Vert S\Vert\mathrm{LF}\Vert Q).
$$

Here $\Vert$ concatenates bytes and LF is byte 10. There is no plus
line or final newline in the hash input. Append the high and low 64-bit
words of $h$ in that order, each as 16 zero-padded lower-case hexadecimal
digits. Changing a description or quality can break the match even if
the sequence stays the same. Reordering intact records is fine.

Each input record consumes its identity once. The reader rejects missing,
invalid or duplicate identities, zero weights, inconsistent ordinals,
repeated or unmatched input rows and unused prior records. A version 3
file without these fingerprints can still be viewed. For count replay
use plain `derep` without extension groups or a family model requiring
original reads. New length filters can still remove records.

Writing `--cluster-format` requires substitution-only PCR correction.
It conflicts with `--no-error-correct`, `--errcor-adj-len` and
`--errcor-rescue-indels`. There is no gap operation in the tree.

## Version 3 wire format

The release reader accepts file version 3. See
`include/fqdup/cluster_format.hpp` and `src/cluster_format.cpp`.
Widths in `u16`, `u32` and `u64` are bits. Multi-byte values use
little-endian layout on the supported writer. Lengths are in bytes
unless explicitly given in bases.

| Region | Fields in order |
|---|---|
| Header | u32 magic, u32 version 3, u64 metadata length, JSON padded with spaces |
| Each frame | u32 byte count following this field, u8 type, payload |
| Footer | u64 absolute frame offsets, u64 cluster count, u32 CRC, u32 magic |

Both magic fields have value `0x4C434651`. On a little-endian host
the bytes on disk are `51 46 43 4C` in hexadecimal (ASCII `QFCL`).
Use the numeric constant when checking a file. The comment beside
`kMagic` spells the letters in a different order.

The writer reserves 8,192 metadata bytes and updates the counts on
close. Read the stored length. The metadata includes the input path,
tool version, input and cluster counts, library type, damage fit, mask
counts, correction settings, search loss counters, tiny block count
and optional QC. Every surviving root gets a frame in increasing
internal root ID order. `derep` numbers them from zero in footer order.

For a file of $F$ bytes with $N$ clusters, read the final 16 bytes to
get $N$, the CRC and trailing magic. The offset for cluster $j$ starts
at byte $F-16-8N+8j$ for $0\le j<N$. Seek to its value to read the
frame length, including the type byte. The CRC-32 covers only the $8N$
offset bytes, with reflected polynomial `0xEDB88320` and initial and
final XOR values `0xFFFFFFFF`. Keep separate file checksums for archival
integrity.

### Full payload and base packing

Type 0 contains the following fields.

1. u64 cluster ID, then u32 flags, `n_members`, `n_after_damage` and
   length $L$ in bases, each of the latter four fields a u32.
2. The packed sequence in $\lceil L/4\rceil$ bytes.
3. u32 quality length followed by that many bytes. `derep` leaves it empty.
4. u32 edge count followed by 20 bytes per edge. Each edge stores u32
   source, u32 destination, u16 zero-based position, u8 reference code,
   u8 alternate code, u32 subtree weight and a float32 score. NaN marks
   an unevaluated score.
5. Eight bytes for the 5′ C→T track followed by eight for the 3′ G→A
   track. The format allocates one byte per fraction scaled by 255.
   `derep` leaves both tracks zero. The [viewer](View.md) counts
   substitutions directly.
6. u32 member string count, then a u32 byte length and the bytes of
   each string, without a terminator.

For position $0\le i<L$ and packed bytes $P$, decode

$$
s_i=\left\lfloor
\frac{P_{\lfloor i/4\rfloor}}{2^{6-2(i\bmod 4)}}
\right\rfloor\bmod 4.
$$

Codes 0 through 3 mean A, C, G and T. The first four bases of our root,
`CAGC`, give $1\cdot64+0\cdot16+2\cdot4+1=73$. Its 60 bases occupy
15 bytes.

| Flag | Meaning |
|---|---|
| `0x01` | Member identifiers present |
| `0x02` | Quality data present |
| `0x04` | A correction link used reverse complementation |
| `0x08` | Root cannot be used as a sequence key |

An N can occupy the same bits as A. Retain the counts and identifiers
for a flagged root, and exclude its tree from sequence searches and
end bundles. Earlier writers could lose the distinction. Recreate
the file from the input reads if this matters. Even a usable root may
differ in orientation or masked positions from the representative.

### Compact and compressed frames

Type 1 stores a u64 cluster ID, u16 length in bases, packed sequence,
u16 string length and the optional string. Both counts are implicitly
one. The only possible flag is `0x01` for a nonempty string. The writer
requires weight one, no edges or qualities, zero tracks, no other flags
and at most one string. Both lengths must fit in 16 bits. A flagged
ambiguous singleton therefore needs a full payload.

For other records with the default `zstd` setting, a full payload of
at least 512 bytes becomes type 2. A u32 uncompressed byte count precedes
the level 3 Zstandard stream. Decompress it and read the type 0 layout.

[Inspect a cluster](View.md) · [Family decisions](Family-models.md)
