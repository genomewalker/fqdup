# fqdup view

Save the cluster tree when you [deduplicate](Derep.md) merged shotgun
reads with their matching [mate evidence](Merge.md). The representative
FASTQ alone cannot recover the tree.

```bash
fqdup derep -i paired/merged.fq --evidence paired/evidence.bin \
    --cluster-format clusters.fqcl -o dedup.fq.gz
fqdup view -i clusters.fqcl
fqdup view -i clusters.fqcl --top-members 10
fqdup view -i clusters.fqcl --top-edges 10
fqdup view -i clusters.fqcl --html clusters.html
```

With just `-i` or `--input`, `view` prints the cluster count and metadata.
Use an ID from a ranking to inspect one family.

## Read the tree

These commands use `run.fqcl` from the [35-read example](cluster-format.md).

```bash
fqdup view -i run.fqcl
fqdup view -i run.fqcl --top-members 10
fqdup view -i run.fqcl --cluster 0
fqdup view -i run.fqcl --staircase 0
```

Node 0 is the packed root. Its strand or masked bases can differ from
the FASTQ representative. Each edge changes one base of its immediate
parent. Positions start at zero in the root orientation.

In the [staircase](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/view.cpp#L161-L192), dots match the **root**. Letters show
differences. Only four columns vary in this example.

| Row | 18 | 24 | 34 | 40 | Subtree weight |
|---|---|---|---|---|---:|
| Root sequence | T | A | G | T | 35 |
| Sibling | A | . | . | . | 1 |
| First step towards child | . | T | . | . | 3 |
| Child | . | T | C | . | 3 |
| Grandchild | . | T | C | A | 1 |


All three reads with T at 24 also carry C at 34. Subtracting the
outgoing weight from the incoming weight leaves $3-3=0$ reads with
just T at 24. Check [node support](cluster-format.md#reading-a-cluster)
before treating a row as an observed sequence.

If a path edits the same position twice, the [staircase](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/view.cpp#L104-L119)
walks back toward the root, so the earlier edit wins. The
[lookup index](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/view.cpp#L849-L865) applies edits from parent to child.

<a name="which-families-do-we-see"></a>
### Ranking families

For cluster $j$, let $N_j$ be `n_members` (including imported counts).
The [writer](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L881-L900) emits one edge per substitution. A link from
absorbed group $g$ to its parent with $d_g$ differences thus contributes
$d_g$ to the total

$$
E_j=\sum_{g\ \mathrm{absorbed\ in}\ j} d_g.
$$

[Rankings](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/view.cpp#L234-L265) return $\min(N,J)$ of $J$ clusters for positive
$N$, largest first by $N_j$ (`--top-members`) or $E_j$ (`--top-edges`).
Ties don't expand the list. The example has 35 members, four edges and
five nodes. The grandchild's [depth](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/view.cpp#L288-L323) is three edges from the root.

```bash
fqdup view -i clusters.fqcl --top-edges 20 --html changes.html
fqdup view -i clusters.fqcl --top-members 10 --end-k 12 --json
```

The self-contained [HTML report](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/view.cpp#L1011-L1015) defaults to the 50
largest families by member count. Choose one ranking per command.
Either ranking selects a biased sample for library-wide error estimates.

<a name="which-changes-are-near-the-ends"></a>
### Terminal substitutions

For length $L$ and edge position $0\le p\lt L$, the [report](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/fqcl_viz.js#L28-L33)
uses fixed [15-base windows](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/view.cpp#L39-L44). Write $[P]$ for 1 if $P$ holds
and 0 otherwise.

$$
I_5(p)=[p\lt15],\qquad I_3(p)=[L-1-p\lt15].
$$

The [edge totals](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/fqcl_viz.js#L464-L477) are $\sum_e I_5(p_e)$, $\sum_e I_3(p_e)$
and $\sum_e(1-I_5(p_e))(1-I_3(p_e))$ for the 5′ end, 3′ end and
interior. For reference base $x_e$ and alternate $y_e$, the
[damage-like counts](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/view.cpp#L326-L343) are

$$
D_5=\sum_e I_5(p_e)[x_e=C][y_e=T],
\qquad
D_3=\sum_e I_3(p_e)[x_e=G][y_e=A].
$$

Each edge counts once per applicable window regardless of subtree weight.
For $L=20$, positions 5–14 overlap. A C→T at 8 adds to both terminal
totals and only $D_5$. All four edits in the 60-base example are interior.

The [report](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/fqcl_viz.js#L23-L27) classifies remaining A↔G and C↔T changes as
transitions and other substitutions as transversions. These windows
are independent of the [damage mask](Damage.md).

<a name="how-many-edges-have-a-score"></a>
### Edge scores

```bash
fqdup view -i run.fqcl --cluster 0 --json
fqdup view -i run.fqcl --staircase 0 --json
```

[JSON](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/view.cpp#L344-L347) treats zero as a valid score and reports nonfinite
values as `score: null` with `score_evaluated: false`. Only the
[first edge](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L886-L896) of a link can carry its score. Interpret it
using the run's model. [Standard correction](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1109-L1141) can store a
[likelihood score](PCR-Error-Correction.md). [Family models](Family-models.md)
pass the [link's `log_bf`](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L1471-L1479) to the writer.

For the displayed cluster, let $S$ contain edges with finite scores $s_e$.
The [histogram](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/fqcl_viz.js#L397-L430) counts edges per bin $B$ and computes the
mean for nonempty $S$.

$$
n_B=\sum_{e\in S}[s_e\in B],
\qquad
\bar s=\frac{\sum_{e\in S}s_e}{|S|}.
$$

The plot marks zero and the mean. It requests 20 ticks for bin boundaries
over $[\min(\min s_e-0.5,-3),\max(\max s_e+0.5,3)]$. The
[summary](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/fqcl_viz.js#L447-L450) gives $|S|$ of $E_j$, the mean and the observed
range. With no scores, the report omits the mean. Rejected proposals
are absent from the file.

## Counting bundles

Group surviving roots by length and sequence ends.

```bash
fqdup view -i clusters.fqcl --bundle
fqdup view -i clusters.fqcl --bundle --end-k 12 --min-bundle-size 2
```

Copy the hexadecimal key from the second command without `0x` and
keep the same `--end-k`.

```bash
fqdup view -i clusters.fqcl --bundle-staircase HEX --end-k 12
```

[Bundle size](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/view.cpp#L195-L217) counts roots per key. The minimum defaults
to 2. Use `--min-bundle-size 1` to include lone roots. Both the minimum
and requested end length $K$ must be positive integers. `view` defaults
to $K=16$ and records `end_k` in top-query JSON.

For $L\gt0$, the [effective end length](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/bundle_key.hpp#L25-L32) is
$k=\max(1,\min(K,\lfloor L/2\rfloor))$. A 20-base root contributes
ten bases per end by default. A one-base root uses that base twice.
The empty sequence has key zero.

Let $u,v$ be the first and last $k$ decoded bases in stored orientation.
For ASCII bytes $x_i$, the [64-bit FNV-1a hash](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/bundle_key.hpp#L12-L19) is
$H(x)=h_{|x|}$, with $\oplus$ denoting bitwise XOR.

$$
h_0=\mathtt{cbf29ce484222325}_{16},
\qquad
h_{i+1}=((h_i\oplus x_i)\cdot\mathtt{100000001b3}_{16})\bmod 2^{64}.
$$

The [bundle key](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/bundle_key.hpp#L23-L32) prints as 16 hexadecimal digits.

$$
K_L=H(u)\oplus
\left((H(v)\cdot\mathtt{9E3779B97F4A7C15}_{16})\bmod 2^{64}\right)
\oplus (2L).
$$

Distinct molecules can share ends, and hashes can collide. Compare the
interiors. Even at `--end-k 12`, counts can differ from the
[`derep` calculation](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L48-L59), which uses eligible groups before correction.

N and A can share packed bits. For flagged roots, `view` keeps counts
and IDs, returns a null sequence or key in relevant JSON queries and
leaves the staircase empty. [Bundle JSON](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/view.cpp#L421-L454) counts
`unkeyable_roots` separately from keys below the minimum. Older files
may lack this flag.

## Why a lookup can return −1

```bash
fqdup view -i clusters.fqcl --member-of reads.fq.gz
fqdup view -i clusters.fqcl --dump-members
fqdup view -i clusters.fqcl --dump-members --json
```

For uppercase sequence $x$ from query $s$, reverse complement $r(x)$
and XXH3 128-bit hash $H$, the [lookup key](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/view.cpp#L793-L824) is

$$
F(s)=\left(|x|,\min\lbrace H(x),H(r(x))\rbrace\right).
$$

Compare high words first, then low words. Reverse complementation maps
non-ACGT symbols to N. The [index](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/view.cpp#L836-L878) includes every reconstructed
node of each usable, nonempty root. The first cluster for a key wins.
A masked relative can miss every node and return `-1`. The inferred
sequence with just T at 24 can match even though no read had that
sequence. A hit alone cannot establish read provenance.

[`--member-of`](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/view.cpp#L886-L906) prints tab-separated read name and cluster
ID. Names omit the leading `@` or `>` and stop at the first space or tab.
`--dump-members` prints cluster ID and stored member string per line.
These identify representatives and groups, without original read names.
With `--json`, the dump gives one object per line with `cluster_id` and
`members`. Other JSON queries use the `fqdup.view.v1` envelope with
`fqcl`, `query` and `data`. [Staircase JSON](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/view.cpp#L354-L381) lists differences
from the root under `mutations`.

[Cluster file format](cluster-format.md) · [Family decisions](Family-models.md)
