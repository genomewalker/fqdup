# fqdup view

In our [35-read example](cluster-format.md) two reads differ from the
most frequent sequence at positions 24 and 34. Did we also see a read
with just the change at 24? Let's open `run.fqcl` from that example.

```bash
fqdup view -i run.fqcl
fqdup view -i run.fqcl --top-members 10
fqdup view -i run.fqcl --cluster 0
fqdup view -i run.fqcl --staircase 0
```

If you want to follow along with your own library, save the tree when
you run [derep](Derep.md). For example, with the original merged reads
and the matching mate evidence from [merge](Merge.md), run

```bash
fqdup derep -i paired/merged.fq --evidence paired/evidence.bin \
    --cluster-format clusters.fqcl -o dedup.fq.gz
fqdup view -i clusters.fqcl
fqdup view -i clusters.fqcl --top-members 10
fqdup view -i clusters.fqcl --top-edges 10
fqdup view -i clusters.fqcl --html clusters.html
```

Use `-i` or `--input` with the cluster file. Without a query we get
the cluster count and metadata. Check the input name and library settings
before comparing runs. The representative FASTQ alone cannot recover
the tree. For a larger file, substitute an ID from the ranking for 0.

## Read the tree

The root, node 0, is the packed sequence used for grouping. Its strand
or masked bases can differ from the representative in the FASTQ.
Each edge changes one base of its immediate parent. Positions start
at zero in the root orientation. In the staircase a dot means the base
matches the **root**. A letter shows the base we get after applying
every change on the path.

Here are just the four columns of `run.fqcl` where at least one row
differs. We have labelled each row by the change that led to it.

| Row | 18 | 24 | 34 | 40 | Subtree weight |
|---|---|---|---|---|---:|
| Root sequence | T | A | G | T | 35 |
| Sibling | A | . | . | . | 1 |
| First step towards child | . | T | . | . | 3 |
| Child | . | T | C | . | 3 |
| Grandchild | . | T | C | A | 1 |

The first step has three reads below it. All three continue to the
next step, leaving $3-3=0$ at the first one. We have no read with just
the T at 24. This matters if we want to take sequences from the display
and align them. Check the [terminal nodes](cluster-format.md#reading-a-cluster)
first. A staircase includes intermediate sequences inferred while
writing the edits.

More generally, for a node with incoming weight $W$ and immediate
outgoing weights $W_1,\ldots,W_k$, its own support is
$W-\sum_{i=1}^{k}W_i$. Use `n_members` as the incoming weight of the
root. A root with ten reads and a single branch of weight three has
seven reads of its own. Imported counts contribute to these weights.

### Which families do we see?

For cluster $j$ let $N_j$ be `n_members` and let $d_g$ be the number of
substitutions linking an absorbed group $g$ to its assigned parent.
The number of edges is

$$
E_j=\sum_{g\ \mathrm{absorbed\ in}\ j} d_g.
$$

`--top-members N` sorts by decreasing $N_j$ and `--top-edges N` by
decreasing $E_j$. For $J$ clusters and positive integer $N$, we get
$\min(N,J)$ rows. The comparison uses only the chosen count. A tie
does not expand the list. Our example has 35 members, four edges
and five nodes, including the root. Depth counts edges from the root,
so the grandchild is at depth three.

```bash
fqdup view -i clusters.fqcl --top-edges 20 --html changes.html
fqdup view -i clusters.fqcl --top-members 10 --end-k 12 --json
```

The self-contained HTML report includes the 50 largest families by
member count by default. Choose one ranking per command. Selecting
by edge count helps us find long paths. Neither selection gives a
representative sample for estimating a library-wide error rate.

### Which changes are near the ends?

For a sequence of length $L$ bases and an edge at $0\le p<L$, distances
from the 5′ and 3′ ends are $p$ and $L-1-p$. Write $[P]$ for 1 when
$P$ holds and 0 otherwise. The report uses fixed windows of 15 bases.

$$
I_5(p)=[p<15],\qquad I_3(p)=[L-1-p<15].
$$

For edge $e$ let $x_e$ and $y_e$ be the reference and alternate bases
and $p_e$ its position. The terminal totals are $\sum_e I_5(p_e)$ and
$\sum_e I_3(p_e)$. The interior total is
$\sum_e(1-I_5(p_e))(1-I_3(p_e))$. The damage-like counts are

$$
D_5=\sum_e I_5(p_e)[x_e=C][y_e=T],
\qquad
D_3=\sum_e I_3(p_e)[x_e=G][y_e=A].
$$

An edge counts once per applicable window, whatever its subtree weight.
For $L=20$, positions 5 through 14 belong to both windows. A C→T at
position 8 increases both terminal totals and only $D_5$. A G→A there
increases only $D_3$ of the two damage-like counts. All four changes
in our 60-base example are interior. After identifying damage-like
edges the report groups remaining A↔G and C↔T changes as transitions
and other substitutions as transversions. These descriptive windows
play no part in fitting a [damage mask](Damage.md).

### How many edges have a score?

```bash
fqdup view -i run.fqcl --cluster 0 --json
fqdup view -i run.fqcl --staircase 0 --json
```

A finite score of zero is a measurement. A missing or nonfinite score
appears as `score: null` with `score_evaluated: false`. Only the first
edge of a multi-base link can carry its score. Use the model recorded
for the run to interpret the value. The standard correction path can
store its [likelihood score](PCR-Error-Correction.md), while the
[family models](Family-models.md) pass their link score to the writer.

For the displayed cluster let $S$ contain the edges with finite scores
$s_e$. The report shows $|S|$ scored out of $E_j$ edges. For a histogram
bin $B$ and nonempty $S$ we have

$$
n_B=\sum_{e\in S}[s_e\in B],
\qquad
\bar s=\frac{\sum_{e\in S}s_e}{|S|}.
$$

The range is the smallest through largest finite score. The plot marks
zero and the mean. It extends from $\min(\min s_e-0.5,-3)$ to
$\max(\max s_e+0.5,3)$ and uses the plotting scale's ticks for bin
boundaries with a request for 20 ticks. With no scored edges we get
a message and no mean. Scores and counts here describe recorded links.
We cannot estimate the fraction of proposals rejected from this file.

## Counting bundles

We can look for surviving families of the same length with similar ends.

```bash
fqdup view -i clusters.fqcl --bundle
fqdup view -i clusters.fqcl --bundle --end-k 12 --min-bundle-size 2
```

Copy a hexadecimal key from the first column of the second command
and keep the same `--end-k` when we open it.

```bash
fqdup view -i clusters.fqcl --bundle-staircase HEX --end-k 12
```

Replace `HEX` with the printed digits, without a `0x` prefix.
The bundle size is the number of roots with that key. The default
minimum is 2. Set `--min-bundle-size 1` to include lone roots. Both
the minimum and requested end length $K$ must be positive integers.
`view` defaults to $K=16$ and records `end_k` in the top-query JSON.

For $L>0$ the effective number of bases per end is
$k=\max(1,\min(K,\lfloor L/2\rfloor))$. A 20-base root contributes
ten bases per end at the default setting. A one-base root uses that
base twice. The empty sequence has key zero.

To reproduce the key, take the first and last $k$ decoded bases in
stored orientation as strings $u$ and $v$. For a string $x$ use the
64-bit FNV-1a hash $H(x)=h_{|x|}$ with ASCII bytes $x_i$, bitwise XOR
$\oplus$ and hexadecimal constants

$$
h_0=\mathtt{cbf29ce484222325}_{16},
\qquad
h_{i+1}=((h_i\oplus x_i)\cdot\mathtt{100000001b3}_{16})\bmod 2^{64}.
$$

The key printed as 16 hexadecimal digits is

$$
K_L=H(u)\oplus
\left((H(v)\cdot\mathtt{9E3779B97F4A7C15}_{16})\bmod 2^{64}\right)
\oplus (2L).
$$

A shared key is a reason to compare the interiors. Distinct molecules
can share ends and hashes can collide. The recurrence fit in `derep`
uses candidate parents earlier in the analysis and defaults to 12
bases per end. Even with `--end-k 12` its counts can differ from ours.

A root with an N can have the same packed sequence as one with an A.
For a root flagged as unusable, `view` keeps counts and IDs, returns
a null sequence and bundle key in the relevant JSON queries, and
leaves the staircase empty. The bundle report counts these roots under
`unkeyable_roots` separately from keys below the minimum size. Older
files may lack the flag. Recreate them from the original reads if
ambiguity could affect the result.

## Why a lookup can return −1

```bash
fqdup view -i clusters.fqcl --member-of reads.fq.gz
fqdup view -i clusters.fqcl --dump-members
fqdup view -i clusters.fqcl --dump-members --json
```

For query sequence $s$ let $x$ be its uppercase form, $r(x)$ its reverse
complement and $H$ here the XXH3 128-bit hash. The lookup key is

$$
F(s)=\left(|x|,\min\{H(x),H(r(x))\}\right).
$$

The comparison uses the high word first and the low word to break ties.
Reverse complementation maps non-ACGT symbols to N. The index includes
all reconstructed nodes of each nonempty, usable root. The first
cluster indexed for a key wins. A masked relative can differ from
every node and give `-1`. The inferred row with only the T at 24
could give a hit even though none of our reads had that sequence.
Use a hit to find a tree to inspect. It cannot establish read provenance.

`--member-of` always prints tab-separated read name and cluster ID.
It removes the leading `@` or `>` and stops the name at the first
space or tab. `--dump-members` prints cluster ID and stored member
string, one pair per line. Those strings identify representatives and
internal groups, without the original names. With `--json` the dump is
one JSON object per line with `cluster_id` and `members`. Other JSON
queries use the `fqdup.view.v1` envelope with `fqcl`, `query` and `data`.
The staircase lists differences from the root under `mutations`.

[Cluster file format](cluster-format.md) · [Family decisions](Family-models.md)
