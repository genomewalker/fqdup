# Family models and mate evidence

[Choose a model](Derep.md#other-family-models) · [Standard correction](PCR-Error-Correction.md) · [Worked workflow](Shotgun-and-capture.md)

A singleton differs by two bases from a sequence seen several times.
Can the search find that sequence? If it can, do the base calls justify
joining the singleton to its family? The first answer depends on how the
index divides the read. The second depends on the family model.

## Why the search finds a candidate

Consider two strings of the same length that differ by at most $\mathrm{d}$ substitutions. Partition both at the same boundaries into $\mathrm{d+1}$ nonempty blocks. Each substitution can spoil only one block. At least one block must match exactly. This is the pigeonhole principle.

For a 30-base read with G→C substitutions at zero-based offsets 4 and 16, the `auto` and `capture` searches divide each sequence into three blocks of ten bases.

```text
Block      Parent       Child
 0–9       ACCTGATTAC   ACCTCATTAC
10–19      GAGTCCGTCA   GAGTCCCTCA
20–29      TATGCCAGTA   TATGCCAGTA
```

The last block retrieves the parent even if the two mismatches have very
high quality. fqdup then checks the bases. Many unrelated reads can share
a block in a low-complexity region. An insertion can shift the remaining
blocks and falls outside this proof. The searches below require eligible
A, C, G and T sequences of equal length.

| Search path | What the index looks up | What limits the search |
|---|---|---|
| Standard, uncapped | A projection of the interior sequence for each allowed orientation | Only substitutions that preserve the projection qualify |
| Standard, capped | All six pairs of four blocks. Two substitutions leave at least two blocks intact | `--errcor-bucket-cap` can truncate a posting list and lose an eligible match |
| `auto` and `capture` | Three blocks for up to two substitutions, for lengths of at least 30 | A singleton child needs a founder with multiple copies |
| `oriented` and `guarded` | One-substitution neighbors from 21 bases, then four blocks for isolated singletons from 30 bases | Rescue considers up to three substitutions and stops after 4,096 posting visits |

The standard projection maps A and T to one class and C and G to the other. The allowed A↔T and C↔G substitutions preserve every projected bit. One lookup per orientation suffices for the projected search. The [standard correction derivation](PCR-Error-Correction.md) explains the interior mask, the distance bound and the parent test.

The three-block search counts each candidate once per orientation, at
its first matching block. For singleton rescue, `oriented` and `guarded`
use the first 32 bases of each block, or the whole block if shorter.
Every exact block match shares that prefix. A common prefix can also
retrieve many unsuitable sequences. The 4,097th visit cancels rescue for
that singleton, even if an earlier hit looked promising. Repeated hits
and hits that fail the distance check both consume the budget.

The oriented model checks 21-base contexts at other fragment lengths
for evidence of a recurring allele. It can therefore separate variants
even when a chain of one-base changes connects them.

## Comparing a singleton with a founder

In `auto` and `capture`, a founder is a sequence group with at least two
copies. Let $\mathrm{x}$ be a singleton, $\mathrm{y}$ a possible founder and
$\mathrm{L}$ their common length. For child quality $\mathrm{Q_j}$ use
$\mathrm{e_j=\min(0.75,10^{-Q_j/10})}$. The cap makes a random call
uninformative. Under a symmetric substitution model the odds of one
specific wrong call relative to a correct call are

$$
\mathrm{t_j=\frac{e_j}{3(1-e_j)}, \qquad
R_y=\prod_{j:x_j\ne y_j} t_j.}
$$

$\mathrm{R_y}$ compares the founder to a template identical to the child. One mismatch at Q10 contributes about 0.037. At Q30 it contributes about 0.000334. High-quality disagreements are much harder to explain as errors.

Now allow a genuine change to the founder at one site. Average over the
three possible alternative template bases and divide by the likelihood
under the unchanged founder. At a matching site all three alternatives
would require a call error. At a mismatch one alternative would explain
the observed base exactly. The resulting ratios are

$$
\mathrm{a_j=t_j\quad\mathrm{if}\quad x_j=y_j,\qquad
a_j=\frac{3-e_j}{3e_j}\quad\mathrm{if}\quad x_j\ne y_j.}
$$

Average over all possible single sites and then over all distinct pairs
of sites. The stronger alternative has relative likelihood

$$
\mathrm{V=\max\left(\frac{\sum_j a_j}{L},
\frac{2\sum_{j=2}^{L}a_j\sum_{i=1}^{j-1}a_i}{L(L-1)}\right).}
$$

The pair sum needs one pass. Before adding $\mathrm{a_j}$ to the running sum, multiply it by the sum of earlier terms and add that product to the pair sum. All terms are nonnegative, so the first alternative can rule out attachment as soon as its sum reaches $\mathrm{L}$.

Exactly one candidate must pass the composition and substitution checks
with $\mathrm{V<1}$. Rank all candidate placements within two substitutions by
$\mathrm{R_y}$, including those that fail these checks. The qualifying
placement must rank first and beat the runner-up by the following margin

$$
\mathrm{R_{\mathrm{best}}(1-V)>R_{\mathrm{second}}.}
$$

For example, if $\mathrm{V=0.8}$, the winner must have more than five
times the runner-up's likelihood. Transitions cannot support attachment. A link
with a G↔T or C↔A change needs another accepted child of the same founder
without either change and with no shared mismatch positions.

## Why composition matters

A fragment made almost entirely of one base has very few distinct permutations. For counts $\mathrm{n_b}$ of each base, define the log of that number and the size of the substitution neighborhood as

$$
\mathrm{H=\log\frac{L!}{\prod_b n_b!},
\qquad B_d=\sum_{r=0}^{d}\binom{L}{r}3^r.}
$$

Count every unordered pair of eligible groups of the same length across
all lengths of at least 30 bases. Double that total if reverse complements
are allowed. This gives the run-wide comparison count $\mathrm{T}$. For
example, three groups of length 40 and two of length 50 give four pairs,
or eight comparisons with both orientations.

For an observed distance $\mathrm{d}$ of one or two, both strings must
satisfy $\mathrm{H\geq\log(T\times B_d/0.01)}$. This screens chance
neighbors under a model that permutes bases while preserving composition.
Genomic repeats can violate that assumption.

## Capture and recurrent variants

In a capture library, independent molecules can share endpoints. After the founder competition, `capture` checks whether the evidence at a differing position could outweigh the founder support. For each founder copy $\mathrm{i}$, take its worst base error probability $\mathrm{e_i^{\star}}$ and accumulate the conservative support

$$
\mathrm{D=\sum_i 2^{-24}\left\lfloor
2^{24}\left(1-\frac{e_i^{\star}}{3(1-e_i^{\star})}\right)
\right\rfloor.}
$$

A difference with $\mathrm{a_j-1\geq D}$ keeps the singleton separate.
The same applies if another sequence within one or two substitutions of
the founder carries the same alternate base at the same position. That
second sequence can provide corroboration even if it never joins the family.

## What the original mates can establish

The `guarded` model checks oriented families against [saved or raw mate evidence](Derep.md#protecting-rare-changes-with-the-original-reads).
Let $\mathrm{N}$ be the family size before revision and $\mathrm{L}$ the
fragment length. At a differing site covered by both mates, the guard
uses the strongest concordant support among the child copies, measured
in whole bits $\mathrm{b}$. It vetoes the join when

$$
\mathrm{2^b>3\times L\times N.}
$$

For $\mathrm{L=60}$ and $\mathrm{N=10}$, the threshold is 1,800. Ten bits are insufficient. Eleven bits veto the link. A disagreement between mates cannot provide this concordant support.

When only one mate covers each differing site, let $\mathrm{k}$ count
child copies and $\mathrm{d}$ count differences. Each observation contributes
$\mathrm{\lfloor\log_2(3(1-e)/e)\rfloor}$ bits for error probability
$\mathrm{e}$. The stored sum saturates at 127 bits per site. Let $\mathrm{S}$
sum those site scores.

**One copy, one difference.** When $\mathrm{k=d=1}$, the guard never
vetoes a join on single-mate evidence, regardless of quality. For the
remaining singly covered cases, the guard vetoes the join only if

$$
\mathrm{S>\log_2\left[k(k+1)d(d+1)3^d
\binom{N}{k}\binom{L}{d}\right].}
$$

Two reads of the same molecule can corroborate a base call. Establishing
that two independent molecules carry the allele requires other evidence.

### Source for v2.3.0

[Standard search](https://github.com/genomewalker/fqdup/blob/v2.3.0/src/derep_detail/phase3_error_correct.inc) · [Quality and capture](https://github.com/genomewalker/fqdup/blob/v2.3.0/src/derep_detail/quality_families.hpp) · [Oriented families](https://github.com/genomewalker/fqdup/blob/v2.3.0/src/derep_detail/oriented.hpp) · [Mate guard](https://github.com/genomewalker/fqdup/blob/v2.3.0/src/derep_detail/mate_guard.hpp)
