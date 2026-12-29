# Family models and mate evidence

[Choose a model](Derep.md#other-family-models) · [Standard correction](PCR-Error-Correction.md) · [Worked workflow](Shotgun-and-capture.md)

Two different questions govern a duplicate call. Can the index find a plausible parent for this sequence? Does the evidence justify removing the child as an independent molecule? A guarantee about the search answers only the first question.

## Why the search finds a candidate

Consider two strings of the same length that differ by at most $\mathrm{d}$ substitutions. Partition both at the same boundaries into $\mathrm{d+1}$ nonempty blocks. Each substitution can spoil only one block. At least one block must match exactly. This is the pigeonhole principle.

For a 30-base read with substitutions at zero-based offsets 4 and 16, an index of three 10-base blocks can recover the parent through the last block.

```text
Block      Parent       Child
 0–9       ACCTGATTAC   ACCTAATTAC
10–19      GAGTCCGTCA   GAGTCCATCA
20–29      TATGCCAGTA   TATGCCAGTA
```

The index retrieves candidates. fqdup checks the bases before admitting an edge. A shared block alone says little in a low-complexity region. An insertion shifting the block boundaries falls outside this proof.

| Search path | What the index looks up | What limits the search |
|---|---|---|
| Standard, uncapped | A projection of the interior sequence for each allowed orientation | Only substitutions that preserve the projection qualify |
| Standard, capped | All six pairs of four blocks. Two substitutions leave at least two blocks intact | `--errcor-bucket-cap` can truncate a posting list and lose an eligible match |
| `auto` and `capture` | Three blocks for up to two substitutions, for lengths of at least 30 | A singleton child needs a founder with multiple copies |
| `oriented` and `guarded` | One-substitution neighbors, then four blocks for isolated singletons up to distance three | Orientation, sequence context and subsequent evidence checks restrict the edges |

The standard projection maps A and T to one class and C and G to the other. The allowed A↔T and C↔G substitutions preserve every projected bit. One lookup per orientation suffices for the projected search. The [standard correction derivation](PCR-Error-Correction.md) explains the interior mask, the distance bound and the parent test.

The three-block search counts a candidate once, at its first matching block. The oriented search can use a prefix of each block as a key. Shorter keys increase the number of candidates to verify while retaining every exact block match. The oriented model also checks 21-base contexts observed at other fragment lengths for evidence of a recurring allele.

## Comparing a singleton with a founder

The following calculation applies to `auto` and `capture`. Let $\mathrm{x}$ be a singleton, $\mathrm{y}$ a possible founder, $\mathrm{L}$ their common length and $\mathrm{e_j}$ the error probability from the child's quality at position $\mathrm{j}$. Under a symmetric substitution model the odds of one specific wrong call relative to a correct call are

$$
\mathrm{t_j=\frac{e_j}{3(1-e_j)}, \qquad
R_y=\prod_{j:x_j\ne y_j} t_j.}
$$

$\mathrm{R_y}$ compares the founder to a template identical to the child. One mismatch at Q10 contributes about 0.037. At Q30 it contributes about 0.000334. High-quality disagreements are much harder to explain as errors.

A second calculation asks whether one or two genuine differences could explain the data. Averaging over the three alternative bases at a site gives

$$
\mathrm{a_j=\begin{cases}
\mathrm{t_j} & \mathrm{x_j=y_j},\\
\mathrm{(3-e_j)/(3e_j)} & \mathrm{x_j\ne y_j}.
\end{cases}}
$$

The stronger of the one-site and two-site alternatives has relative likelihood

$$
\mathrm{V=\max\left(\frac{\sum_j a_j}{L},
\frac{2\sum_{j=2}^{L}a_j\sum_{i=1}^{j-1}a_i}{L(L-1)}\right).}
$$

The pair sum needs one pass. Before adding $\mathrm{a_j}$ to the running sum, multiply it by the sum of earlier terms and add that product to the pair sum. All terms are nonnegative, so the first alternative can rule out attachment as soon as its sum reaches $\mathrm{L}$.

Only one candidate may have adequate support. It must have $\mathrm{V<1}$, win the relative likelihood comparison and satisfy

$$
\mathrm{R_{\mathrm{best}}(1-V)>R_{\mathrm{second}}.}
$$

Even a rival that fails another screen can narrow the margin. Substitution chemistry also matters. The search excludes transition explanations here and requires extra evidence for oxidation-like differences.

## Why composition matters

A fragment made almost entirely of one base has very few distinct permutations. For counts $\mathrm{n_b}$ of each base, define the log of that number and the size of the substitution neighborhood as

$$
\mathrm{H=\log\frac{L!}{\prod_b n_b!},
\qquad B_d=\sum_{r=0}^{d}\binom{L}{r}3^r.}
$$

For $\mathrm{T}$ possible same-length comparisons including allowed orientations, both strings must satisfy $\mathrm{H\geq\log(TB_d/0.01)}$. This screens chance neighbors under a composition-preserving null. Repeated genomic sequence can violate that null. Passing the screen cannot establish molecular identity.

## Capture and recurrent variants

In a capture library, independent molecules can share endpoints. After the founder competition, `capture` checks whether the evidence at a differing position could outweigh the founder support. For each founder copy $\mathrm{i}$, take its worst base error probability $\mathrm{e_i^{\star}}$ and accumulate the conservative support

$$
\mathrm{D=\sum_i 2^{-24}\left\lfloor
2^{24}\left(1-\frac{e_i^{\star}}{3(1-e_i^{\star})}\right)
\right\rfloor.}
$$

A difference with $\mathrm{a_j-1\geq D}$ vetoes the attachment. The model also checks local recurrence. A veto retains the candidate as a separate observation. Neither abundance nor a shared endpoint alone identifies a PCR copy.

## What the original mates can establish

The `guarded` path revisits proposed links using [evidence from merge](Derep.md#protecting-rare-changes-with-the-original-reads). Let $\mathrm{N}$ be the family size before revision and $\mathrm{L}$ the fragment length. At a differing site covered by both mates, the guard compares conservative whole bits of concordant support $\mathrm{b}$ with the number of opportunities for a change.

$$
\mathrm{2^b>3LN}
$$

For $\mathrm{L=60}$ and $\mathrm{N=10}$, the threshold is 1,800. Ten bits are insufficient. Eleven bits veto the link. A disagreement between mates cannot provide this concordant support.

When all differences have single coverage, let $\mathrm{k}$ count child copies, $\mathrm{d}$ count differences and $\mathrm{S}$ sum the whole bits of support. An observation contributes a discretized version of $\mathrm{\log_2(3(1-e)/e)}$. The guard uses a stricter multiplicity penalty

$$
\mathrm{S>\log_2\left[k(k+1)d(d+1)3^d
\binom{N}{k}\binom{L}{d}\right].}
$$

One single-covered difference on one child copy cannot veto the link. Two reads of the same molecule can corroborate a base call. They do not establish that the allele arose on two independent molecules.

### Source for v2.3.0

[Standard search](https://github.com/genomewalker/fqdup/blob/v2.3.0/src/derep_detail/phase3_error_correct.inc) · [Quality and capture](https://github.com/genomewalker/fqdup/blob/v2.3.0/src/derep_detail/quality_families.hpp) · [Oriented families](https://github.com/genomewalker/fqdup/blob/v2.3.0/src/derep_detail/oriented.hpp) · [Mate guard](https://github.com/genomewalker/fqdup/blob/v2.3.0/src/derep_detail/mate_guard.hpp)
