# How fqdup merges paired reads

[Command and files](Merge.md) · [Benchmark against 10 other programs](Merge-benchmarks.md)

fqdup first tries to reconstruct a fragment from both mates. When the evidence is ambiguous, keeping the mates separate prevents a false join. The next decision is how far each surviving mate can extend before its expected errors outweigh the extra sequence.

[Placement](#place-the-mates-before-quality-trimming) · [Short overlaps](#test-short-overlaps-against-competing-placements) · [Consensus](#call-bases-in-a-merged-fragment) · [Trimming](#trim-mates-that-remain-separate)

## Place the mates before quality trimming

Read 2 comes from the opposite strand. Reverse-complementing it puts both
reads in the same orientation. For two 75-base reads from a 120-base
fragment, the shared sequence spans 30 bases.

```text
Bases      1–45      46–75      76–120
R1         =========|======|
RC(R2)              |======|=========
                     30 bp
```

For an end-to-end overlap of width $\mathrm{w}$ with no adapter read-through, the
fragment length is

$$
\mathrm{L = n_1 + n_2 - w.}
$$

Here $\mathrm{n_1}$ and $\mathrm{n_2}$ are the mate lengths. If the fragment is shorter
than a read, sequencing can continue into adapter. The aligner also
considers placements with adapter sequence beyond the fragment boundary.
Those bases do not belong in the reconstructed molecule.

Trimming both reads first could remove the only evidence for an overlap.
fqdup checks the original reads first. A fast path handles exact agreement.
The general path compares ungapped placements using the AdapterRemoval
alignment code. For its ordinary overlap test, let $\mathrm{c}$ count aligned
columns with two called bases and $\mathrm{d}$ count mismatches among them. The
alignment must support a merge, have positive score and satisfy

$$
\mathrm{c \ge 11, \qquad d \le \lfloor 0.08c \rfloor.}
$$

With 30 called columns the allowance is two mismatches. With 12 it is zero. Equal scores favor the longer alignment, then fewer ambiguous columns. A competing placement in a repeat can veto a join. A pair that narrowly fails this [ordinary alignment test](https://github.com/genomewalker/fqdup/blob/f08f2068ba89b64bef314b0a0308ef8a3b8ccd33/src/balanced/native/alignment.cpp#L109-L154) can receive a second check that accounts for low-quality disagreements.

## Test short overlaps against competing placements

A short exact match can occur by chance. For the 10-base test, fqdup
compares that placement with **all** other end overlaps and with no
overlap. Write $\mathrm{n=\min(n_1,n_2)}$. At a called column, convert each Phred
score $\mathrm{Q}$ to an error probability $\mathrm{e(Q)=\min(0.75,10^{-Q/10})}$.
Assuming independent errors and equal probabilities for the three wrong
bases, the probability of agreement given a common source base is

$$
\mathrm{p=(1-e_1)(1-e_2)+\frac{e_1e_2}{3}.}
$$

The first term covers two correct calls. The second covers two errors
that select the same wrong base. Unrelated uniform bases agree with
probability $1/4$. For a mismatch, the corresponding probabilities are $\mathrm{1-p_i}$ and $\mathrm{3/4}$. Divide the probability under a shared base by the probability under unrelated bases to get the evidence at each position.

| Mate observations at position *i* | Likelihood ratio |
|---|---|
| Same called base | $\mathrm{4p_i}$ |
| Two different called bases | $\mathrm{4(1-p_i)/3}$ |
| Either call is `N` | 1 |

Multiplying these ratios over an overlap of width *k* gives $\mathrm{B_k}$. For example, two Q30 calls each have an error probability of 0.001. An agreement contributes about 3.99. A disagreement contributes about 0.0027. One high-quality disagreement can therefore erase the evidence from several matches.

The model gives equal prior weight to overlap and no overlap, then splits
the overlap weight equally across the $\mathrm{n}$ placements. The 10-base proposal
must satisfy

$$
\mathrm{B_{10} \ge 999\left(n+\sum_{k\ne 10} B_k\right).}
$$

Here the sum runs over widths 1 through $\mathrm{n}$ other than 10.
The $\mathrm{n}$ term represents no overlap after multiplying all prior weights
by $\mathrm{2n}$. This is a 999:1 odds requirement **under this model**. Repeats
and correlated errors can violate its assumptions. The two terminal
words must also match exactly, occur uniquely in their respective reads
and lack a shorter periodic pattern. A longer exact overlap rules out
this proposal.

Shorter proposals need a separate read spanning the junction. One such
test accepts widths of 3–9 bases only when a read with a different
identifier matches the overlap and 20 bases beyond it on **each** side.
The donor calls across that span must be at least Q10. Competing widths,
too many matching candidates or a credible longer placement can rule out
the join. A different read ID can still represent a PCR copy.

Before emitting a late join, fqdup checks that the retained intervals
cover the entire proposed fragment and agree at shared positions. The
supporting read determines whether the join is plausible. The two mates
supply the output sequence.

## Call bases in a merged fragment

Where only one mate covers a position, it supplies the base. In the
ordinary overlap, a called base takes precedence over `N`. If two called
bases disagree and have different qualities, the higher-quality call
wins with initial quality $\mathrm{|Q_1-Q_2|}$. For example, A at Q32 against G
at Q20 gives A at Q12. Equal-quality disagreements need separate handling.
On the fallback path a tied pair of distinct called bases can retain R1
at Q1 pending further checks. For a short join accepted after trimming,
fqdup keeps the higher of the two qualities at each agreeing overlap base.

### When other copies can change a base

The initial family consensus requires at least two votes from other
members and no opposing vote among them. This step protects agreement
between the two mates. It caps the edited quality at the lower of the
existing quality and the best supporting quality.

A **later check** compares merged sequences of the same length that
differ at one position. For a short insert with adapter evidence in
both reads, this check can revise a base even when **both mates agree**.
Both may carry the same change from an earlier amplification cycle.
A genuine rare variant can also produce this pattern.

To see how this check weighs the copies, consider a site with current base *s* and proposed replacement *d*. For each copy *i*, multiply the two raw mate likelihoods for each candidate base. Divide both products by the larger one. Call the resulting values $\mathrm{u_i(s)}$ and $\mathrm{u_i(d)}$.

Let *t* be the fraction of copies carrying the dominant base. For a proposed dominant base *d*, the [implementation](https://github.com/genomewalker/fqdup/blob/f08f2068ba89b64bef314b0a0308ef8a3b8ccd33/src/balanced/guard.cpp#L176-L191) integrates over *t* with a Beta(299, 1) prior. Its recurrence evaluates

$$
\mathrm{L_d=\int_0^1 299t^{298}\prod_i\left[t u_i(d)+(1-t)u_i(s)\right]dt.}
$$

Swapping the two bases gives $\mathrm{L_s}$. A change requires

$$
\mathrm{L_d \ge 99 (L_s + 10^{-5}).}
$$

This threshold is necessary but insufficient. Repeat and competing-sequence
checks also apply. With just two observations, each sequence must be the
other's only eligible neighbor. For an overlap without read-through, the
query mates must disagree at equal quality and pass additional overlap
and donor checks. This step caps a changed base at Q20. The final
protection pass restores selected original calls.

The [decision in the source](https://github.com/genomewalker/fqdup/blob/f08f2068ba89b64bef314b0a0308ef8a3b8ccd33/src/balanced/guard.cpp#L446-L466) shows the additional checks on competing sequences.

A correction changes a base without removing a record. The merged FASTQ
gives one call and one quality score per position. To keep track of which
calls the original mates support, add `--derep-evidence` to `fqdup merge`.
[Dereplication](Derep.md#choose-an-input) can then use `evidence.bin` when
deciding whether two records belong to the same family.

## Trim mates that remain separate

### Initial interval

For each mate, the Mott rule scores a contiguous interval $\mathrm{[a,b)}$ by

$$
\mathrm{S(a,b)=\sum_{i=a}^{b-1}\left(0.01-10^{-\max(3,Q_i)/10}\right).}
$$

An `N` enters with $\mathrm{Q_i=0}$. The scanner keeps the first strictly best
positive interval and restarts after a negative running sum. If no
interval has positive score, the mate has no Mott span.

At Q30 a base adds 0.009. At Q10 it subtracts 0.09. A Q10 base at
the very end therefore shortens the selected span. Place the same base
between two runs of 20 Q30 bases and the complete interval scores
$0.18-0.09+0.18=0.27$, more than either run alone. This is why a Mott
limit of 0.01 differs from discarding every base below Q20.

### Evidence from other copies

When both mates survive, fqdup can recover sequence near a cut. One
recovery rule groups pairs by exact 24-base prefixes on **both** mates.
Only calls at Q10 or higher within retained spans vote. The read being
extended cannot support its own clipped positions. Conflicting votes
stop the extension, as do A↔G or C↔T disagreements with a called base
in the original read. These transitions can reflect ancient DNA damage.

For this rule, if the successive proposed calls have calibrated risks
$\mathrm{r_1,\ldots,r_k}$, fqdup keeps the longest eligible extension satisfying

$$
\mathrm{\sum_{i=1}^{k}r_i \le 0.0003 \times k.}
$$

This particular recovery pass accepts mates of 24–151 bases and only
extends into positions from base 26 onward. The risk table uses the support count and quality, the original call and
quality, mate, base and position. This bound applies to the added segment.

### Balance the 3′ ends across the library

The final trimming pass can shorten one surviving mate and lengthen another.
It holds each 5′ boundary fixed and keeps at least one base per surviving
mate. A model fitted on simulated data estimates the error probability
of each optional position from its quality, nearby weak calls, sequence
support, original trimming decision, base, mate and distance to an end.

Bases must form a prefix from the fixed start. A good base beyond a poor
one therefore costs both positions. fqdup pools adjacent blocks whenever
their estimated error per base would decrease going outward. The resulting
blocks have increasing marginal costs. For a block $\mathrm{A}$ with fitted
probabilities $\mathrm{\hat e_i}$, its cost and cost per base are

$$
\mathrm{C(A)=\sum_{i\in A}\hat e_i,\qquad
\text{ρ}(A)=\frac{C(A)}{|A|}.}
$$

Let $\mathrm{E_0}$ be the sum of predicted errors at the optional positions in
the original paired spans. The pass takes blocks across the library in
order of increasing $\mathrm{\text{ρ}}$ up to a total cost of $\mathrm{0.95E_0}$. It keeps
equal-cost-per-base blocks together. The mandatory first bases are outside
this budget.

For example, suppose the next two positions on a mate have predicted error probabilities of 0.04 and 0.002. The second position cannot be kept alone. The algorithm groups the two positions at a total cost of 0.042, or 0.021 per base. A single position costing 0.015 on another mate takes priority over that block.

If an extension creates a disagreement in a plausible overlap, the pair reverts to its previous endpoints. After those checks, fqdup keeps the new endpoints only if they retain more paired bases across the library as a whole. The 95% limit applies to predicted costs before these checks. It cannot guarantee a 5% reduction in observed errors, or a longer read for every pair.

## Implications for analysis

* Process one library per run. Splitting a library changes the available
  supporting reads and the joint trimming budget.
* A fragment with no credible overlap can still contribute two reads or
  a singleton. Restricting analysis to `merged.fq` favors short molecules.
* Check terminal composition before interpreting damage. The merger uses
  no reference and does not infer a treatment protocol. [Profile](Damage.md)
  estimates damage from the sequences you supply.

The [benchmark](Merge-benchmarks.md) counts exact fragments and retained
positions separately. The distinction matters when two methods make
similar numbers of joins but keep different parts of the unmerged mates.

[Run merge](Merge.md) · [Check reconstruction and errors](Merge-benchmarks.md)
