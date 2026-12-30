# How fqdup merges paired reads

[Command and files](Merge.md) · [Benchmark against 10 other programs](Merge-benchmarks.md)

`fqdup merge` places the mates using the original reads. For an accepted placement it calls one base at each fragment position. For a pair that stays separate it chooses which part of each mate to retain.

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

**Ten matching bases can support the wrong fragment length.** For two 75-base reads, a 10-base overlap gives a 140-base fragment. A 16-base overlap gives a 134-base fragment. If both placements fit the observations, choosing the wrong one changes which bases appear twice in the reconstruction.

Below the ordinary 11-base minimum, the [v2.3.0 merger](https://github.com/genomewalker/fqdup/blob/f08f2068ba89b64bef314b0a0308ef8a3b8ccd33/src/balanced/native/short_join.hpp#L103-L160) can accept an exact 10-base overlap on the mates alone. At 3–9 bases it requires another read spanning the junction. The implementation fixes these length limits and the 8% mismatch limit. The likelihood calculation below scores the placements.

### What probability are we estimating?

Let $\mathrm{D}$ denote the two observed sequences, with R2 reverse-complemented. Condition on the read lengths, quality scores and positions of missing calls. In this end-overlap model, $\mathrm{H_0}$ means the mates share no positions. Under $\mathrm{H_k}$ they share exactly $\mathrm{k}$ positions. Different positive widths imply different fragment lengths, so these explanations are mutually exclusive.

Write $\mathrm{h_k}$ for the prior probability of each explanation and $\mathrm{L_k=P(D\mid H_k)}$ for its likelihood. With $\mathrm{n=\min(n_1,n_2)}$, Bayes' rule gives

$$
\mathrm{P(H_k\mid D)=\frac{h_k L_k}{\sum_{j=0}^{n}h_j L_j}.}
$$

This equation leaves the prior open. For example, if the library's fragment length distribution were known, the prior weight of a positive width would come from the probability of length $\mathrm{n_1+n_2-k}$. All lengths at least $\mathrm{n_1+n_2}$ contribute to no overlap. This example assumes the fragment spans at least the longer read. Adapter read-through belongs to a different placement model.

### How much does one matching base tell us?

At width $\mathrm{k}$, line up the last $\mathrm{k}$ bases of R1 with the first $\mathrm{k}$ bases of reverse-complemented R2. Compare two explanations for each column. The mates either read the same underlying base or they read unrelated bases drawn uniformly from A, C, G and T.

A Phred score $\mathrm{Q}$ gives the model error probability

$$
\mathrm{e(Q)=\min(0.75,10^{-Q/10}).}
$$

The divisor 10 in the exponent comes from the Phred scale. The cap of 0.75 makes a very poor call equivalent to a random guess. At that cap the correct base and each of the three alternatives have probability 1/4.

To score the **observed letters**, let $\mathrm{f_b}$ be the frequency of true base $\mathrm{b}$ and $\mathrm{E_j(u\mid b)}$ the probability that mate $\mathrm{j}$ reports $\mathrm{u}$ given that base. Assume that errors in the two calls are independent given the true base. For observed letters $\mathrm{u,v}$, the probability of the pair at a shared position is

$$
\mathrm{J(u,v)=\sum_b f_b E_1(u\mid b)E_2(v\mid b).}
$$

At unrelated positions each mate draws its own underlying base. Define the probability of a single observed letter as

$$
\mathrm{m_j(u)=\sum_b f_b E_j(u\mid b).}
$$

The evidence for sharing that position is the ratio

$$
\mathrm{r(u,v)=\frac{J(u,v)}{m_1(u)m_2(v)}.}
$$

**Why fqdup can use just agreement or disagreement.** The short-overlap model sets every $\mathrm{f_b}$ to 1/4. It assigns probability $\mathrm{1-e}$ to a correct call and $\mathrm{e/3}$ to each alternative. Under this symmetry all four matching letter pairs are equally likely, as are all twelve ordered mismatches. Grouping by agreement therefore gives exactly the same ratio as scoring the individual letters.

Let $\mathrm{x}$ and $\mathrm{y}$ be the two error probabilities at column $\mathrm{i}$. With independent errors and equally likely substitutions, both calls are correct with probability $\mathrm{(1-x)(1-y)}$. Both are wrong with probability $\mathrm{xy}$. In the latter case the second call has one chance in three of choosing the same wrong base as the first. Thus the probability of agreement at a shared position is

$$
\mathrm{p_i=(1-x)(1-y)+\frac{xy}{3}.}
$$

Unrelated bases agree with probability 1/4 and disagree with probability 3/4. Dividing by those probabilities gives the evidence for a shared position.

| Observation | Likelihood ratio at column *i* | Both calls Q30 |
|---|---|---|
| Agreement | $\mathrm{4p_i}$ | 3.9920 |
| Disagreement | $\mathrm{4(1-p_i)/3}$ | 0.002665 |
| Either call is `N` | 1 | No evidence |

Call the ratio in the table $\mathrm{r_i(k)}$. Assume independent template positions. Any base covered by only one mate has the same single-call probability under $\mathrm{H_k}$ and $\mathrm{H_0}$, so those factors cancel. The likelihood ratio for the **whole pair** reduces to a product over the shared positions.

$$
\mathrm{B_k=\frac{L_k}{L_0}=\prod_{i=1}^{k} r_i(k).}
$$

The [scoring code](https://github.com/genomewalker/fqdup/blob/f08f2068ba89b64bef314b0a0308ef8a3b8ccd33/src/balanced/trim/short_join.hpp#L54-L92) adds log ratios, then exponentiates the sum. One Q30 disagreement offsets a little more than four Q30 agreements. An `N` contributes zero to the log score, but it prevents the proposed overlap from qualifying as exact.

### Why the 10-base test uses 999

The [released scoring rule](https://github.com/genomewalker/fqdup/blob/f08f2068ba89b64bef314b0a0308ef8a3b8ccd33/src/balanced/native/short_join.hpp#L54-L92) fixes the prior instead of estimating a length distribution from the library.

$$
\mathrm{h_0=\frac{1}{2},\qquad h_k=\frac{1}{2n}\quad (1\le k\le n).}
$$

Each specific width therefore starts at a disadvantage of $\mathrm{n}$ to one against no overlap.

Use no overlap as the likelihood baseline. Multiplying all weights by $\mathrm{2n}$ gives weight $\mathrm{n}$ for no overlap and $\mathrm{B_k}$ for width $\mathrm{k}$. Write $\mathrm{S}$ for the combined weight of the competing widths.

$$
\mathrm{S=\sum_{1\le k\le n,\,k\ne 10}B_k.}
$$

The posterior probability of width 10 under this model is

$$
\mathrm{P_{10}=\frac{B_{10}}{B_{10}+n+S}.}
$$

fqdup requires at least 0.999. Rearranging gives

$$
\mathrm{B_{10}\ge 999(n+S).}
$$

The odds 999 to 1 come from the chosen probability cutoff, 0.999 divided by 0.001. Actual error rates depend on fragment lengths, sequence composition and repeats. To check calibration, divide the number of incorrect 10-base joins by all accepted 10-base joins in an independent set of known fragments. Count both misplaced overlaps and joins between nonoverlapping mates as errors.

### A perfect match that fails

Take the two 75-base reads above. All calls shown are Q30. The brackets mark the ten bases that match exactly.

```text
R1 ends     TCGTAA[ACGTAAACGT]
RC(R2) starts     [ACGTAAACGT]AAACGA
```

Ten agreements give $\mathrm{B_{10}\approx 1\,027\,806}$. Against no overlap alone the required weight would be only $\mathrm{999\times75=74\,925}$. But aligning all 16 bases gives a second explanation.

```text
R1        TCGTAAACGTAAACGT
           ||||||||||||||
RC(R2)    ACGTAAACGTAAACGA
```

The first and last bases disagree. The other fourteen agree. Two mismatches exceed the ordinary allowance of one at this width, yet this placement still contributes evidence against the shorter join.

$$
\mathrm{B_{16}\approx 3.992^{14}\times 0.002665^2\approx 1\,854.}
$$

Even before counting the other widths, the odds for the 10-base placement are at most

$$
\mathrm{\frac{B_{10}}{75+B_{16}}\approx 533.}
$$

That falls short of 999 to one. The pair fails the 10-base test. Adding more competing placements can only lower those odds.

### How repeats can veto a join

A high score alone cannot resolve a repeated word. Each terminal 10-base word must occur only once in its own read and have no period of one to five bases. A longer exact overlap rules out the proposal.

fqdup also checks the seven adjacent bases on either side of the match. Together they form a 24-base word (7 + 10 + 7). The word must contain only called bases and differ from its reverse complement. If another read end has the same 10-base word with a conflicting seven-base flank, fqdup rejects the join. Repeated copies with identical flanks add no votes. See the [context check](https://github.com/genomewalker/fqdup/blob/f08f2068ba89b64bef314b0a0308ef8a3b8ccd33/src/balanced/trim/junction.inc#L77-L93).

### What a spanning read adds at 3–9 bases

A third read can place the junction by matching sequence on both sides. It must have a different read identifier, although it could still be a PCR copy. fqdup looks up a 24-base word from the end of R1. A repeated 12-base word in that anchor, in either orientation, disqualifies it. The matching word in the supporting read must have quality at least Q20 throughout. More than eight qualifying hits for the key make the lookup ambiguous and fqdup skips it.

The [two spanning tests](https://github.com/genomewalker/fqdup/blob/f08f2068ba89b64bef314b0a0308ef8a3b8ccd33/src/balanced/trim/crossing.inc#L35-L127) ask different questions.

**Does a high-quality extension select one width?** The supporting read must extend at least 16 called Q20 bases beyond the R1 anchor. Its extension and the start of reverse-complemented R2 must identify a single placement. For this test the final 16 bases of each original mate must also be Q10 or better. The mates must agree exactly at the chosen width and supply $\mathrm{B_w\ge 99}$ for that width $\mathrm{w}$. Each column contributes at most four, so

$$
\mathrm{B_w\le 4^w,\qquad 4^3=64<99.}
$$

This explains why this test begins at four bases. The 99 is a minimum evidence factor for a width proposed by the spanning read. It does not imply a 99% posterior probability. A competing width $\mathrm{k\ge 10}$ with $\mathrm{B_k\ge 999n}$ vetoes this route.

**Does a read match both flanks exactly?** This alternative can accept widths from three through nine. The supporting read must match 20 bases to the left, the entire overlap and 20 bases to the right. The distinct positions total $\mathrm{20+w+20}$ because the two arms share the same overlap. At width three that requires 43 matching bases. The whole span must be Q10 or better, with the stricter Q20 requirement still applying to the lookup word. Conflicting widths, a longer exact overlap or a width $\mathrm{k\ge 11}$ with $\mathrm{B_k\ge 999n}$ veto the join. This test has no factor-of-99 requirement.

Here $\mathrm{999n}$ compares **one rival width with no overlap**. The direct 10-base test compares **one width with all alternatives combined**. The flank lengths, quality cutoffs and hit limit are fixed safeguards in this release. They do not follow from the Phred equation.

### Which bases reach the output?

The [final check](https://github.com/genomewalker/fqdup/blob/f08f2068ba89b64bef314b0a0308ef8a3b8ccd33/src/balanced/trim/junction.inc#L94-L131) requires both mates to retain their original starts. If they retain $\mathrm{a}$ and $\mathrm{b}$ bases, the proposed fragment must have no gap.

$$
\mathrm{a+b\ge n_1+n_2-w.}
$$

The 10-base route must preserve the same 24-base junction word. The spanning routes require both mates to survive at full length and reject a reconstructed fragment with a repeated called 12-base word in either orientation. Wherever retained bases overlap, both calls must agree and neither can be `N`. The mates supply every output base and quality. The spanning read only helps decide where to join them.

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

The first consensus pass leaves agreeing mate calls intact. To change a disputed call it requires at least two votes from other copies and no opposing vote. The new quality cannot exceed either the old quality or the best supporting quality.

A later pass compares merged sequences of equal length that differ at one position. For short inserts with adapter evidence in both mates, the pass can revise even two agreeing calls. A substitution introduced during amplification can appear in both mates of a copy. A genuine rare allele can produce the same observations.

### The prior on the fraction of copies

At the disputed position let *s* be the current base and *d* the proposed replacement. Under the hypothesis that *d* predominates, let *t* be the fraction of copies carrying *d*. The [v2.3.0 implementation](https://github.com/genomewalker/fqdup/blob/f08f2068ba89b64bef314b0a0308ef8a3b8ccd33/src/balanced/guard.cpp#L176-L191) fixes a Beta(299, 1) prior on *t*. Before examining the calls, the model assigns the alternative base a mean fraction of **1 in 300**.

For a Beta(*a*, 1) prior the density and mean alternative fraction are

$$
\mathrm{f(t)=a t^{a-1},\qquad E[1-t]=\frac{1}{a+1}.}
$$

With *a* = 299 the density is $\mathrm{299t^{298}}$. The first copy has prior weights 299/300 and 1/300. After assigning *i* copies, of which *k* carry *s*, the next copy has weights

$$
\mathrm{P(d)=\frac{299+i-k}{300+i},\qquad P(s)=\frac{1+k}{300+i}.}
$$

The code sums over the possible assignments. It fixes 299 for every library. The release gives no rationale for choosing that value. The fraction of copies carrying a variant and the probability of a PCR error per cycle are different quantities.

For copy *i*, multiply the probabilities of the two raw mate calls given base *b*, using the [Phred error model](#how-much-does-one-matching-base-tell-us). Divide the products for *s* and *d* by the larger product. Write the two scaled likelihoods as $\mathrm{u_i(s)}$ and $\mathrm{u_i(d)}$. Averaging over the unknown copy fraction gives

$$
\mathrm{L_d=\int_0^1 a t^{a-1}\prod_i\left[t u_i(d)+(1-t)u_i(s)\right]dt.}
$$

Exchange *s* and *d* to obtain $\mathrm{L_s}$. The [correction rule](https://github.com/genomewalker/fqdup/blob/f08f2068ba89b64bef314b0a0308ef8a3b8ccd33/src/balanced/guard.cpp#L454-L467) requires

$$
\mathrm{R=\frac{L_d}{L_s+10^{-5}}\ge 99.}
$$

The cutoff 99 and the additive term are separate settings. The additive term prevents a tiny denominator from deciding the comparison on its own. Even if $\mathrm{L_s=0}$, the proposed base needs $\mathrm{L_d\ge 0.00099}$. The score therefore depends on the scaling of the mate likelihoods and has no direct interpretation as a posterior probability.

### Two copies against one

Consider three copies with effectively certain calls. Two support *d* and one supports *s*. In the limit of perfect calls the likelihood products reduce to $\mathrm{t^2(1-t)}$ and $\mathrm{t(1-t)^2}$. Integrating gives

$$
\mathrm{L_d=\frac{a}{(a+2)(a+3)},\qquad L_s=\frac{2L_d}{a+1}.}
$$

| Prior | Mean alternative fraction | Score *R* | Passes the score cutoff? |
|---|---:|---:|---|
| Beta(299, 1), as released | 1/300 | 103.02 | Yes |
| Beta(199, 1), for comparison | 1/200 | 83.05 | No |

The same three observations give opposite decisions under these priors. A passing score still leaves checks on sequence composition, repeats and competing neighbors.

With only two observations, each sequence must be the other’s only eligible neighbor. For overlaps without adapter read-through, the query mates must disagree at equal quality and pass further placement and donor checks. fqdup caps a changed call at Q20. A final protection pass can restore the original call.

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
