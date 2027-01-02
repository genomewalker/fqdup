# What the evidence can tell us

A base change can remove a copying error or erase a genuine allele.
We can measure both outcomes in simulations where we know the starting
molecules. For a new library we have the reads, their qualities and,
sometimes, independent labels. Here we work through what each of these
observations contributes to a decision and where we have to choose how
much risk to accept.

## When a copy vote can override both mates

Suppose one pair reads A on both mates and two other pairs read G.
A may be private to the first original molecule. It may also be a
substitution acquired by one descendant of a molecule carrying G.
The mate sequences and qualities can be identical in both cases.
Two questions determine whether fqdup changes the call.

### How strong is the sequence evidence?

For each pair $i$, multiply the two mate likelihoods for each candidate
and divide both products by the larger one. Call the resulting scores
$x_i$ for the current base and $y_i$ for the proposed base. The Q20 edit
policy assigns a total weight of 0.01 to the three alternatives, divided
equally. With $q=0.01/3$, fqdup computes

$$
K=\prod_i[(1-q)x_i+qy_i],\qquad D=\prod_i[(1-q)y_i+qx_i].
$$

Even a perfect observation can change the ratio by at most
$(1-q)/q=299$. A proposal needs $D\geq99(K+q^2)$. The multiplier is
the odds $0.99/0.01$. The additive term prevents a change when two
pairs fully oppose the proposal, since then $D\leq q^2$. The choice of
Q20 sets the scale. These odds do not measure the probability that a
particular molecule carried the proposed base.

### What can the copy vote establish?

With labelled pairs, fqdup requires a common molecule identifier and
a sum of assignment error bounds below 0.01. The bound is valid only
if the assignments remain calibrated after donor selection. A family
can still share a copying error.

Ordinary FASTQ records cannot identify the original molecule. The
default keeps transitions when both mates support the observed base.
For transversions, fqdup checks whether any two donors would suffice
and whether donor measurements differ after masking any one sequencing
cycle. It limits changes at each insert length to less than 1% of the
effective number of distinct sequence keys. It also limits changes with
at least two donors to less than 1% of the records that have two or
more other matches. The same test applies at each higher donor count.
The [calculation](../wiki/Merge-algorithm.md#when-both-mates-support-the-original-base)
bounds exposure to edits. It cannot estimate a private allele's probability.

### What changes in the FASTQ?

The target in 28 simulated libraries was the sequence of the damaged
molecule before amplification. Among 2.8 million pairs, 5,499 sites
passed the copy score despite both mates supporting the observed base.
Each row uses the same proposals and the same unlabelled inputs.

| Decision | Wrong to correct | Correct to wrong | Wrong to different wrong | Kept |
|---|---:|---:|---:|---:|
| Default | 2,000 | 0 | 1 | 3,498 |
| `--preserve-alleles` | 0 | 0 | 0 | 5,499 |
| `--copy-consensus` | 5,494 | 4 | 1 | 0 |

Three of the four incorrect changes erased damage. The fourth changed
an undamaged G to A. The default also left 3,494 correctable errors
untouched. These libraries informed the rule, so zero losses here
cannot establish an error rate on new libraries.

The complete FASTQ comparison used a baseline that withheld 5,030
proposals in the final vote but could still edit earlier. Of the 5,025
useful proposals, the default recovered 1,869. It displaced 351 earlier
corrections elsewhere, a net gain of 1,518 correct bases, or 5 to 112 per
library. Another 131 correct calls retained their base at a lower quality.

### Can it erase a private variant?

Yes. In the [command test](../tests/merge_alleles.sh), both mates read A
and two donors read C. The donors differ only in two quality scores
away from the site. Adding 99 unrelated singletons of the same length
leaves A intact. Adding enough groups of three matching copies can
permit a change to C. Those other groups say nothing about whether A
is genuine. The [allele table](../wiki/Merge.md#read-the-allele-table)
records the observed base and quality in either case.

The harder test mixed simulated capture families carrying genuine
variants into a development library. The table counts edits that
erased a private base. Each row pools 16 mixtures. Assignment to
the three sets used disjoint family identifiers within each panel.
The two carrier assignments and different backgrounds reuse families.
Counts are repeated observations, so they cannot be interpreted as
independent trials.

| Mixtures | Length limit alone | Default | Losses avoided | Newly lost |
|---|---:|---:|---:|---:|
| Design set | 128 | 48 | 83 | 3 |
| Different families and background | 126 | 67 | 79 | 20 |
| Private copy with at most two ordinary copies | 120 | 85 | 43 | 8 |

The capture reads were 51 bases long and the background reads were 151.
Truncating the background reads to 51 bases gave 48, 67 and 85 losses
under the default. In the last set, both rules lost an allele at least
once in the same 26 families. Fewer lost copies need not mean fewer
affected families.

Four capture stress panels contained 10,266 full-length merged reads
carrying a private variant. At those sites the default corrected 28
of 587 baseline errors and introduced none. It left 559 errors.
Twenty additional tests placed a private allele among ordinary reads
with repeated donors or donors differing at one cycle. All 20 survived.

Finally, 4,608 synthetic families had identical reads and qualities
under two different assignments. Labelling the query separately kept
every call. Giving every pair the same confident label changed every
call. The assignment supplies information absent from the bases. Neither
control estimates the frequency of private variants in a real library.

### Can the other fragments resolve a disputed transition?

Suppose both mates read T at a site where several otherwise matching
fragments read C. If all copies came from one molecule, a copying error
could explain the T. A second molecule could also carry T at that site.
Both mates read the same copy, so even perfect base calls leave its
origin uncertain.

We tested whether the sequence around the site could distinguish these
cases. The model counted matches to each allele on fragments with
different endpoints. It combined these counts with the two base
qualities, a copying error estimate and the distance to the susceptible
end of the molecule.

Of 1,684 eligible transitions in 2.8 million simulated development pairs,
changing the base would correct 1,680 calls and damage four. All four
harmful proposals drew support from a different simulated family. In two,
both families had the same genomic endpoints. The model recovered 18
useful calls and damaged none on this panel.

A separate test held the reads and copy counts fixed and changed only
the reported qualities at private sites. The model erased three private
allele observations at Q11/Q11 and 46 at Q2/Q11. Every loss occurred
where neither allele had support at another placement. The same was
true of 1,508 of the 1,679 useful proposals for which we could measure
support elsewhere. The absence of another placement cannot establish
that the copies share an origin.
The default keeps the observed transition when both mates agree and
there is no molecular label.

### Does a second difference establish common ancestry?

Suppose a singleton and its proposed donors share a T at a second
position. Fragments with different endpoints carry C there. The T
could come from damage on a single molecule before amplification.
Two distinct molecules could also share a T inherited from the same
population. Both explanations predict agreement between the mates.

We masked the disputed position and looked for a second difference
confirmed by both mates. Of the 1,680 useful proposals, 1,402 had no
qualifying fragment with different endpoints. A second difference
supported 81 proposals. The existing edit limits admitted 35. All 35
would have corrected an error in the development libraries.

We then held the singleton and its donors fixed in 16 mixtures.
At each private site we added fragments with different endpoints.
When the fragments matched the local sequence outside the disputed
site, the rule erased no private calls. Changing one other base in
the added fragments made the rule erase 46 of 134 private calls from
17 of 31 families. Requiring two distinct placements produced the
same losses. Restricting the contrast to C to T or G to A still
erased 37 calls. These controls test a specific failure mode. They
cannot estimate how often it occurs in a sample.

The simulator records the original molecule of each copy. Giving
the decision those labels would separate all 1,680 useful proposals
from the four harmful ones in this panel. Keeping earlier edits and
the same limits would permit 698 additional corrections. Ordinary
FASTQ records do not supply those labels. The default therefore
keeps the singleton at these sites.

### Can predicted error replace the edit limits?

For a set of proposed edits $S$, let $p_i$ be the probability that
writing the donor base at site $i$ would give the wrong base, given the
information used to select $S$. The expected number of wrong edits is
$\sum_{i\in S}p_i$. This identity holds even when related copies make
errors together. Its use depends on estimating those probabilities in
the library being processed.

We tested a rule that ranked eligible transversions by estimated risk
and accepted the longest prefix with a mean risk of at most 1%. It
corrected 1,566 bases across 28 simulated libraries. The current rule
corrected 2,000. Both preserved every initially correct base there.
The current rule changed one wrong base to another wrong base.

Mixtures containing rare alleles gave a different result. In 32
mixtures the risk model predicted 0.83 wrong edits and made 28. The
current rule made 166. Of the 540 useful corrections the current rule made,
the model kept 41 and gave up 499. It made 27 new corrections.

To isolate the role of base quality, we held the true bases fixed
and changed the two reported qualities at private sites to Q2 and
Q11. Substituting just the new query likelihoods into the fitted
model increased private calls erased from 28 to 334 out of 348.
The model took weak evidence for the observed base as a reason to
prefer the common allele. The qualities tell us how well the mates
measured a base. They cannot establish that the other pairs came
from the same original molecule.

### Can an ancestry estimate protect a private allele?

In one simulation both mates read A at Q40. Four other pairs read T
at Q40 in both mates. The A was genuine. A model of copying and
sequencing errors assigned a risk to changing A to T. With the local
calls fixed, changing the background library moved the estimate from
0.99% to 2.99%. At a 1% cutoff, the same molecule could be corrected
or left alone.

We checked that each proposed edit survived removing the influence
of any one predictor in the ancestry model. Adding the surviving
edits to the current rule corrected 540 more bases in 2.8 million
simulated pairs without spoiling a correct base. In 64 mixtures it
corrected 1,775 more bases but erased the private A. The mixtures
reuse families, so these counts describe edits across the tests.
Replacing the current rule reduced private losses from 234 to two
in the mixtures but reduced useful corrections from 2,000 to 781 in
the original libraries. For that reason fqdup retains the existing
copy vote and abundance limits.

### Can other families settle the vote?

A common base can be the wrong base for a particular fragment. In one
simulation both mates carried a genuine A. Three donor pairs called G.
Nine more pairs from five other families also carried G in the same
21-base sequence context. The simulator confirmed every one of those G
calls. Replacing the A would still erase a real variant.

Even the same donors can give conflicting advice at two sites. In a
42-base fragment, three donor pairs called A and both query mates called
G at Q40. At one site the correct base was A. At the other it was G.
Donor count and base quality alone cannot distinguish the two decisions.

We tested whether an edit remained acceptable when each predictor in
the ancestry model was set to its training mean in turn and when the
four library predictors were set to their means together. This check
would have recovered 452 useful edits without damaging a correct base
in 2.8 million simulated development pairs. In 64 resampled mixtures it
would have recovered 939 edits and erased the same private G in three
mixtures. The mixtures reused families. Those three losses represent
one failure observed under three conditions. fqdup leaves that G intact.

### Do the neighboring bases distinguish those two sites?

Both sites have C on the left and A on the right when the proposed
change is written as G to A. We fitted an ancestry model that uses
both neighbors and allows the donor pairs to inherit a copying error
from a common ancestor. In one mixture the model assigned a lower
risk to erasing the genuine G (0.45%) than to correcting the miscopied
G (0.48%). Both edits passed the 1% check.

At a fixed number of extra edits per mixture, we can compare how
the models rank the disputed bases. Across 64 resampled mixtures
each model selected 1,451 edits that the default had withheld.

| Model used to select extra edits | Useful corrections | Genuine bases erased |
|---|---:|---:|
| Independent donors | 1,441 | 10 |
| Shared copying error allowed | 1,440 | 11 |
| Neighboring bases | 1,425 | 26 |
| Both changes | 1,425 | 26 |

The last two models erased the same bases in three families. These
are losses on top of the default’s own errors. Across all proposals
in these mixtures the default erased 216 private bases in 28 families.
The mixtures deliberately include rare variants and reuse families.
Their error counts cannot predict the frequency of such losses in
a new library.

### Can the rest of the same fragment identify a copying error?

A 42-base fragment illustrates the problem. Three pairs read A at
positions 19 and 30. A fourth pair read G at 19 and a fifth read G at
30. Both mates supported each G at Q40. The simulation recorded a
genuine G at 19 and a copying error at 30.

Hide position 19 on both mates of every pair. The fourth pair now
matches the three donors exactly. The fifth differs at position 30.
Hide position 30 instead and the roles reverse. In each comparison
the singleton has three exact matches and one neighbor with a second
difference. The right decisions are opposite.

We repeated this search across 46,716 candidate edits in 416 simulated
libraries and mixtures. We kept the proposed fragment length and
compared raw reads at every other position. Every one of the 156,894
exact matches was already a donor. The merger selects donors by
agreement outside the disputed position, so counting those matches
again would reuse the evidence that selected them.

Requiring two exact matches would recover 2,235 of the 3,023 useful
edits withheld in development. It would also overwrite all four
genuine bases among the withheld candidates. Rejecting edits with
a second difference elsewhere still overwrote all four. Matching
flanks alone cannot justify changing a base that both mates support.

### How much risk would buy more corrections?

In four simulated libraries of 100,000 pairs each, a fitted rule for
unlabelled copies corrected 446 errors where both mates supported the
wrong base. The default corrected 292. Neither rule altered a genuine
base among those edits.

We then introduced a private allele on one copy in each of 38 families.
Both mates carried the new allele. The fitted rule made 150 more useful
corrections than the default. It erased eight variants the default kept
and saved five the default erased. Both rules erased ten others.

If losing a genuine allele costs as much as $c$ useful corrections, the
net gain in this experiment is $150-3c$. The rules break even at $c=50$.
In one library alone the gain was 70 corrections for four additional
losses, a break-even cost of 17.5. A single exchange rate can hide
substantial differences between libraries.

The trial allowed a predicted mean risk below 1% per library. With
the 38 private variants, 18 of 456 edits erased a genuine allele
(3.95%). A lower predicted risk cannot protect a private allele if
the training data underrepresent such alleles. The trial failed the
adoption criterion at the chosen cost of 99 corrections per loss.
The [paired results and decision rule](../benchmarks/merge/family-risk/README.md)
show how the outcome varies with allele frequency and cost.

Counting a variant as retained whenever *any* member of its simulated family still carried it gave the same result as checking its original carrier. With 145 private variants, the trial retained 110 against 88 for the default. In L4 alone it retained 24 of 55 against 36. L4 stayed inside the training range for the rate of proposed edits. That rate did not reliably predict the risk to private variants. The [paired FASTQ analysis](../benchmarks/merge/family-risk/sensitivity/README.md) gives the per-library costs and the effect of leaving each library out.

## Counting family abundance once

When two sequences differ at two positions, there are two base qualities
and one abundance comparison. Consider three parent copies and one child.
Adding one to each count gives a ratio of two. Including the same ratio
at both positions would turn it into four. With two Q24 disagreements,
recurrence 0.0099 for each and zero dispersion adjustment, the
score is

$$
3+2\log\left(\frac{10^{-2.4}}{3\times0.0099}\right)+\log 2\approx -0.33.
$$

Including the second count term would give about $+0.37$. The sign
determines whether this candidate reaches the subsequent vetoes.
The recurrence and intercept are treated as scoring choices. A positive
score alone supplies no calibrated probability that the child is an error.

### Family assignments in four simulated libraries

The [standard family rule](../wiki/PCR-Error-Correction.md) ran with
damage masking off and a 30-base minimum length. Only IDs present in
the merged input enter the counts. Two merged reads are relatives if
they share an original molecule. A cluster with three members predicts
three such relationships.

| Library | Merged reads | True relative pairs | Recovered | Unrelated pairs joined | Missed |
|---|---:|---:|---:|---:|---:|
| L1 | 89,373 | 68,611 | 68,023 | 0 | 588 |
| L2 | 89,578 | 19,556 | 19,089 | 4 | 467 |
| L3 | 89,428 | 131,409 | 129,476 | 0 | 1,933 |
| L4 | 89,517 | 134,533 | 133,733 | 0 | 800 |
| Total | 357,896 | 354,109 | 350,321 | 4 | 3,788 |

### How the recurrence weight affects grouping

The [recurrence calculation](../wiki/PCR-Error-Correction.md#decision-score)
uses a symmetric half-count for each outcome. Each candidate bundle
contributes at most one observation to a bin. The comparison varies the
recurrence multiplier and substitution offset, holding the gap rule,
search and vetoes fixed. Each control set contains 100 groups of three
identical copies and one sequence differing at one or two internal
positions, all at Q24.

| Recurrence multiplier | Offset in nats | True pairs lost vs first row | False pairs added | One-site controls joined | Two-site controls joined |
|---|---:|---:|---:|---:|---:|
| 1/101 | 3 | 0 | 0 | 100 | 0 |
| 1.0 | 3 | 13 | 0 | 0 | 0 |
| 1/101 | 0 | 0 | 0 | 0 | 0 |
| 1.0 | 0 | 228 | 0 | 0 | 0 |

The one-site controls distinguish offsets that give the same result
in the four libraries. A one-site difference can represent either a
copying error or a genuine variant. The controls establish which links
the score accepts, without determining optimal weights for other libraries.
