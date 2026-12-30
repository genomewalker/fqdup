# PCR error correction (Phase 3)

[Run derep](Derep.md) · [Candidate search](#finding-parents-without-losing-eligible-matches) · [Decision score](#decision-score) · [Other family models](Family-models.md)

Suppose a sequence occurs once and differs at one base from a sequence
seen 40 times. The rare base could be a copying error or a genuine allele.
For the standard model, `fqdup derep` first groups reads by sequence, with
optional [terminal masking](Damage-Aware-Deduplication.md). Phase 3 then asks
whether the rare group should join the abundant one. Even a 40-fold
difference in support cannot override a high-quality mismatch in the
ordinary substitution search. See [Derep](Derep.md) for command options.

## Standard family model

For the additional checks using either saved or raw mate evidence, see
[guarded deduplication](Derep.md#protecting-rare-changes-with-the-original-reads).

A proposed parent must have more copies than its child in the Pass 1
counts. Equal-count neighbors stay separate. Ordinary correction compares
equal-length sequences composed entirely of A, C, G and T. An N anywhere
in a representative excludes it from this search. `--no-revcomp` restricts
both grouping and correction to the forward orientation.

The search needs at least 20 bases after trimming the terminal zones
defined below. It considers one mismatch (H=1), or two (H=2) if the child
has at most two copies. Each mismatch must be A↔T or C↔G.
`--protect-transversions` protects both pairs as well. Within a masked
group, a stronger terminal damage signal can select a later representative.
Once Phase 3 accepts a parent, it keeps that representative.

A separate multi-site rule considers deamination-compatible differences
when a damage model is active. The optional gap searches accept pure gaps
only. A gap does not provide a substituted base or a base quality for a
deletion. The gap score uses the existing insertion and deletion penalties
and a mask adjustment at the coordinate of the extra base.

## Damage-zone handling

In `--damage collapse` mode, Pass 1 applies every marked distance in the
mask. Phase 3 trims only the uninterrupted run of marked positions starting
at each end. If distances 1, 2 and 5 are marked, the search starts at
position 3 and still compares position 5. Throughout that interior,
C↔T, G↔A, G↔T and C↔A differences block ordinary correction. A transition
just beyond a masked end therefore keeps two groups separate in this search.

## PCR error model

The log estimates the expected number of PCR substitutions per base.
Use it to describe the assumed amplification conditions. The default
[decision score](#decision-score) uses observed qualities, counts and
recurrence independently of this estimate.

### Error rate formula

For $\mathrm{n}$ cycles at efficiency $\mathrm{E}$, each cycle multiplies
the expected copy count by $\mathrm{1+E}$. Expressing that growth in
doublings gives

$$
\mathrm{D_{\mathrm{eff}}=n\times\log_2(1+E),\qquad
\text{ε}_{\mathrm{total}}=\text{φ}\times D_{\mathrm{eff}}.}
$$

Here $\mathrm{0\leq E\leq 1}$ and $\mathrm{E=1}$ means ideal doubling.
The polymerase rate $\mathrm{\text{φ}}$ is measured in substitutions per base
per doubling. With Q5 at the default rate, 16 ideal doublings give
$\mathrm{16\times 5.3\times 10^{-7}=8.48\times 10^{-6}}$ substitutions per base.

Without `--pcr-cycles`, the standard model estimates effective doublings
from the records that pass the length filters and the number of groups
after Pass 1.

$$
\mathrm{\widehat D_{\mathrm{eff}}=\log_2\left(
\frac{\text{retained records}}{\text{Pass 1 groups}}\right).}
$$

For 25 million records and 5.6 million groups, the log reports about
2.16 doublings. After extension grouping, each retained representative
contributes one record to the numerator even when its group carries many
copies into correction. The resulting ratio describes residual duplication.
It cannot recover the original amplification depth.

### Polymerase error rates (Potapov & Ong 2017)

| Polymerase | φ (substitutions per base per doubling) |
|---|---|
| Q5 (NEB) | 5.3×10⁻⁷ |
| Phusion | 3.9×10⁻⁶ |
| KOD | 1.2×10⁻⁵ |
| Taq | 1.5×10⁻⁴ |

These are the assay averages in [Potapov and Ong, Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC5218489/).
The default in `derep` is the Q5 value.

### Thermocycling deamination

Heating alone can introduce changes. In a [mock thermocycling experiment](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0169774)
without polymerase, Potapov and Ong measured about 2.3×10⁻⁵ mutations per
base over 16 cycles, or 1.4×10⁻⁶ per base per cycle. C→T substitutions
accounted for 97% of the mutations. A terminal C→T change alone cannot
establish when the damage occurred.

---

## Finding parents without losing eligible matches

For the ordinary substitution search, the index groups eligible parent
sequences by interior length. With unlimited buckets, it omits the least
abundant groups at each length. If the minimum count is
$\mathrm{m}$, every child has count at least $\mathrm{m}$ and a parent must have strictly
more copies. A group of count $\mathrm{m}$ can still be a child. When a bucket
cap is configured, all groups enter the index before capping so that
the cap sees the same candidates in the same order.

### Default search

Encode A, C, G and T by 00, 01, 10 and 11. For each interior base compute

$$
\mathrm{w(b)=b_0\oplus b_1.}
$$

A and T have value zero. C and G have value one. An eligible
substitution flips both bits, preserving their XOR. Consequently **every
eligible pair agrees at every position of the projected sequence**.
The search hashes this whole pattern once per parent and probes it in
each allowed orientation. A hash hit is only a reason to compare the
original bases. The search makes no decision about shared ancestry.

For classes with more than 16 IDs, compute a lower bound before fetching
a parent sequence. Keep the low bit of each base and combine positions
64 bases apart by exclusive OR. Write $\mathrm{F(s)}$ for the resulting 64-bit
word. Each substitution flips at most one bit, so

$$
\mathrm{\mathrm{popcount}(F(x)\oplus F(y)) \leq d_H(x,y).}
$$

A value above two rules out both one- and two-substitution matches. Two
changes at positions 64 apart can cancel in the word. The original
sequence comparison still decides whether the pair qualifies. The limit
of 16 IDs corresponds to 64 bytes of postings and affects only when this
extra check is used.

### Explicitly capped search

With a nonzero `--errcor-bucket-cap`, retain the four-part search because
a different index could change which parents survive the cap. The six
keys each combine two of four nearly equal contiguous parts. At most two
substitutions leave at least two parts intact. Their pair retrieves the
parent unless the cap removes it. A smaller cap can therefore change
which groups survive correction.

### Two mismatches

The 20-base interior below has four five-base parts. Positions are zero-based.

```text
Parent   ACGAA CGAAC GAATG CTAGC
Child    ACGAA CGTAC GAATG CTTGC
```

Both strings have the same A/T and C/G pattern. In the capped search,
parts 0 and 2 also match. At positions
7 and 17 the child has T where the parent has A. Both changes are eligible
for the two-mismatch rule if the child has at most two copies, transversion
protection is off and the parent has more copies. The score and quality
checks still determine whether the groups collapse.

### Complexity

For $\mathrm{n}$ indexed parents in one length class, the default search stores
$\mathrm{n}$ IDs and sorts $\mathrm{n}$ keys. If any bucket is crowded it also allocates
one 64-bit word per posting in that length class. The default uses one
lookup per orientation, compared with six for explicitly capped lists.
Scanning a large bucket can still take quadratic work across all queries.
The H2 veto count in the log counts examined orientations only. Protected
pairs eliminated by the index never reach that counter.

## Decision score

The default substitution rule combines empirical recurrence, quality and
abundance. Its score is a heuristic in natural-log units. It has no
calibrated interpretation as a probability of a PCR error.

The model groups potential parents into *bundles* by length and by up
to 12 bases from each end. A bundle is a proxy for shared endpoints.
Different molecules can share this key. Each mismatch enters a bin based
on the substitution, distance to the closer end, number of sequences
in the parent bundle and whether the change fits a terminal damage channel.

Let $\mathrm{D}$ count distinct parent bundles among candidate links.
For mismatch $\mathrm{j}$, let $\mathrm{b_j}$ count distinct bundles
observed in its bin. Repeated observations in one bundle count once
in that bin. The fitted baseline frequency is

$$
\mathrm{p_j = \mathrm{clamp}\left(
\frac{b_j+1}{D+1+\max(9999,100D)},10^{-6},1-10^{-6}
\right).}
$$

For an ordinary candidate with $\mathrm{m}$ mismatches, parent and child support
$\mathrm{P,C}$, and child qualities $\mathrm{Q_j}$ clamped to 1 through 60, the fitted score
takes the form

$$
\mathrm{S=3+\sum_{j=1}^m \log\left(\frac{10^{-Q_j/10}}{3p_j}\right)
+m\log\left(\frac{P+1}{C+1}\right)+J.}
$$

The fitted intercept is fixed at 3 in each occupancy bin. The abundance
term enters twice for two mismatches. $\mathrm{J}$ is the joint dispersion adjustment.
The general scoring routine can replace $\mathrm{p_j}$ by $\mathrm{p_j+d_j(1-p_j)}$ for
damage-compatible evidence. Ordinary protected substitutions are filtered
before scoring. A positive score is necessary and the vetoes below still apply.

For a reverse-complement match, recurrence and genealogy use parent
coordinates. Quality is read at the corresponding reversed child coordinate.
The optional `--errcor-legacy-veto` uses a count-based decision instead
of the empirical score.

### Singleton high-quality clamp

A positive score can still leave the child separate. For ordinary H=1
and H=2 candidates, either of these observations blocks the join.

- Any mismatch in the child has Phred quality at least `singleton_qual_min`
  (25 by default), even next to a masked end.
- For either mismatch, the copy count `sig` reaches `max(snp_min_count, 2)`.
  Sum the counts of this parent's candidate children with the same alternate
  base at the same position, including the child under consideration.

The default `snp_min_count` is 1, so the veto threshold is 2. A child
with two copies can enter the H=2 search, but its own copies already
meet that threshold. Only a singleton can pass the ordinary H=1 or H=2
recurrence check at the defaults. Even a singleton fails if another
candidate carries the same alternate at that position.

### Joint dispersion adjustment

For each parent, total the counts for each distinct position and alternate
base. An H=2 child contributes its copy count at both positions. Divide the
largest total by the sum of all totals to obtain $\mathrm{r}$. This statistic
measures concentration of support, regardless of spacing along the read.

With fewer than four parent copies or no observations, $\mathrm{J=0}$.
Otherwise the default threshold of 0.20 gives the following adjustment.

| Largest share | Adjustment $\mathrm{J}$ |
|---|---|
| $\mathrm{r\geq 0.20}$ | 0 |
| $\mathrm{0.10<r<0.20}$ | $\mathrm{-1.5\times(r-0.10)/0.10}$ |
| $\mathrm{r\leq 0.10}$ | +0.3 |

Three equally supported changes give $\mathrm{r=1/3}$ and no adjustment.
Ten equally supported changes give $\mathrm{r=0.10}$ and add 0.3.
The log counts parents receiving negative and positive adjustments.

### Multi-site damage

The separate B3 search runs with an active damage profile and the
empirical rule. It first evaluates the interior at the median representative
length. By default at least three positions must have fitted damage
probability above 0.01, and their probabilities must sum to at least 0.1.
If either test fails, the whole search is skipped.

A pair must share both the endpoint key and a damage-normalized interior
key. The endpoint key includes the length and up to 12 bases from each
end. A change in the first 12 bases can therefore prevent a match even
when the normalized interiors agree. The verifier checks each difference
against the allowed base pair for that end and the fitted probability.

By default a candidate must have three to five compatible differences
and parent support at least five times child support. For $\mathrm{m}$ differences
and parent and child counts $\mathrm{P,C}$, the count statistic must satisfy

$$
\mathrm{P\log\frac{1-f_0}{1-f_1} + (C+m-1)\log\frac{f_0}{f_1} > \log T,}
$$

with $\mathrm{f_0=0.1}$, $\mathrm{f_1=0.5}$ and $\mathrm{T=10}$. Each additional difference
reduces the score by $\mathrm{\log 5}$. This statistic is a decision rule.
The recurrence veto can still block absorption if a child base at the
same absolute position occurs in two eligible endpoint groups. The
check can include unrelated sequences. An H=2 near-boundary counter
is diagnostic only.

## Historical benchmarks

### Single library

Sample `a88af16f35` (5.58 M reads input to `derep`, 91 bp mean length, Q5 library,
post-extension grouping).

In this run, Phase 3 added about 2 seconds to the 31 seconds needed
for damage-aware grouping. The correction ran in memory.

### Batch run: 31 ancient DNA libraries

These historical runs used `--damage collapse --error-correct` and the
Q5 default (φ = 5.3×10⁻⁷). The input files (`*.derep.non.fq.gz`) contained
fastp-merged reads after extension grouping. Divergent assemblies of PCR
copies could survive that grouping, but these counts alone cannot identify
the source of residual duplication.

| Library | Total reads | Unique (P1) | Unique (final) | Dup% | d_max | λ | D_eff | Absorbed |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0267130b40 | 15,242,307 | 10,624,058 | 10,624,058 | 30.3 | 0.000 | 0.20 | 0.52 | 0 |
| 0c7e1a3199 | 31,727,991 | 27,011,848 | 27,011,848 | 14.9 | 0.416 | 0.38 | 0.23 | 0 |
| 2a3189abd3 | 28,062,190 | 17,497,629 | 17,496,559 | 37.7 | 0.176 | 0.25 | 0.68 | 1,070 |
| 32cf1bb9a2 | 91,853,574 | 82,727,024 | 82,727,024 | 9.9 | 0.167 | 0.15 | 0.15 | 0 |
| 4940db5c8d | 41,256,425 | 32,439,601 | 32,439,601 | 21.4 | 0.355 | 0.40 | 0.35 | 0 |
| 521588e724 | 94,736,098 | 69,697,677 | 69,697,677 | 26.4 | 0.059 | 0.08 | 0.44 | 0 |
| 55b0793258 | 136,474,361 | 129,837,772 | 129,837,772 | 4.9 | 0.550 | 0.50 | 0.07 | 0 |
| 68825e1df0 | 5,773,793 | 3,782,602 | 3,780,481 | 34.5 | 0.217 | 0.30 | 0.61 | 2,121 |
| 6fb2395c87 | 2,205,562 | 2,076,532 | 2,076,532 | 5.9 | 0.015 | 0.05 | 0.09 | 0 |
| 75c7be7787 | 155,863,098 | 150,386,512 | 150,386,512 | 3.5 | 0.381 | 0.43 | 0.05 | 0 |
| 7646a78f08 | 121,809,247 | 109,821,675 | 109,821,675 | 9.8 | 0.256 | 0.22 | 0.15 | 0 |
| 792a5d1378 | 82,567,031 | 72,228,459 | 72,228,459 | 12.5 | 0.590 | 0.40 | 0.19 | 0 |
| 7abec0fc9d | 23,093,793 | 19,519,181 | 19,519,181 | 15.5 | 0.271 | 0.38 | 0.24 | 0 |
| 83853d2471 | 50,277,392 | 30,919,799 | 30,918,892 | 38.5 | 0.159 | 0.25 | 0.70 | 907 |
| a88af16f35 | 5,582,073 | 3,511,607 | 3,510,151 | 37.1 | 0.193 | 0.25 | 0.67 | 1,456 |
| a97f194584 | 138,638,296 | 132,959,230 | 132,959,230 | 4.1 | 0.366 | 0.41 | 0.06 | 0 |
| abfe73874c | 36,744,399 | 30,825,182 | 30,825,182 | 16.1 | 0.411 | 0.39 | 0.25 | 0 |
| b984d65658 | 41,913,674 | 27,900,335 | 27,899,474 | 33.4 | 0.150 | 0.29 | 0.59 | 861 |
| bd5c178184 | 121,462,889 | 113,302,639 | 113,302,639 | 6.7 | 0.183 | 0.22 | 0.10 | 0 |
| ca85b7a308 | 140,960,298 | 128,936,359 | 128,936,359 | 8.5 | 0.386 | 0.35 | 0.13 | 0 |
| d3d27b4213 | 74,766,739 | 65,848,465 | 65,848,359 | 11.9 | 0.287 | 0.21 | 0.18 | 106 |
| dc0d65f3e9 | 57,976,670 | 49,143,249 | 49,143,249 | 15.2 | 0.431 | 0.36 | 0.24 | 0 |
| dc76c20bfb | 9,718,337 | 5,775,523 | 5,774,048 | 40.6 | 0.123 | 0.20 | 0.75 | 1,475 |
| dfb2272499 | 74,320,027 | 69,044,095 | 69,044,095 | 7.1 | 0.386 | 0.24 | 0.11 | 0 |
| e30685fafc | 97,072,045 | 91,710,984 | 91,710,984 | 5.5 | 0.439 | 0.50 | 0.08 | 0 |
| f024f0d6ad | 72,441,677 | 63,476,566 | 63,476,566 | 12.4 | 0.514 | 0.41 | 0.19 | 0 |
| 3e3ce8e9f7 | 262,729,902 | 251,140,430 | 251,140,430 | 4.4 | 0.249 | 0.303 | 0.065 | 0 |
| 73370e4c6c | 222,366,995 | 214,908,224 | 214,908,205 | 3.4 | 0.271 | 0.311 | 0.049 | 19 |
| 7fe94f44b2 | 266,866,219 | 260,057,150 | 260,057,046 | 2.6 | 0.370 | 0.318 | 0.037 | 104 |
| d12d52cc3a | 203,940,806 | 192,590,764 | 192,590,764 | 5.6 | 0.219 | 0.315 | 0.082 | 0 |
| ed3a67f780 | 263,137,179 | 255,773,761 | 255,773,761 | 2.8 | 0.411 | 0.500 | 0.040 | 0 |

**Unique (P1)** counts groups after damage-aware grouping. **Unique (final)**
counts output sequences. **Absorbed** is their difference, the number of
groups joined by Phase 3. The table estimates **D_eff** as
$\mathrm{\log_2(\mathrm{total}/\mathrm{unique}_{\mathrm{P1}})}$.

Nine of the 31 libraries had absorptions, across reported estimates of
0.037 to 0.75 doublings. For example, `7fe94f44b2` had 104 absorptions
at 0.037 doublings, while `521588e724` had none at 0.44. The panel
provides no basis for a minimum amplification threshold.

---

## References

Potapov V, Ong JL (2017). Examining sources of error in PCR by single-molecule
sequencing. *PLoS ONE* 12(1): e0169774.
DOI: [10.1371/journal.pone.0169774](https://doi.org/10.1371/journal.pone.0169774)

Table 3 reports the polymerase rates. Figure 4 and Supplementary Table S4
describe the heating experiment.

[Phase 3 search and decisions](https://github.com/genomewalker/fqdup/blob/v2.3.0/src/derep_detail/phase3_error_correct.inc) · [Empirical score](https://github.com/genomewalker/fqdup/blob/v2.3.0/include/fqdup/errcor_empirical.hpp) · [B3 checks](https://github.com/genomewalker/fqdup/blob/v2.3.0/src/derep_detail/b3_deam_merge.hpp)
