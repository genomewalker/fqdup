# PCR error correction (Phase 3)

[Run derep](Derep.md) · [Candidate search](#finding-parents-without-losing-eligible-matches) · [Decision score](#decision-score) · [Other family models](Family-models.md)

`fqdup derep` groups identical reads and optionally masks damage-prone ends
before looking for likely copying errors. A rare sequence one base away
from an abundant sequence could be a copying error or an independent
variant. Phase 3 uses abundance, quality and recurrence to decide which
groups to combine. Read [Damage Aware Deduplication](Damage-Aware-Deduplication.md) for the masking
step and [Derep](Derep.md) for command options.

## Standard family model

For the additional checks using either saved or raw mate evidence, see
[guarded deduplication](Derep.md#protecting-rare-changes-with-the-original-reads).

Phase 3 starts with sequence groups from Pass 1. A proposed parent must
have strictly more support than its child. Equal-count neighbors stay
separate. `--no-revcomp` restricts both grouping and correction to the
forward orientation.

The ordinary substitution search requires at least 20 bases after excluding
masked ends. It considers one mismatch, or two mismatches when the child
has at most two copies. Each mismatch must be A↔T or C↔G. The flag
`--protect-transversions` protects these pairs as well. A more damaged
terminal sequence can win within a masked group, but absorbing a PCR
child never replaces the accepted parent's sequence with the child.

A separate multi-site rule considers deamination-compatible differences
when a damage model is active. The optional gap searches accept pure gaps
only. A gap does not provide a substituted base or a base quality for a
deletion. The gap score uses the existing insertion and deletion penalties
and a mask adjustment at the coordinate of the extra base.

## Damage-zone handling

In `--damage collapse` mode, reads with compatible terminal changes can
already belong to the same group before the correction search. The
ordinary H=1 and H=2 searches exclude the masked ends and protect
C↔T, G↔A, G↔T and C↔A substitutions throughout the remaining interior.
An unmasked transition next to a masked end does not imply absorption.

## PCR error model

The expected PCR error rate in the log provides context for the number
of absorptions. The default score below uses child quality, group support
and measured recurrence.

### Error rate formula

Following Potapov & Ong 2017:

```
ε_total = φ × D_eff

where:
  φ     = polymerase error rate (sub/base/doubling)
  D_eff = n × log₂(1 + E)     effective doublings
  n     = number of PCR cycles
  E     = per-cycle efficiency (0–1; 1.0 = ideal doubling)
```

**When `--pcr-cycles` is not given**, D_eff is estimated from the observed
duplication ratio after Pass 1:

```
D_eff_estimated = log₂(total_reads / unique_reads)
```

This estimate is logged:

```
Phase 3: D_eff=2.21 estimated from duplication ratio 25000000/5600000
  (use --pcr-cycles for explicit value)
```

**Interpreting duplication after extension grouping.** The final pass indexes
the retained representatives. Its input size therefore reflects those groups.
Cluster counts include the multiplicities of the surviving representatives.

### Polymerase error rates (Potapov & Ong 2017)

| Polymerase | φ (sub/base/doubling) | Typical use |
|---|---|---|
| Q5 (NEB) | 5.3×10⁻⁷ | Ancient DNA, high-fidelity |
| Phusion | 3.9×10⁻⁶ | General high-fidelity |
| KOD | 1.2×10⁻⁵ | High-fidelity |
| Taq | 1.5×10⁻⁴ | Older protocols |

All values from Table 3, Potapov & Ong (2017), DOI: 10.1371/journal.pone.0169774.

### Thermocycling deamination

A separate, polymerase-independent source of C→T changes during PCR is
heat-induced cytosine deamination. Potapov & Ong (2017) measured approximately
2.3×10⁻⁵ C→T events per base over 16 cycles (~1.4×10⁻⁶ per base per cycle,
~97% C→T transitions). Terminal substitutions alone cannot identify which process caused them.

---

## Finding parents without losing eligible matches

The search indexes the unmasked interior of potential parent groups.
With the default unlimited buckets, it omits the least abundant groups
at each interior length from the parent index. If the minimum count is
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
parent unless the cap removes it.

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

Let $\mathrm{D}$ count the distinct candidate bundles and $\mathrm{b_j}$ the number observed
in bin $\mathrm{j}$. For a fitted bin the baseline frequency is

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

After the empirical score, any H=1 or H=2 edge is vetoed if:
- the child carries a mismatch base with Phred ≥ `singleton_qual_min` (default
  25) **and** the mismatch is not in the terminal damage zone, **or**
- the co-occurrence count `sig` for the same `(pos, alt)` across the parent's
  bundle reaches `max(snp_min_count, 2)`

### Joint dispersion adjustment

`joint_dispersion_adj` inspects the distribution of `(pos, alt)` pairs among a
parent's candidate children. If multiple distinct variant positions cluster with
no single dominant allele, the score is penalised (evidence of real variant
diversity); three or more evenly-spread positions give a small positive push
(consistent with a PCR error cloud). This term is logged as
`Joint adj fired: neg=X pos=Y (of N parents)`.

### Multi-site damage

The B3 rule requires matching endpoint keys as well as a matching
damage-normalized interior key. The endpoint key includes the length
and up to 12 bases from each end. For example, a change within the
first 12 bases can prevent a match even if both reads have the same
damage-normalized interior. Candidates undergo a separate check of the
bases, change directions and fitted damage probabilities.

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
post-extension grouping):

Phase 3 adds approximately 2 seconds to a 31-second `derep` run. It operates
entirely in memory on the index built during Pass 1.

### Batch run: 31 ancient DNA libraries

All libraries processed with `--damage collapse --error-correct`, Q5 defaults
(φ = 5.3×10⁻⁷), D_eff estimated automatically from duplication ratio.

**Input is post-extension grouping** (`*.derep.non.fq.gz`): fastp-merged reads whose
`fqdup extend`-assembled pairs have already been deduplicated. The duplication
remaining at this stage comes from PCR copies that produced divergent assemblies
and therefore survived extension grouping. D_eff here is the residual D_eff, not the
original PCR amplification depth, hence values are much lower than the true library D_eff.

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

**D_eff** is estimated from duplication ratio (log₂(total/unique_P1)) unless
`--pcr-cycles` is given. **Absorbed** = PCR error sequences removed by Phase 3
(after damage filter). **Unique (P1)** = after damage-aware deduplication but
before Phase 3; **Unique (final)** = output sequence count.

In this historical panel, absorptions were observed only above an estimated 0.6 doublings. This observation does not define a decision threshold.

---

## References

Potapov V, Ong JL (2017). Examining sources of error in PCR by single-molecule
sequencing. *PLoS ONE* 12(1): e0169774.
DOI: [10.1371/journal.pone.0169774](https://doi.org/10.1371/journal.pone.0169774)

- Table 3: polymerase substitution error rates (φ) for Q5, Phusion, KOD, Taq
- Supplementary: thermocycling deamination experiment (~1.4×10⁻⁶ C→T/base/cycle,
  polymerase-independent)
