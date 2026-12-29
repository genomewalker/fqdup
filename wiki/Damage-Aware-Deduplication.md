# Damage-aware deduplication

[Profile damage](Damage.md) · [Dereplicate](Derep.md) · [PCR correction](PCR-Error-Correction.md)

A C and a T at the first base of two otherwise identical reads may
represent damage or a real allele. If that difference is the signal
you want to measure, start with unmasked grouping.

## Compare the two policies

```bash
fqdup derep -i merged.fq.gz -o report.fq.gz --damage report --no-error-correct -c report.tsv.gz
fqdup derep -i merged.fq.gz -o collapsed.fq.gz --damage collapse --no-error-correct -c collapsed.tsv.gz
```

Both commands disable PCR correction so you can measure the effect of
masking alone. The default `report` policy leaves the keys unmasked.
With `collapse`, selected terminal differences can share a key. Compare
the number of groups and the distribution of `count` in the two cluster
files. Check both end profiles before using the collapsed reads to
estimate damage. The choice of representative can change those profiles.

## From terminal frequencies to a mask

Count inwards from each end, starting at 1. Among reads with C or T at
5′ position $\mathrm{j}$, the observed fraction carrying T is

$$
\mathrm{f_5(j)=\frac{T_j}{C_j+T_j}.}
$$

At the 3′ end it depends on preparation.

| Library | 3′ fraction | Classes joined at masked positions |
|---|---|---|
| Double-stranded | A / (A + G) | C with T at 5′, G with A at 3′ |
| Single-stranded | T / (T + C) | C with T and G with A at either end, as two separate classes |

At each distance subtract the corresponding background from each fraction.
The single-stranded 3′ channel uses the background T fraction among C and T.
A channel with fewer than 100 observations in its denominator contributes
zero excess. In neutral mode only the 5′ channel contributes.

**Both ends share one mask.** If either excess is strictly above
`--mask-threshold` (default 0.05), that distance is marked at both ends.
A single unmarked position between two marked positions is filled in.
The empirical profile is active when a fitted amplitude at either end
or the combined amplitude exceeds 0.02, or the fit validates damage.

Suppose the first three 5′ fractions are 0.60, 0.51 and 0.56 with
background 0.48 and sufficient coverage. The excesses are 0.12, 0.03
and 0.08. Positions 1 and 3 pass directly. Position 2 enters through
the gap rule. In a double-stranded library this also allows G and A
to group at the corresponding 3′ positions, even if the 3′ signal
alone would have marked none of them.

## What changes in a family

At a masked double-stranded 5′ position, `CAGT…` and `TAGT…` receive the same comparison token for the first base. An A at that position remains distinct. The key transformation does not rewrite C as T in the output. The representative still comes from the family's observations.

Pass 1 applies every marked distance. The later [PCR correction search](PCR-Error-Correction.md#damage-zone-handling)
excludes only the continuous marked run at each end. With positions 1,
2 and 5 marked, position 5 still participates in the interior comparison.

Base composition alone can shift a terminal fraction. Inspect the
[profile](Damage.md) and check library preparation before overriding the fit.
With `--damage collapse --damage-dmax`, the supplied amplitudes and decay
parameters determine the mask after QC. For single-stranded libraries
also specify `--library-type ss` so the manual mask uses both base classes
at both ends.

[Profile estimation](https://github.com/genomewalker/fqdup/blob/v2.3.0/src/damage_profile_estimate.cpp) · [Key construction and interior bounds](https://github.com/genomewalker/fqdup/blob/v2.3.0/src/derep_detail/damage_keys.hpp) · [Manual settings](https://github.com/genomewalker/fqdup/blob/v2.3.0/src/derep.cpp#L1995-L2007)
