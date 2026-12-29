# Damage-aware deduplication

[Profile damage](Damage.md) · [Dereplicate](Derep.md) · [PCR correction](PCR-Error-Correction.md)

Two copies of a fragment can differ at a terminal base. Should `derep` treat C and T at that position as equivalent when it groups the copies? The answer depends on the library preparation and on what you intend to measure.

## Compare the two policies

```bash
fqdup derep -i merged.fq.gz -o report.fq.gz --damage report
fqdup derep -i merged.fq.gz -o collapsed.fq.gz --damage collapse
```

The default `report` policy leaves the keys unmasked. The `collapse` policy allows selected terminal substitutions to share a key. Keep the unmasked run when terminal alleles or the damage profile itself are an endpoint. Compare the retained family counts, the size distribution and both end profiles.

## From terminal frequencies to a mask

Index positions inward from each end. At the 5′ end the observed fraction is

$$
\mathrm{f_5(j)=\frac{T_j}{C_j+T_j}.}
$$

At the 3′ end it depends on preparation.

| Library | 3′ fraction | Classes joined at masked positions |
|---|---|---|
| Double-stranded | A / (A + G) | C with T at 5′, G with A at 3′ |
| Single-stranded | T / (T + C) | C with T and G with A at either end, as two separate classes |

Subtract the fitted background for the corresponding channel. The empirical mask uses excess strictly above the threshold, 0.05 by default. A position with insufficient coverage contributes zero. A single hole between two marked positions is filled. In the neutral fallback only the 5′ signal contributes. A separate library-level signal check controls whether the empirical profile is active.

For example, suppose the first three 5′ fractions are 0.60, 0.51 and 0.56 with background 0.48. The excesses are 0.12, 0.03 and 0.08. Positions 1 and 3 pass directly. Position 2 enters through the one-position gap rule. The same 0.03 excess outside that interval would fail.

## What changes in a family

At a masked double-stranded 5′ position, `CAGT…` and `TAGT…` receive the same comparison token for the first base. An A at that position remains distinct. The key transformation does not rewrite C as T in the output. The representative still comes from the family's observations.

Masking can group genuinely different alleles. The terminal fraction is a composition statistic, so a change in base composition can mimic damage. Check the [profile](Damage.md) and library preparation before choosing a manual `--damage-dmax` with `--damage collapse`. The later [error-correction pass](PCR-Error-Correction.md) has separate eligibility rules.

[Profile estimation](https://github.com/genomewalker/fqdup/blob/v2.3.0/src/damage_profile_estimate.cpp) · [Key construction](https://github.com/genomewalker/fqdup/blob/v2.3.0/src/derep_detail/damage_keys.hpp)
