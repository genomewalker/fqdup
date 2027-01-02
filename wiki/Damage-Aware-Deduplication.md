# Damage-aware deduplication

`--damage report` (default) leaves grouping keys unchanged. `collapse` can group, for example, otherwise identical reads starting `CAGT` and `TAGT` if the mask marks offset zero. Use `off` to skip damage and quality control.

## Compare the two policies

Run both policies on the [SRR18349585 mammoth shotgun reads](Shotgun-and-capture.md). Disable PCR correction to isolate the effect of masking.

```bash
fqdup derep -i paired/merged.fq -o report.fq.gz \
    --damage report --no-error-correct -c report.tsv.gz
fqdup derep -i paired/merged.fq -o collapsed.fq.gz \
    --damage collapse --no-error-correct -c collapsed.tsv.gz

for table in report.tsv.gz collapsed.tsv.gz
do
    echo "$table"
    gzip -dc "$table" | awk 'NR > 1 {n++
        copies += $3
        singletons += ($3 == 1)}
        END {print n+0, "families,", singletons+0, "singletons,", copies+0, "copies"}'
done
```

Compare family and singleton counts. With the same reads retained, total copies (column three, `count`) should agree. Joining two singletons removes one family and two singletons. Hashes can change between runs.

## From terminal frequencies to a mask

In `collapse`, [activation](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/damage_profile_estimate.cpp#L254-L259) depends on [joint validation](Damage.md#conversion-and-joint-validation) $V$, the end amplitudes $d_5,d_3$ and the combined amplitude $d_c$.

$$
V \quad\text{or}\quad \max(d_5,d_3,d_c)\gt0.02.
$$

The [empirical mask](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/empirical_damage_mask.hpp#L13-L44) tests [observed fractions](Damage.md#reading-a-terminal-curve) $f_{ej}$ against background $b_e$ at each offset $j$ from end $e$.

| End | Eligible bases | Product | Background |
|---|---|---|---|
| 5′, all preparations | C and T | T | Fitted 5′ T fraction |
| 3′, double-stranded (DS) | G and A | A | Fitted 3′ A fraction |
| 3′, single-stranded (SS) | C and T | T | Interior T divided by interior T plus C |
| 3′, unknown | None | — | Excluded |

$U_{ej}$ requires an available channel, finite coverage $n_{ej}$ and both fractions in $[0,1]$. SS also needs a finite, positive interior T+C frequency. With `--mask-threshold` $0\lt t\lt1$ (default 0.05), offsets 0–14 follow

$$
M_j=\mathbf{1}\left\lbrace\exists e\in\lbrace5,3\rbrace\colon
 U_{ej},\quad n_{ej}\ge100,\quad f_{ej}-b_e\gt t\right\rbrace.
$$

**Both ends use the same mask.** A 5′ excess alone can mask a DS 3′ G/A pair. Unknown preparation uses only 5′ evidence. Gaps stay clear, as do offsets 15–31.

**Worked example.** Assume a 5′ background of 0.48 and no 3′ excess.

| Offset | T | C | Excess | Marked |
|---|---:|---:|---:|---|
| 0 | 60 | 40 | 0.12 | Yes |
| 1 | 51 | 49 | 0.03 | No |
| 2 | 56 | 44 | 0.08 | Yes |
| 3 | 54 | 36 | 0.12 | No, only 90 bases |

**Sampling bound.** For $n$ independent Bernoulli observations with probability $p$,

$$
\mathrm{SE}(\hat p)=\sqrt{\frac{p(1-p)}{n}}\le\frac{1}{2\sqrt n}.
$$

At $n=100$ the bound equals the default cutoff, 0.05. The mask performs no significance test. Estimated backgrounds, duplicate copies and adapter sequence can affect it.

If the [profile TSV](Damage.md#mask-computation) differs from grouping, check [sampling and clipping](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L1978-L2001). `--damage-deam-sample` takes the first 5,000,000 reads and `--damage-scan` scans up to 1,000,000 for adapters. Set either to 0 for all reads. `--damage-clip-pass report` reports stubs, `refit` can clip matching six-base stubs on copies for fitting and `off` skips clipping.

## What changes in a family

The [grouping key](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/damage_keys.hpp#L51-L74) uses $M_i$ and $M_{L-1-i}$ at index $i$ of a read of length $L$. Out-of-range entries count as zero.

| Preparation | C and T get the same token when | G and A get a second token when |
|---|---|---|
| DS or unknown | 5′ distance marked | 3′ distance marked |
| SS | Either distance marked | Either distance marked |

The tokens stay distinct even where the ends overlap. By default, fqdup [masks both orientations](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L329-L354) separately and keeps the smaller XXH3 128-bit hash, high half first, forward on ties. The FASTQ retains one observed [representative](Derep.md). Keep `report` if the terminal variant matters.

[PCR correction](PCR-Error-Correction.md#damage-zone-handling) [excludes](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/damage_keys.hpp#L76-L83) only the initial run of $r$ consecutive marked offsets, up to 32.

$$
k_5=\min(L,r),\qquad k_3=\min(L-k_5,r).
$$

For example, marking 0, 1 and 4 masks all three for grouping. On long reads offset 4 still enters the PCR comparison.

### Using a manual mask

This example gives the 5′ excess a half-distance of two bases and sets the 3′ amplitude to zero.

```bash
fqdup derep -i paired/merged.fq -o manual.fq.gz -c manual.tsv.gz \
    --damage collapse --no-error-correct --library-type ss \
    --damage-dmax 0.12,0 --damage-lambda 0.34657359
```

[Manual settings](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L2002-L2014) use DS rules unless `--library-type ss` is explicit. `--damage-dmax` takes one value for both ends or two in 5′,3′ order. A lone `--damage-dmax5` sets both, a lone `--damage-dmax3` leaves 5′ at zero. Amplitudes lie in $[0,1]$. Any positive amplitude activates masking.

`--damage-lambda` sets both positive rates (default 0.5 per base). Use `--damage-lambda5` or `--damage-lambda3` for one end. The [manual mask](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/damage_profile.hpp#L104-L110) tests offsets 0–31 without coverage, the 0.02 activation cutoff or `--damage-bg`.

$$
M_j=\mathbf{1}\left\lbrace\max\left(d_5 e^{-\lambda_5 j},d_3 e^{-\lambda_3 j}\right)\gt t\right\rbrace.
$$

In this example $\lambda_5=\log(2)/2$ gives 0.06 at offset 2 and about 0.042 at offset 3. Offsets 0–2 are marked at both ends.
