# Damage-aware deduplication

Suppose we find two fragments in the [horse capture library](Shotgun-and-capture.md) that start with `CAGT` and `TAGT`. The rest of the sequence is identical. Do we want to count them together? If we are interested in variation at that C, we need to see both sequences. If we suspect a terminal substitution, we can ask how many families we would join by allowing it.

## Compare the two policies

Let's use the same merged reads twice. We switch off PCR correction so that we can see what the damage mask does on its own.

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

Column three is `count`. With the same reads retained we expect its sum to stay the same. When two singletons join we have one fewer family overall, two fewer singletons and one more family of size two. To see the whole distribution, run `gzip -dc collapsed.tsv.gz | awk 'NR>1 {print $3}' | sort -n | uniq -c` and compare it with `report.tsv.gz`. The hashes themselves can change when we change the mask.

`--damage report` is the default. We get a damage estimate and the original grouping keys. `off` skips the damage and quality control pass. With `collapse` we allow the estimate to change the keys. Let's work out when our two reads can end up together.

## From terminal frequencies to a mask

First we check the library. Let $d_5$, $d_3$ and $d_c$ be the two end amplitudes and the combined amplitude from the [profile fit](Damage.md#how-much-of-the-excess-can-we-attribute-to-damage). Let $V$ denote validation by the joint damage model. The automatic mask is active in `collapse` when

$$
V \quad\text{or}\quad \max(d_5,d_3,d_c)>0.02.
$$

Now we check individual positions. Count inwards from zero at each end. At distance $j$, let $n_{ej}$ be the number of eligible bases and $f_{ej}$ the observed product fraction at end $e$. We use the [terminal counts and backgrounds](Damage.md#reading-a-terminal-curve) as follows.

| End | Eligible bases | Product | Background |
|---|---|---|---|
| 5′, all preparations | C and T | T | Fitted 5′ T fraction |
| 3′, double-stranded (DS) | G and A | A | Fitted 3′ A fraction |
| 3′, single-stranded (SS) | C and T | T | Interior T divided by interior T plus C |
| 3′, unknown | None | — | Excluded |

For SS we need a positive, finite sum of the two interior frequencies. For either end we need finite support and both $f_{ej}$ and the background $b_e$ in $[0,1]$. Write $U_{ej}$ for those checks including the availability of the channel. The threshold $t$ is `--mask-threshold`, with $0<t<1$ and default 0.05. Before testing any positions, `derep` clears all 32 entries. For $j=0,\ldots,14$ it sets

$$
M_j=\mathbf{1}\left\{\exists e\in\{5,3\}\colon
 U_{ej},\quad n_{ej}\ge100,\quad f_{ej}-b_e>t\right\}.
$$

**We use the same mask at both ends.** A 5′ observation can therefore join a 3′ G and A in a DS library, even when the 3′ channel alone has too few observations. If preparation is unknown, only 5′ contributes evidence and the key uses the DS base classes below. Positions 15–31 stay clear.

Try it with a 5′ background of 0.48 and no supporting 3′ excess.

| Offset | T | C | Excess | Marked |
|---|---:|---:|---:|---|
| 0 | 60 | 40 | 0.12 | Yes |
| 1 | 51 | 49 | 0.03 | No |
| 2 | 56 | 44 | 0.08 | Yes |
| 3 | 54 | 36 | 0.12 | No, only 90 bases |

An excess equal to the threshold fails. We leave the gap at offset 1 and stop at the observations, even if a fitted curve would continue above the threshold.

How much confidence can we put in the first row? For $n$ independent Bernoulli observations with probability $p$,

$$
\operatorname{SE}(\hat p)=\sqrt{\frac{p(1-p)}{n}}\le\frac{1}{2\sqrt n}.
$$

At 100 observations this bound is 0.05, as large as the default cutoff. We have also estimated the background, tried several offsets and possibly counted several copies of a molecule. Neither cutoff supplies a significance test. Sequence composition and adapter sequence can also shift a terminal fraction.

If the [profile TSV](Damage.md#mask-computation) and the groups surprise us, check the reads used for the fit. `derep` samples the first 5,000,000 records by default (`--damage-deam-sample`) and scans up to 1,000,000 for adapter evidence (`--damage-scan`). Set either limit to 0 for all reads. A file sorted by length can give us a very different sample. `--damage-clip-pass report` reports suspected stubs. With `refit` the fit can use copies clipped at matching six-base stubs. `off` disables that clipping pass.

## What changes in a family

For a read of length $L$ and sequence index $i$ we look up $M_i$ and $M_{L-1-i}$, taking out-of-range entries as zero. We replace bases in a temporary copy used for grouping.

| Preparation | C and T get the same token when | G and A get a second token when |
|---|---|---|
| DS or unknown | 5′ distance marked | 3′ distance marked |
| SS | Either distance marked | Either distance marked |

Both conditions can hold on a short read. The two tokens remain distinct. All other bases keep their original bytes. With reverse-complement grouping enabled (the default), we mask the reverse complement separately and take the smaller of the two XXH3 128-bit hashes, comparing the high half first. A tie keeps the forward orientation.

So our `CAGT` and `TAGT` fragments can share a key when offset 0 is marked and masking is active. An A at the same position stays distinguishable from the C. We still write an observed [representative](Derep.md). If we keep the read starting with C, the T has disappeared from the representative FASTQ. When we want to measure that variation, we keep the `report` result and compare the profiles before and after grouping.

The [PCR correction search](PCR-Error-Correction.md#damage-zone-handling) treats the ends differently from the first grouping pass. Let $r$ be the number of consecutive marked offsets starting at zero, up to 32. The excluded lengths are

$$
k_5=\min(L,r),\qquad k_3=\min(L-k_5,r).
$$

For marked offsets 0, 1 and 4, we mask all three in the first pass. On a sufficiently long read only the first two bases at either end fall outside the interior comparison. Offset 4 still counts there.

### Using a manual mask

We can also repeat the comparison with a stated model. Here we give the 5′ end a half-distance of two bases and turn off the 3′ contribution to the calculation.

```bash
fqdup derep -i paired/merged.fq -o manual.fq.gz -c manual.tsv.gz \
    --damage collapse --no-error-correct --library-type ss \
    --damage-dmax 0.12,0 --damage-lambda 0.34657359
```

These are example parameters. Use `--library-type ss` for SS token rules. Without that explicit setting the manual key uses the DS rules. One `--damage-dmax` value sets both ends. Two comma-separated values set 5′ then 3′. We can set them separately with `--damage-dmax5` and `--damage-dmax3`. A lone 5′ value carries over to 3′, whereas a lone 3′ value leaves 5′ at zero. Amplitudes lie in $[0,1]$. At least one positive amplitude activates the manual mask.

`--damage-lambda` sets both decay rates in inverse bases. `--damage-lambda5` and `--damage-lambda3` set one each. Rates must be positive and default to 0.5. For each $j=0,\ldots,31$ the test is

$$
M_j=\mathbf{1}\left\{\max\left(d_5 e^{-\lambda_5 j},d_3 e^{-\lambda_3 j}\right)>t\right\}.
$$

We are supplying excesses directly. Coverage, the automatic activation threshold and `--damage-bg` (default 0.02) do not enter this comparison. With $\lambda_5=\log(2)/2$ the excess is 0.06 at offset 2 and about 0.042 at offset 3. We mark 0–2 **at both ends**, even though we set the 3′ amplitude to zero.
