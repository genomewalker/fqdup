# PCR error correction (Phase 3)

We have 32 reads of 60 bases. In 31 of them we have an A at position 25 and in the remaining read we have a T. The other 59 bases are identical. If we keep just the most abundant sequence, what happens to the T?

Let's make the small FASTQ used in the [correction controls](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/tests/derep_correction.sh). We will change the quality of that T and leave everything else alone. In Phred+33, `+` is Q10 and `I` is Q40.

```bash
awk 'BEGIN {
    s="CAGCAAGCTGACCCGTTCTGCAGCATGGCCATTTGCGACATACTCCGCGTGCAAGGTACT"
    for (i=1;i<=length(s);i++) q=q "I"
    for (i=1;i<=31;i++) printf "@read%02d\n%s\n+\n%s\n",i,s,q
    x=substr(s,1,24) "T" substr(s,26)
    print "@read32\n" x "\n+\n" substr(q,1,24) "+" substr(q,26)
}' > low.fq
awk 'NR==128 {sub(/\+/,"I")} 1' low.fq > high.fq

for sample in low high
do
  fqdup derep -i "$sample.fq" -o "$sample.out.fq" -c "$sample.tsv.gz" \
    --family-model standard --damage off --no-revcomp
  gzip -dc "$sample.tsv.gz" | awk 'NR>1 {print $2,$3}'
done
```

Read the two columns as length and number of copies. With Q10 we get one family of 32. With Q40 we get two families of 31 and 1. We had the same abundance ratio in both files. Let's work out where the decision changed.

[Run derep](Derep.md) · [Candidate search](#finding-parents-without-losing-eligible-matches) · [Decision score](#decision-score) · [Other family models](Family-models.md)

## Standard family model

By default `derep` groups identical reads and their reverse complements, then looks for errors between groups. Here we used `--no-revcomp` to work in the direction in which we wrote the reads. It restricts grouping and correction. With `--no-error-correct` we stop after grouping. If we supply original mate evidence we use a [different family model](Family-models.md#what-the-original-mates-can-establish).

Call the more abundant group the parent and the proposed addition the child. Let $P$ and $C$ be their initial counts, including any [prior counts](Derep.md#reuse-existing-counts). The ordinary search requires $P>C$. Two groups with two reads each remain separate even if every disputed call has low quality. We keep the original representative of the surviving group and add the counts. We never convert the T to an A in the input FASTQ.

A retained read can be too short for correction. The input minimum defaults to 16 bases. Ordinary correction needs at least 20 bases **after** excluding the terminal zones. The two stored sequences must have the same full length and contain only A, C, G and T. An N even outside the compared interior excludes the sequence.

## Damage-zone handling

With `--damage report`, the default, we can inspect damage without using it for grouping. With `--damage collapse` we use the [terminal mask](Damage-Aware-Deduplication.md). Pass 1 uses every marked distance. For correction we count only the consecutive marked bases starting at each end. Call these counts $k_5$ and $k_3$ and the read length $L$. In zero-based coordinates our interior is

$$
[k_5,L-k_3),\qquad \ell=\max(0,L-k_5-k_3).
$$

If distances 1, 2 and 5 from the ends are marked, we start at base 3 and still compare base 5. With masking off, $\ell=L$.

There is a subtlety when we go back to the output read. Within a masked group the first sequence and its qualities enter the correction search. A later copy can become the output representative if it scores strictly higher for terminal damage. For marked zero-based distances $M$ within the read, that score is

$$
\min\left(255,\sum_{i\in M}
\left(\mathbf{1}[x_i=\mathrm{T}]+\mathbf{1}[x_{L-1-i}=\mathrm{A}]\right)\right).
$$

The output record can therefore show more damage than a typical member of its group. We would estimate the original profile before selecting representatives.

## Finding parents without losing eligible matches

Count the substitutions in the aligned interiors as $H$. A single substitution can enter the search for any $C<P$. Two can enter only if $C\le2$. Each difference must be A↔T or C↔G. The ordinary search protects C↔T, G↔A, G↔T and C↔A everywhere in the interior, including the first base after a masked end. `--protect-transversions` protects the remaining two pairs too. [Multi-site damage](#multi-site-damage) and [pure gaps](#what-if-the-lengths-differ) have separate rules.

### Default search

With `--errcor-bucket-cap 0` we group eligible sequences by interior length. If the smallest count for this length is $m$, every child has $C\ge m$. No group at that minimum can be a parent. We can leave it out of the parent index and still query it as a child.

Encode A, C, G and T as 00, 01, 10 and 11. For the two bits of a base $b$ compute

$$
w(b)=b_0\oplus b_1.
$$

A and T give zero, C and G give one. Both permitted substitutions flip both bits. The XOR stays the same. We can hash the entire pattern of zeros and ones and look up the child once in each allowed orientation.

For a list of more than 16 IDs (64 bytes of IDs), we also keep the low bit of each base and XOR together positions 64 apart. Up to bit ordering, bit $r$ of this word is

$$
F_r(x)=\bigoplus_{i\bmod 64=r} b_0(x_i),\qquad 0\le r<64.
$$

A substitution changes at most one bit. Consequently

$$
\operatorname{popcount}(F(x)\oplus F(y))\le d_H(x,y).
$$

Above two we can discard the hit. Two differences 64 bases apart can cancel, so we still compare the packed sequences. For each distinct parent ID we take the first eligible comparison in this order, one difference forward, one reversed, two forward, two reversed. We skip the reverse complements with `--no-revcomp`.

### Explicitly capped search

A positive `--errcor-bucket-cap` changes the index. We include the minimum-count groups too and split the interior at $\lfloor i\ell/4\rfloor$ for $i=0,\ldots,4$. We index all six pairs of blocks. Two substitutions leave at least two blocks intact. Their key retrieves the parent unless the cap removes it. We keep the first IDs up to the cap after sorting by key. There is no abundance ranking within a key.

With `--errcor-bucket-cap-lowcomplexity` only oversized lists whose first indexed member passes the low-complexity test are shortened. Count the distinct overlapping 4-mers $u$ in its interior. With `--errcor-bucket-cap-complexity-frac` set to $f$ (default 0.5), the condition is $u<f(\ell-3)$. This tests one member for the whole list. A cap can change the final families.

### Two mismatches

Here are four blocks of five bases each.

```text
Parent   ACGAA CGAAC GAATG CTAGC
Child    ACGAA CGTAC GAATG CTTGC
```

At zero-based positions 7 and 17 we have A in the parent and T in the child. The projection is identical throughout. Blocks 0 and 2 also give an exact key in the capped search. With a singleton child and more than one parent copy we can now ask whether both T calls are plausible errors.

### Complexity

For $n$ indexed parents of one interior length we sort $n$ keys and store $n$ IDs in the default search. If a list needs the extra comparison we allocate one 64-bit word per posting for that length. The capped search builds six sets of keys and makes six probes per orientation. If most sequences share a key the total number of comparisons can still grow as $n^2$. The H2 damage veto counter counts only orientations actually examined. Differences excluded by the index never reach it.

## Decision score

Let's go back to our T at position 25. We need two different counts of recurrence. First we ask how often this **kind** of change appears among candidate parents across the library. Then we ask how many copies carry **this T at this position** among the candidate children of this particular parent.

### Recurrence across the library

We group eligible stored sequences into bundles by a hash of the length and the first and last $k=\min(12,\lfloor L/2\rfloor)$ bases for the lengths we compare. Bundle occupancy counts distinct groups, before absorption. A bundle approximates shared endpoints. Unrelated molecules can have the same ends.

For each eligible candidate link, before deciding whether to accept it, we put each mismatch into a bin using the following three properties.

| Property | Classes for the ordinary search |
|---|---|
| Substitution, pooling complementary directions | A↔T or C↔G |
| Distance to the nearer end in the full parent, starting at zero | 0–2, 3–5, 6–10, 11 or more bases |
| Occupancy of the parent bundle | 1, 2–3, 4–7, 8–15, 16–63, 64 or more groups |

Let $D$ count the distinct **parent** bundles among all candidate links and $b_j$ the number represented in the bin for mismatch $j$. Repeated observations in one bundle count once in that bin. If we model presence in a bundle as a Bernoulli observation with a Jeffreys prior, the posterior is

$$
\operatorname{Beta}\left(b_j+\tfrac12,D-b_j+\tfrac12\right).
$$

We take its mean $r_j$ and scale it to get the weight $p_j$ used in the score.

$$
r_j=\frac{b_j+1/2}{D+1},\qquad p_j=\frac{r_j}{101}.
$$

With no observations the mean is one half. Our link contributes to its own bin. Candidate selection, shared endpoints and pooling across sites limit what we can infer from this frequency. We cannot read off the population frequency of the T.

### Putting quality and abundance together

For an interior offset $i$ we use full parent position $k_5+i$ for the bin. We look up the quality at $k_5+i$ in the stored child or $k_5+\ell-1-i$ in that child for a reverse-complement match. We clamp the Phred quality $Q_j$ to the range 1 through 60 and set

$$
e_j=10^{-\min(60,\max(1,Q_j))/10}.
$$

Sharing the error among three possible substitutions gives $e_j/3$ for a particular call. Add one to each count to smooth the abundance ratio. For $H$ differences the heuristic score in natural-log units is

$$
S=3+\sum_{j=1}^{H}\ln\left(\frac{e_j}{3p_j}\right)
+\ln\left(\frac{P+1}{C+1}\right)+J.
$$

We require $S>0$ and both [veto checks](#singleton-high-quality-clamp) to pass. Here $J$ is the [dispersion adjustment](#joint-dispersion-adjustment). The intercept of 3 multiplies the odds scale by about 20.1. The intercept and the factor $1/101$ are operating choices. The score has no calibrated interpretation as the probability of a PCR error.

In each of our FASTQ files there is one candidate parent bundle. It contributes once to the A↔T bin. Thus $D=b_1=1$, $p_1=0.75/101$, $J=0$ and $(31+1)/(1+1)=16$. For Q10 we get

$$
S=3+\ln\left(\frac{0.1}{3(0.75/101)}\right)+\ln16\approx7.27.
$$

At Q40 the score is still positive, about 0.37. The change in the output comes from the quality veto.

With **two** differences we have two qualities and only one abundance ratio. In the [four-library comparison](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/docs/Scientific-decisions.md#counting-family-abundance-once), take $P=3$, $C=1$, two Q24 calls, $p_j\approx0.0099$ and $J=0$. We get

$$
3+2\ln\left(\frac{10^{-2.4}}{3\times0.0099}\right)+\ln2\approx-0.33.
$$

Adding the count term again would give about $+0.37$ and reverse the decision. In the control sets the rule joined all 100 one-site examples and none of the 100 two-site examples. Removing the recurrence scaling while holding the intercept fixed lost 13 true pairs across the four simulated libraries. These controls tell us which side of the boundary those examples fall on. They cannot establish an optimal threshold for another library.

### Singleton high-quality clamp

For parent $y$, position $i$ and alternate base $a$, sum the initial counts of all its candidate children carrying that change, including the child we are testing.

$$
w_{ia}=\sum_{x\ \mathrm{candidate\ of}\ y} C_x\,\mathbf{1}[x_i=a,\ y_i\ne a].
$$

Use the child's matched orientation. A two-site child contributes its full count at both sites. Candidates still count if their own score or quality will later keep them separate. We reject an ordinary link if **either** condition holds at **any** mismatch.

- The child's quality reaches Q25. This applies even to the first interior base and even with 40 parent copies.
- $w_{ia}\ge\max(2,m)$, where $m$ is `--errcor-snp-min-count` (default 1, minimum 0).

Our T has $w_{ia}=1$. Q10 passes and Q40 fails. A child with two copies can enter the two-site search but its own support already reaches the default veto. Only singletons can be absorbed by the ordinary empirical rule at the defaults. If a second candidate carries the same T, even our Q10 singleton stays separate.

### Joint dispersion adjustment

For this parent let $W=\sum_{i,a}w_{ia}$ and, when $W>0$, $r=\max_{i,a}w_{ia}/W$. We are measuring concentration of support, irrespective of how far apart the changes are. Let $\tau$ be `--errcor-snp-threshold`, between 0 and 1, default 0.20. With fewer than four original parent copies or $W=0$ set $J=0$. Otherwise apply the first matching case.

$$
J=\begin{cases}
0 & r\ge\tau,\\
-1.5(r-0.10)/(\tau-0.10) & 0.10<r<\tau,\\
0.3 & r\le0.10,\ r<\tau\ \text{and at least three signatures},\\
0 & \text{otherwise}.
\end{cases}
$$

At the default, three equally supported changes give $r=1/3$ and no adjustment. A largest share of 0.15 subtracts 0.75. Ten equal changes give $r=0.10$ and add 0.3. The log counts parents with positive and negative adjustments.

### Which parent gets the child?

We process parents in descending order of **initial** copy count. A failed proposal leaves the child available for a lower count. If a proposed parent already joined another group, we use that root's initial count and bundle occupancy in $S$. We still use the immediate parent's original count and candidate signatures for dispersion and the vetoes. New copies acquired during correction do not increase the abundance term.

For all passing proposals at the same initial parent count we compare the likelihood of the child's calls under each parent relative to the child's own sequence. A match cancels. A mismatch with error probability at least 0.75 contributes one.

$$
R_y=\prod_{j=1}^{H}\min\left(1,\frac{e_j}{3(1-e_j)}\right).
$$

A unique maximum wins. An exact tie at the maximum keeps the child separate for the rest of the ordinary search, even if a less abundant parent would pass. We follow the winning parent's links to the root and transfer the child's accumulated count there. The representative stays with the root.

In the `weighted` [control](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/tests/derep_correction.sh) both parents have four copies. One differs at Q24, giving $R\approx0.00133$. The other differs at two Q5 sites, giving $R\approx0.15416^2=0.02376$. Both pass and the second gets the singleton. The counts become four and five. With one Q10 change against each of two equally abundant parents we have a tie and get one, four and four.

### Legacy count rule

`--errcor-empirical` is the default. With `--errcor-legacy-veto` the same ordinary candidate screen and competition apply. In place of the score and its vetoes we reject a link if any signature has at least one copy and

$$
w_{ia}\ge P_{\rm local}\tau
\begin{cases}
f & P_{\rm local}<c,\\
1 & P_{\rm local}\ge c.
\end{cases}
$$

Here $P_{\rm local}$ is the immediate parent's initial count. With `--errcor-snp-cutoff 10` and `--errcor-snp-factor 1.75` the fraction is 0.35 below ten copies and 0.20 from ten onwards. The minimum signature count is fixed at one in this rule. Qualities can still settle competition between passing parents. The separate damage and gap searches require the empirical rule.

### Multi-site damage

With an active collapse profile, after ordinary correction we can look for several compatible changes together. This search is called B3 in the log. `--b3-disable` skips it. The H2 counter for scores within one nat of zero is diagnostic only.

Take the upper median of the stored group lengths, one length per group. For that length let $q_i$ be the [profile probability](Damage-Aware-Deduplication.md) at full position $i$ and $t$ be `--b3-deam-threshold` (0.01). In the interior define

$$
E=\{i:q_i>t\},\qquad A=\sum_{i\in E}q_i.
$$

We run the search only if $|E|\ge3$ (`--b3-min-n-elig`) and $A\ge0.1$ (`--b3-min-mass`). For individual sequences the comparison includes equality, $q_i\ge t$.

For surviving eligible groups with at least 20 interior bases we need the same endpoint bundle and the same normalized interior key. At eligible positions in a double-stranded library we map T to C for $i<\lfloor L/2\rfloor$ and A to G elsewhere. In single-stranded mode we make both mappings on either side. We compare the stored orientations and verify each original difference in either direction against the corresponding pair and probability.

We also count distinct surviving endpoint bundles carrying each base at each eligible **absolute** position. If the child's base at any difference occurs in at least two bundles we veto the join. This lookup omits length and local sequence, so unrelated fragments can contribute.

Within a bucket we consider parents in descending accumulated count after ordinary correction. We take $P$ at the start of that parent's turn and compare with each still available child's count $C$. We need $P>C$, $P\ge5C$ (`--b3-count-ratio`) and $3\le H\le5$ (`--b3-max-hamming` can range from 3 to 8). Comparing child fractions $f_0=0.1$ and $f_1=0.5$ gives a binomial log likelihood ratio with an extra $\ln(f_0/f_1)$ for every difference after the first. We require

$$
P\ln\frac{1-f_0}{1-f_1}+(C+H-1)\ln\frac{f_0}{f_1}>\ln10.
$$

Each additional change subtracts $\ln5$. We absorb on the first successful comparison. There is no quality competition here.

In the [three-site control](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/tests/derep_correction.sh) we have 31 parent copies and one child. With `--damage collapse --damage-dmax 0.065 --damage-lambda 0.10 --library-type ds --no-revcomp`, changing CCC to TTT at offsets 12–14 gives $31\ln1.8-3\ln5\approx13.39$, above $\ln10$. The reads form one family. Move the changes to offsets 3–5 and we retain two families. Those bases lie inside the first 12 used for the endpoint key. We never get to the count test.

## What if the lengths differ?

Both optional searches require eligible interiors of at least 20 bases and use the full stored sequences. We group by the endpoint key without the length term and require a strictly larger initial count for the parent. Neither option works with `--cluster-format`. With both enabled the adjacent-length search runs first.

- `--errcor-adj-len` considers lengths differing by one. In bundles larger than 16 groups at least one member of the pair must be among the top 16 by initial count, breaking ties by smaller ID. We scan in length and ID order, skip the first extra base in the longer sequence and require the remaining suffixes to agree. An extra final base also qualifies. We attach a still available child to the first passing parent's root.
- `--errcor-rescue-indels` searches surviving groups at length difference at most two. We require initial endpoint occupancy at least two and below `--rescue-bundle-hot` (50). A banded edit comparison allows at most two edits. We discard zero edits, substitutions, mixed insertions and deletions, and incomplete edit scripts.

For parent and child prefixes of lengths $i,j$, start with $D_{i0}=i,D_{0j}=j$ and compute within $|i-j|\le2$, treating entries outside as infinite,

$$
D_{ij}=\min\left\{
D_{i-1,j-1}+\mathbf{1}[y_{i-1}\ne x_{j-1}],
D_{i-1,j}+1,D_{i,j-1}+1
\right\}.
$$

Traceback prefers diagonal, deletion, then insertion on equal cost. For both searches let $I,D$ count extra child bases and missing child bases respectively. Set $M=1$ if any extra base lies in a terminal zone of the sequence containing it, otherwise zero. We require

$$
S_{\rm gap}=3-\alpha_I I-\alpha_D D+\beta M>0.
$$

`--rescue-alpha-ins` and `--rescue-alpha-del` default to 2 each. `--rescue-mask-bonus` defaults to 1 and applies once. There is no substitution quality or abundance term in this score. An unmasked single insertion gives $3-2=1$. Two give $3-4=-1$ and even the bonus only brings us to zero. At the defaults a two-base gap cannot pass. Rescue chooses the highest positive score, then the smaller parent ID, applying decisions by child ID and following parent links.

### When rescue uses a sketch

Count ordered pairs of distinct survivors in the bundle within two bases of each other's length. With 32,000 pairs or fewer we compare the sequences directly. With the default occupancy cutoff we have at most $49\times48=2352$. Raising the cutoff can activate a restricted search above 32,000 pairs.

For a read shorter than 75 bases we use 11-mers, otherwise 13-mers. Within each we hash canonical 7-mers and keep the enclosing word when the first minimum is at offset 2 or 3 respectively. Retain the smallest 8 or 16 canonical word hashes respectively, breaking ties by position. Discard posting lists reaching `--rescue-hash-hot` (4,096). Require at least 2 or 3 hits respectively unless we set `--rescue-min-hits`. Rank eligible parents by decreasing hits then increasing ID and compare up to `--rescue-topk` (32). These limits can exclude an otherwise acceptable gap.

## PCR error model

We have made every ordinary grouping decision without specifying how many cycles we ran. If we know the amplification conditions we can record the expected substitutions per base in the log.

```bash
fqdup derep -i low.fq -o cycles.fq --damage off --no-revcomp \
  --pcr-cycles 16 --pcr-efficiency 1 --pcr-error-rate 5.3e-7
```

### Error rate formula

For $n$ cycles and efficiency $0\le E\le1$, expected growth is $(1+E)^n$. Express this as doublings and multiply by the positive polymerase error rate $\phi$ in substitutions per base per doubling.

$$
D_{\rm eff}=n\log_2(1+E),\qquad \epsilon_{\rm total}=\phi D_{\rm eff}.
$$

At the default efficiency of one and the default Q5 rate, 16 cycles give $16\times5.3\times10^{-7}=8.48\times10^{-6}$ substitutions per base.

With `--pcr-cycles 0` (the default), or if the calculated rate is zero, the standard path can estimate doublings from duplication. For retained record count $R$ and Pass 1 group count $G$ with $R>G>0$ it uses

$$
\widehat D_{\rm eff}=\log_2(R/G).
$$

Our 32 records give two initial groups and four estimated doublings in both files. With 25 million records and 5.6 million groups we get about 2.16. After extension grouping each retained representative contributes one record to $R$ even if it carries many copies. The ratio measures residual duplication. We cannot reconstruct the original amplification depth from it.

### Polymerase error rates (Potapov & Ong 2017)

| Polymerase | Substitutions per base per doubling |
|---|---:|
| Q5 (NEB) | 5.3 × 10⁻⁷ |
| Phusion | 3.9 × 10⁻⁶ |
| KOD | 1.2 × 10⁻⁵ |
| Taq | 1.5 × 10⁻⁴ |

These are assay averages from [Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC5218489/).

### Thermocycling deamination

In mock thermocycling without polymerase, Potapov and Ong measured about 2.3 × 10⁻⁵ mutations per base over 16 cycles, or 1.4 × 10⁻⁶ per base per cycle. C→T accounted for 97% of the mutations. A terminal C→T alone cannot tell us when deamination occurred.

For our original T at base 25 we can explain exactly why we kept the Q40 record. We still need the [original mates](Family-models.md#what-the-original-mates-can-establish) or independent fragments to investigate the change. A high-quality read can faithfully reproduce an error that arose during amplification.

## References

Potapov V, Ong JL (2017). [Examining sources of error in PCR by single-molecule sequencing](https://doi.org/10.1371/journal.pone.0169774). *PLoS ONE* 12(1), e0169774. See Table 3, Figure 4 and Supplementary Table S4.

[Phase 3](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/derep_detail/phase3_error_correct.inc) · [Empirical score](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/include/fqdup/errcor_empirical.hpp) · [Multi-site damage](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/derep_detail/b3_deam_merge.hpp) · [Gap comparison](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/derep_detail/banded_ed.hpp)
