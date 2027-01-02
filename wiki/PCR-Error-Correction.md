# PCR error correction (Phase 3)

For merged shotgun reads, `fqdup derep` can join a rare sequence to a more abundant one. A high-quality difference can keep them separate even when the score favours joining.

**Worked example.** In this [correction control](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/tests/derep_correction.sh#L35-L46), 31 reads have A at base 25 and one has T. The other 59 bases agree. Only the T changes quality between files, from Q10 (`+`) to Q40 (`I`).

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

The columns show length and copies. Expect one family of 32 at Q10 and separate families of 31 and 1 at Q40. The [quality veto](#singleton-high-quality-clamp) accounts for the difference.

[Run derep](Derep.md) · [Candidate search](#finding-parents-without-losing-eligible-matches) · [Decision score](#decision-score) · [Other family models](Family-models.md)

## Standard family model

By default, `derep` groups identical reads and reverse complements before correction. `--no-revcomp` restricts both steps to the input orientation. `--no-error-correct` stops after grouping. For original mate evidence, see [family models](Family-models.md#what-the-original-mates-can-establish).

Let $P$ and $C$ be the initial parent and child counts, including [prior counts](Derep.md#reuse-existing-counts). An [ordinary comparison](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L659-L677) requires $P\gt C$ and equal full lengths. Joining [adds counts](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L828-L843) and keeps the root representative.

The [input minimum](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L1519-L1525) defaults to 16 bases. Correction requires at least 20 interior bases. An [ambiguous base](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/arena.hpp#L410-L421) anywhere in either stored sequence excludes it.

## Damage-zone handling

`--damage report` (default) leaves grouping unchanged. With `--damage collapse`, Pass 1 uses every marked distance in the [terminal mask](Damage-Aware-Deduplication.md). Correction takes only the [initial run](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/damage_keys.hpp#L76-L82) at each end, $k_5$ then $k_3$, without overlap. For length $L$, the [zero-based interior](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L137-L155) and its length are

$$
[k_5,L-k_3),\qquad \ell=\max(0,L-k_5-k_3).
$$

For example, marks at bases 1, 2 and 5 from either end leave base 5 in the comparison. With masking off, $\ell=L$.

The [first copy](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L615-L655) supplies the stored sequence and qualities for correction. A later copy can replace the output representative only with a strictly higher [damage score](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L377-L386). For marked zero-based distances $M$ within the read, this score is

$$
\min\left(255,\sum_{i\in M}
\left(\mathbf{1}[x_i=\mathrm{T}]+\mathbf{1}[x_{L-1-i}=\mathrm{A}]\right)\right).
$$

Selection can enrich terminal damage. Estimate the original profile before grouping.

## Finding parents without losing eligible matches

Let $H$ count interior substitutions. The [search](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L677-L717) allows $H=1$ for any $C\lt P$ and $H=2$ only for $C\le2$. Each difference must be A↔T or C↔G. The [substitution filter](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/packed_ops.hpp#L38-L42) protects C↔T, G↔A, G↔T and C↔A throughout the interior. `--protect-transversions` protects the remaining two pairs too. [Multi-site damage](#multi-site-damage) and [pure gaps](#unequal-lengths) have separate rules.

### Default search

With `--errcor-bucket-cap 0`, the [minimum count](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L217-L236) at each interior length excludes groups at that count from the [parent index](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L326-L339). They remain eligible children.

Encode A, C, G and T as 00, 01, 10 and 11. For each base $b$, the [projection](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/projection.hpp#L11-L19) hashes the pattern of bits

$$
w(b)=b_0\oplus b_1.
$$

Both allowed substitutions flip both bits, preserving the projection. A and T give zero, C and G one. For lists longer than 16 IDs, [folding](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/projection.hpp#L26-L35) combines low bits 64 positions apart. Up to bit ordering,

$$
F_r(x)=\bigoplus_{i\bmod 64=r} b_0(x_i),\qquad 0\le r\lt64.
$$

**Derived bound.** Each substitution changes at most one folded bit, so

$$
\mathrm{popcount}(F(x)\oplus F(y))\le d_H(x,y).
$$

The [filter](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L614-L629) rejects counts above two. Changes 64 bases apart can cancel, so the search still checks the packed sequences. For each parent, it takes the first eligible match in order of one difference forward, one reversed, two forward, two reversed. `--no-revcomp` skips reversed matches.

### Explicitly capped search

A positive `--errcor-bucket-cap` includes minimum-count groups and [splits the interior](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/encoding.hpp#L34-L39) at $\lfloor i\ell/4\rfloor$ for $i=0,\ldots,4$. The index stores [all six block pairs](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L365-L384). Two substitutions leave at least two blocks intact. The [cap](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L397-L427) keeps the first IDs per sorted key without ranking by abundance, so it can exclude eligible parents.

`--errcor-bucket-cap-lowcomplexity` limits capping to oversized lists whose first indexed member passes the [complexity test](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L278-L290). Its distinct overlapping 4-mer count $u$ must satisfy $u\lt f(\ell-3)$, where `--errcor-bucket-cap-complexity-frac` sets $f$ (default 0.5).

### Two mismatches

```text
Parent   ACGAA CGAAC GAATG CTAGC
Child    ACGAA CGTAC GAATG CTTGC
```

**Example.** A→T at zero-based positions 7 and 17 preserves the projection. Blocks 0 and 2 also match exactly in the capped search.

### Complexity

For $n$ indexed parents of one interior length, the default search sorts $n$ keys and stores $n$ IDs. [Refinement](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L438-L448) can add one 64-bit word per posting for that length. The capped search probes six keys per orientation. With $n$ queries sharing a key, comparisons can grow as $n^2$. The H2 damage veto counter covers only orientations examined.

## Decision score

The empirical rule measures recurrence twice. Library-wide bins weight each substitution class. Support for a particular alternate base among one parent's candidate children can veto a join.

### Recurrence across the library

The [endpoint key](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/bundle_key.hpp#L23-L32) hashes the length and first and last $k=\min(12,\lfloor L/2\rfloor)$ bases of each eligible stored sequence. [Bundle occupancy](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L45-L74) counts distinct groups before correction. Unrelated molecules can share endpoints.

Each candidate mismatch enters a [bin](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/errcor_empirical.hpp#L45-L93) before scoring.

| Property | Classes for the ordinary search |
|---|---|
| Substitution, pooling complementary directions | A↔T or C↔G |
| Distance to the nearer end in the full parent, starting at zero | 0–2, 3–5, 6–10, 11 or more bases |
| Occupancy of the parent bundle | 1, 2–3, 4–7, 8–15, 16–63, 64 or more groups |

Let $D$ count [distinct parent bundles](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L906-L918) across candidate links and $b_j$ those [represented in bin](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/errcor_empirical.hpp#L246-L256) $j$. Repeated observations in one bundle count once per bin. The candidate contributes to its own bin.

**Statistical interpretation.** Treating presence in a bundle as Bernoulli with a Jeffreys prior gives the posterior

$$
\mathrm{Beta}\left(b_j+\tfrac12,D-b_j+\tfrac12\right).
$$

The [recurrence calculation](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/errcor_empirical.hpp#L130-L139) scales the mean $r_j$ to a score weight $p_j$.

$$
r_j=\frac{b_j+1/2}{D+1},\qquad p_j=\frac{r_j}{101}.
$$

With no observations the mean is one half. This frequency describes candidate bundles and cannot establish the population frequency of a variant.

### Putting quality and abundance together

Interior offset $i$ gives [full position](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L876-L887) $k_5+i$. Read the [child quality](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/packed_ops.hpp#L214-L216) there for a forward match or at $k_5+\ell-1-i$ for a reverse match. The [Phred conversion](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/lr_score.hpp#L9-L13) gives

$$
e_j=10^{-\min(60,\max(1,Q_j))/10}.
$$

The [site score](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/errcor_empirical.hpp#L226-L239) assigns $e_j/3$ to a particular substitution. The [abundance term](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/errcor_empirical.hpp#L204-L209) enters once per link, along with the [dispersion adjustment](#joint-dispersion-adjustment) $J$.

$$
S=3+\sum_{j=1}^{H}\ln\left(\frac{e_j}{3p_j}\right)
+\ln\left(\frac{P+1}{C+1}\right)+J.
$$

A join requires $S\gt0$ and both veto checks to pass. The intercept of 3 and scaling by $1/101$ are scoring choices. The score in natural-log units gives no calibrated error probability.

**Worked example.** In both files above, $D=b_1=1$, $p_1=0.75/101$, $J=0$ and $(31+1)/(1+1)=16$. At Q10,

$$
S=3+\ln\left(\frac{0.1}{3(0.75/101)}\right)+\ln16\approx7.27.
$$

At Q40, $S\approx0.37$ still passes. The veto below keeps the singleton.

**Two-site example.** For $P=3$, $C=1$, two Q24 calls, $p_j\approx0.0099$ and $J=0$,

$$
3+2\ln\left(\frac{10^{-2.4}}{3\times0.0099}\right)+\ln2\approx-0.33.
$$

Counting abundance twice would give about $+0.37$. In the [four-library comparison](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/docs/Scientific-decisions.md#L368-L386), the default rule joined all 100 one-site controls and none of the 100 two-site controls. Removing recurrence scaling at fixed intercept lost 13 true pairs.

### Singleton high-quality clamp

For parent $y$, interior position $i$ and alternate base $a$, [sum initial child counts](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1170-L1196) in the matched orientation.

$$
w_{ia}=\sum_{x\ \mathrm{candidate\ of}\ y} C_x\thinspace \mathbf{1}[x_i=a,\ y_i\ne a].
$$

Include the tested child and candidates that later fail. A two-site child contributes its full count at both positions. The [one-site](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1290-L1301) and [two-site](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1233-L1261) rules reject a link if any mismatch meets either condition.

* The child call reaches Q25.
* $w_{ia}\ge\max(2,m)$, where `--errcor-snp-min-count` sets $m$ (default 1, minimum 0).

In the example, $w_{ia}=1$. Q10 passes and Q40 fails. Another candidate with the same T would protect both. At the defaults, a child with two copies supplies enough support to veto its own join.

### Joint dispersion adjustment

For each parent, let $W=\sum_{i,a}w_{ia}$ and $r=\max_{i,a}w_{ia}/W$ when $W\gt0$. Set $\tau$ with `--errcor-snp-threshold` (0–1, default 0.20). The [adjustment](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1070-L1084) is zero for fewer than four initial parent copies or $W=0$. Otherwise use the first matching case.

$$
J=\begin{cases}
0 & r\ge\tau,\\
-1.5(r-0.10)/(\tau-0.10) & 0.10\lt r\lt\tau,\\
0.3 & r\le0.10,\ r\lt\tau\ \text{and at least three signatures},\\
0 & \text{otherwise}.
\end{cases}
$$

At the default, three equally supported changes give $r=1/3$ and no adjustment. A largest share of 0.15 subtracts 0.75. Ten equal changes add 0.3.

<a id="which-parent-gets-the-child"></a>
### Parent selection

Parents compete in [descending initial count](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L849-L856). If a parent has already joined a root, use the [root's initial count](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1150-L1165) and bundle occupancy in $S$. Dispersion and vetoes use the immediate parent's initial count and candidates. Acquired copies never increase the abundance term.

For passing parents at the same initial count, compare the [relative likelihood](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1092-L1101) of the child's calls. Matching bases cancel. A mismatch with $e_j\ge0.75$ contributes one.

$$
R_y=\prod_{j=1}^{H}\min\left(1,\frac{e_j}{3(1-e_j)}\right).
$$

A [unique maximum](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1105-L1133) transfers the child's count to the winner's root. An exact tie keeps the child separate for the rest of the ordinary search. If no proposal passes, a lower-count parent can still win.

In the [weighted control](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/tests/derep_correction.sh#L158-L185), both parents have four copies. One Q24 difference gives $R\approx0.00133$. Two Q5 differences give $R\approx0.15416^2=0.02376$. The second parent wins, yielding counts four and five. One Q10 change against each parent gives a tie and counts one, four and four.

### Legacy count rule

`--errcor-legacy-veto` replaces the default `--errcor-empirical` score and vetoes while retaining candidate search and parent competition. Reject a [one-site](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1280-L1286) or [two-site](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1222-L1228) link if any signature has at least one copy and

$$
w_{ia}\ge P_{\rm local}\tau
\begin{cases}
f & P_{\rm local}\lt c,\\
1 & P_{\rm local}\ge c.
\end{cases}
$$

$P_{\rm local}$ is the immediate parent's initial count. With `--errcor-snp-cutoff` $c=10$, `--errcor-snp-factor` $f=1.75$ and $\tau=0.20$, the fraction is 0.35 below ten copies and 0.20 thereafter. Quality can still settle competition. Multi-site damage and gap searches require empirical scoring.

### Multi-site damage

After ordinary correction, B3 tests several compatible changes together under an active collapse profile. `--b3-disable` skips it. The [H2 counters](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1241-L1243) for $-1\lt S\lt1$ are diagnostic only.

The [library screen](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1336-L1366) uses the upper median stored length, one per group. Let $q_i$ be the [larger end-specific damage probability](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/damage_profile.hpp#L113-L125) at full position $i$ and $t$ the `--b3-deam-threshold` (0.01). Over interior positions define

$$
E=\lbrace i:q_i\gt t\rbrace,\qquad A=\sum_{i\in E}q_i.
$$

Require $|E|\ge3$ (`--b3-min-n-elig`) and $A\ge0.1$ (`--b3-min-mass`). Individual positions qualify at $q_i\ge t$, including equality.

Surviving groups need at least 20 interior bases and matching [endpoint and normalized interior keys](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1402-L1420). For double-stranded libraries, [normalization](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/b3_deam_merge.hpp#L82-L104) maps T→C before $\lfloor L/2\rfloor$ and A→G elsewhere at qualifying sites. Single-stranded mode applies both mappings on either side. Each [original difference](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/b3_deam_merge.hpp#L49-L73) must fit the corresponding pair in either direction in stored orientation.

The [cross-bundle count](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1377-L1399) uses absolute position and base, pooling lengths and contexts. A child's alternate base in at least two surviving bundles [vetoes the join](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1473-L1485).

Within a bucket, [compare accumulated counts](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1425-L1469) in descending order. Fix $P$ at the start of each parent's turn. Require equal lengths, $P\gt C$, $P\ge5C$ (`--b3-count-ratio`) and $3\le H\le5$ (`--b3-max-hamming` allows 3–8).

The [binomial log likelihood ratio](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/packed_ops.hpp#L48-L55) compares child fractions $f_0=0.1$ and $f_1=0.5$. The [extra-site penalty](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/b3_deam_merge.hpp#L125-L131) subtracts $\ln5$ per difference after the first. The [first passing comparison](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1487-L1496) wins without quality competition.

$$
P\ln\frac{1-f_0}{1-f_1}+(C+H-1)\ln\frac{f_0}{f_1}\gt\ln10.
$$

**[Three-site control](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/tests/derep_correction.sh#L128-L147).** With `--damage collapse --damage-dmax 0.065 --damage-lambda 0.10 --library-type ds --no-revcomp`, CCC→TTT at offsets 12–14 gives $31\ln1.8-3\ln5\approx13.39$ for 31 parent copies and one child. This exceeds $\ln10$. Moving the changes to offsets 3–5 breaks the 12-base endpoint match and leaves two families.

<a id="what-if-the-lengths-differ"></a>
## Unequal lengths

Both optional searches compare full stored sequences with at least 20 interior bases, using [endpoint keys without length](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/bundle_key.hpp#L38-L45). The parent needs a larger initial count. Neither option supports [`--cluster-format`](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L1906-L1907).

* [`--errcor-adj-len`](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1559-L1618) runs first. For lengths differing by one, skip the first extra base in the longer sequence and require matching suffixes. A final extra base qualifies. In bundles above 16 groups, at least one member must rank in the top 16 by initial count, breaking ties by smaller ID. In length and ID order, attach each available child to the [first passing parent's root](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1621-L1657).
* [`--errcor-rescue-indels`](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1695-L1708) compares survivors with initial bundle occupancy from two up to but excluding `--rescue-bundle-hot` (50). Allow length differences and edit distances up to two. [Reject](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1865-L1879) zero edits, substitutions, mixed insertions and deletions, and incomplete edit scripts.

For parent and child prefixes of lengths $i,j$, the [banded edit distance](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/banded_ed.hpp#L39-L100) starts at $D_{i0}=i,D_{0j}=j$. Within $|i-j|\le2$, treating outside cells as infinite,

$$
D_{ij}=\min\left\lbrace
D_{i-1,j-1}+\mathbf{1}[y_{i-1}\ne x_{j-1}],
D_{i-1,j}+1,D_{i,j-1}+1
\right\rbrace.
$$

[Traceback](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/banded_ed.hpp#L121-L139) favours diagonal, deletion, then insertion on ties. In both searches, $I,D$ count extra and missing child bases. Set $M=1$ if any extra base falls in a terminal zone of the sequence containing it, otherwise zero. The [gap score](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/errcor_empirical.hpp#L213-L220) requires

$$
S_{\rm gap}=3-\alpha_I I-\alpha_D D+\beta M\gt0.
$$

`--rescue-alpha-ins` and `--rescue-alpha-del` default to 2 each. `--rescue-mask-bonus` defaults to 1 and applies once. An unmasked single insertion gives $3-2=1$. Two give $3-4=-1$, at most zero with the bonus. Rescue takes the [highest positive score](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1892-L1916), breaking ties by smaller parent ID, then [applies decisions](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L2027-L2042) by child ID and follows parent links.

### When rescue uses a sketch

[Count ordered pairs](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1720-L1745) of distinct survivors within two bases of each other's length. At or below the [32,000-pair threshold](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1783-L1784), compare directly. The default occupancy limit implies at most $49\times48=2352$ pairs.

Above that threshold, [select open syncmers](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/syncmer.hpp#L51-L81). Below 75 bases use 11-mers, otherwise 13-mers. Keep words whose first minimum canonical 7-mer hash occurs at offset 2 or 3 respectively. Retain the [smallest 8 or 16 canonical hashes](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/syncmer.hpp#L88-L116), breaking ties by position. Discard [posting lists](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/syncmer_index.hpp#L347-L364) reaching `--rescue-hash-hot` (4,096). Require [two or three hits](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1955-L1976) respectively unless `--rescue-min-hits` overrides this. [Rank parents](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/syncmer_index.hpp#L140-L159) by decreasing hits then increasing ID and compare up to `--rescue-topk` (32). These limits can miss eligible gaps.

## PCR error model

Amplification settings give a logged substitution rate. The ordinary decision score above uses no cycle count.

```bash
fqdup derep -i low.fq -o cycles.fq --damage off --no-revcomp \
  --pcr-cycles 16 --pcr-efficiency 1 --pcr-error-rate 5.3e-7
```

### Error rate formula

For $n$ cycles at efficiency $0\le E\le1$, expected growth is $(1+E)^n$. The [rate calculation](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L1943-L1951) multiplies effective doublings by the positive polymerase rate $\phi$ in substitutions per base per doubling.

$$
D_{\rm eff}=n\log_2(1+E),\qquad \epsilon_{\rm total}=\phi D_{\rm eff}.
$$

**Example.** At default efficiency one and the default Q5 rate, 16 cycles give $16\times5.3\times10^{-7}=8.48\times10^{-6}$ substitutions per base.

With `--pcr-cycles 0` (default) or a zero calculated rate, the standard path [estimates doublings](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L270-L283) from retained records $R$ and Pass 1 groups $G$ when $R\gt G\gt0$.

$$
\widehat D_{\rm eff}=\log_2(R/G).
$$

Both example files give $\log_2(32/2)=4$. With 25 million records and 5.6 million groups the estimate is about 2.16. After extension grouping each retained representative contributes one record regardless of copy count. The ratio measures residual duplication.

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

## References

Potapov V, Ong JL (2017). [Examining sources of error in PCR by single-molecule sequencing](https://doi.org/10.1371/journal.pone.0169774). *PLoS ONE* 12(1), e0169774. See Table 3, Figure 4 and Supplementary Table S4.
