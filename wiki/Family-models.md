# Family models and mate evidence

In the [Yuka mammoth shotgun library](Shotgun-and-capture.md), 567,391 merged reads yielded 566,171 representatives with `guarded` and 565,460 with `standard`. The difference of 711 includes changes in strand handling and family rules. To isolate the effect of mate evidence, compare `guarded` with `oriented` on the same merged reads.

```bash
fqdup derep -i paired/merged.fq -o oriented.fq.gz --damage off \
  --family-model oriented -c oriented.tsv.gz
fqdup derep -i paired/merged.fq -o guarded.fq.gz --damage off \
  --family-model guarded --evidence paired/evidence.bin -c guarded.tsv.gz

for model in oriented guarded
do
  gzip -dc "$model.fq.gz" | awk 'NR % 4 == 1 {print $1}' | LC_ALL=C sort > "$model.ids"
done
LC_ALL=C comm -3 oriented.ids guarded.ids
```

With unique IDs, the first column lists representatives unique to `oriented` and the second those unique to `guarded`. The log counts [vetoed links](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L1444-L1458) as `Mate-supported bins retained`. A [different representative](#choosing-between-two-reads) can change the IDs even when the count stays the same.

## Why the search finds a candidate

Each bin holds exact copies of a sequence. These four [models](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L1878-L1905) use the original unmasked FASTQ with correction on and `--damage report` or `--damage off`. Omit extensions, prior counts and standard correction options.

| Model | Eligible bins | Decision |
|---|---|---|
| `oriented` | Same orientation and length, from 21 bases | Connected sequences and recurrence at other lengths |
| `guarded` | The same candidates as `oriented` | Original mates can veto an assignment or settle a tie |
| `auto` | Singleton and repeated sequence, same length, from 30 bases | Child qualities, composition and competing placements |
| `capture` | The same candidates as `auto` | Additional tests of founder support and repeated changes |

Only ACGT bins enter these searches. Shorter reads can still have exact copies. Offsets below start at zero.

**Example.** Two 30-base reads differ by G→C at offsets 4 and 16.

```text
Offsets    Repeated     Singleton
 0–9       ACCTGATTAC   ACCTCATTAC
10–19      GAGTCCGTCA   GAGTCCCTCA
20–29      TATGCCAGTA   TATGCCAGTA
```

**Search bound.** Split $L$ bases into $q$ blocks at $\lfloor iL/q\rfloor$ for $i=0,\ldots,q$. Each substitution spoils at most one block, so at least $q-d$ blocks survive $d$ substitutions. An insertion can shift all later blocks.

The [founder search](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/quality_families.hpp#L196-L238) uses three blocks. Here the last block matches. The code checks the full sequences and counts each placement only at its [first matching block](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/quality_families.hpp#L123-L129) per orientation.

## Following an oriented family

`oriented` and `guarded` preserve the input strand even during exact grouping. Merged qualities play no part in the graph. For [equal lengths of at least 21 bases](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/oriented.hpp#L195-L219), the [neighbor search](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/oriented.hpp#L61-L104) connects bins at Hamming distance one.

$$
d_H(x,y)=\sum_{j=0}^{L-1}\mathbf{1}[x_j\ne y_j]=1.
$$

The search removes one base at a time from an XOR fingerprint and verifies hits against the full sequences. Any substitution can connect two bins, even singletons. A chain can put sequences several differences apart in the same component.

### The same base in fragments of different lengths

For each variable site $j$, the [21-base window](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/oriented.hpp#L11-L47) starts at

$$
s=\min\lbrace\max(0,j-10),L-21\rbrace.
$$

Use the smaller of the word and its reverse complement in two-bit order. Let $W(w)$ contain the distinct lengths of [repeated bins containing that word anywhere](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/oriented.hpp#L343-L357), even outside this component. Storing three lengths suffices because the first test excludes at most one.

1. [Across lengths](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/oriented.hpp#L244-L279), any bin supports its base if $|W(w)\setminus\lbrace L\rbrace|\ge2$. Split at sites with at least two supported bases.
2. [Within each resulting group](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/oriented.hpp#L283-L318), only repeated bins can support a base. Now $|W(w)|\ge2$ suffices, including the current length. Again split where at least two bases qualify.

Each split groups all members by their bases at every qualifying site and protects the original component from singleton rescue. The [representative](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/oriented.hpp#L319-L338) has the most exact copies, then the smallest bin ID. Distances refer directly to that bin.

**Worked example.** This simplified [length control](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/tests/derep_oriented.sh#L18-L38) uses two sequences differing at base 19.

```bash
awk '
function put(s,n,  i,q) {
    for (i=1;i<=length(s);i++) q=q "I"
    while (n-->0) printf "@%05d\n%s\n+\n%s\n", ++id,s,q
}
BEGIN {
    a="CTGGTATGTCATTGATTCAGACCGTGTGTACTGGGAACGG"
    b=substr(a,1,18) "C" substr(a,20)
    put(b,2)
    put(a,3)
    put(a "A",2)
    put(b "A",2)
}' > lengths.fq

head -n 20 lengths.fq > focal.fq
for sample in focal lengths
do
  fqdup derep -i "$sample.fq" -o "$sample.out.fq" --damage off --family-model oriented
  awk 'NR % 4 == 1 {print}' "$sample.out.fq"
done
```

The first five reads give `@00003`, the first of three A copies. Adding the 41-base reads gives `@00001`, `@00003`, `@00006` and `@00008`. Both words now occur in repeated bins at lengths 40 and 41. The second test separates C and A at each length. In repeats, the words can come from different loci.

<a id="can-we-recover-an-isolated-singleton"></a>

### Isolated singleton rescue

From 30 bases, a singleton alone in its original component gets a [four-block search](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/oriented.hpp#L114-L192) against repeated bins. At most three substitutions leave one block intact, so indexing the first 32 bases or fewer per block suffices to find a candidate.

All hits within three substitutions must point to one unprotected component. A protected hit, a second component or a 4,097th visit cancels rescue. Repeated visits and failed comparisons count toward the limit. The final representative can be farther away than the hit. Rescued singletons cannot recruit others.

In the [rescue control](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/tests/derep_oriented.sh#L51-L68), a 40-base poly-A sequence has three copies. A singleton with C at bases 1, 11 and 21 matches its last block. Adding a repeated sequence with those changes plus C at 31 and 40 creates a competing component, so the singleton stays separate.

## What the original mates can establish

Keep `merged.fq` unchanged with `evidence.bin` from `merge --derep-evidence`. Alternatively, supply [ID-sorted raw mates](Derep.md#protecting-rare-changes-with-the-original-reads).

```bash
fqdup derep -i merged.sorted.fq.gz -o checked.fq.gz --damage off \
  --family-model guarded --mate1 R1.sorted.fq.gz --mate2 R2.sorted.fq.gz
```

Either source selects `guarded` by default. The [raw join](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_guard.hpp#L202-L220) needs a pair for each retained insert. Extra pairs are fine. For an ungapped insert of length $L\lt L_1+L_2$, [compare](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_evidence.hpp#L56-L73) base $j$ with R1 at $j$ and the complement of R2 at $L-1-j$ wherever covered. A merged A, C, G or T absent from both mates fails this join. Saved evidence can assign zero support to a consensus call.

### Where both mates cover the base

For [Phred+33 scores](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phred.hpp#L7-L12) $Q=0,\ldots,93$, divide error equally among three alternatives. The [odds](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_evidence.hpp#L28-L50) favor the called base over one specified alternative.

$$
e(Q)=\min(0.75,10^{-Q/10}),\qquad O(Q)=\frac{3(1-e(Q))}{e(Q)}.
$$

When both mates agree with the merged base, multiply their odds before rounding down to whole bits.

$$
b=\left\lfloor\log_2\left[O(Q_1)O(Q_2)\right]\right\rfloor.
$$

Disagreement or either error reaching 0.75 gives zero paired bits. At each site, [any overlap takes precedence](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_guard.hpp#L224-L240) over single coverage, even a disagreement. Use the strongest paired score across child copies.

Let $N$ be the proposed family's total copy count before any vetoes. A single differing site [blocks the link](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_guard.hpp#L245-L278) when

$$
2^b\gt3LN.
$$

The code accepts $b\ge64$ directly to avoid a 64-bit shift. For example, $L=60$ and $N=10$ give 1,800 trials. Eleven bits suffice.

In the [guarded control](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/tests/derep_guarded.sh#L10-L57), seven 40-base reads give $3LN=840$. A pair of Q40 calls gives 29 bits, enough to retain the initial C despite a weak second copy. Both mates confirm the terminal T. The weak internal G joins the A family. Changing only R2 opposite the T removes `@g` from the output, leaving `@b` and `@e`.

### Where only one mate covers each difference

The [joint test](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_guard.hpp#L258-L281) requires single coverage at **every** differing site. For $k$ child copies and $d$ differences from the representative, sum whole bits across copies, [capping each site at 127](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_guard.hpp#L224-L239).

$$
S=\sum_{j=1}^{d}\min\left(127,\sum_{i=1}^{k}\lfloor\log_2 O(Q_{ij})\rfloor\right).
$$

One copy with one difference always stays joined. Otherwise the [cost in bits](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_guard.hpp#L56-L71) corresponds to weights $1/[m(m+1)]$ for each size $m=k,d$, uniform subsets of copies and positions, and three alternatives per site. The link fails when

$$
S\gt\log_2\left[k(k+1)d(d+1)3^d\binom{N}{k}\binom{L}{d}\right].
$$

For example, at $N=10,L=60$, two child copies and one difference cost 16.57 bits. Two Q40 calls contribute $14+14=28$ bits.

<a id="which-of-two-reads-do-we-keep"></a>

### Choosing between two reads

A [surviving link](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_guard.hpp#L96-L129) can reverse when the original family contains two singletons of length $L\ge21$ with one difference, singly covered in both bins. For child and parent scores $b_c,b_p$, the [decision](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_guard.hpp#L171-L191) allows one bit for rounding.

$$
M=b_c-b_p-1,\qquad K=\log_2(6L).
$$

Try all four bases at the disputed offset of the 21-base window. [Search both strands](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_guard.hpp#L136-L169) of eligible fragments for each word. Keep the strongest paired score at that offset, [breaking ties](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_guard.hpp#L76-L84) by smaller left then right distance in the matched orientation.

Any competing base above $K$ preserves the current representative. Otherwise switch to the child if $M\gt0$, or if its best witness exceeds $K-M$ and differs in length **and** both end distances. The family still has two copies.

## Comparing a singleton with a founder

With merged qualities alone, `auto` compares singletons with repeated bins (founders).

```bash
fqdup derep -i sorted.fq.gz -o auto.fq.gz --family-model auto --damage off
```

The [search](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/quality_families.hpp#L175-L237) tests one or two substitutions in both orientations unless `--no-revcomp` is set. For singleton $x$ and founder $y$, [read reversed qualities](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/quality_families.hpp#L71-L84) at $L-1-j$. Matching calls cancel in the likelihood relative to a template identical to $x$.

$$
t_j=\frac{e_j}{3(1-e_j)},\qquad R_y=\prod_{j:x_j\ne y_j}t_j.
$$

A Q10 mismatch contributes about 0.037 and a Q30 mismatch about 0.000334. Averaging over three possible template changes at site $j$ gives the [variant ratio](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/quality_families.hpp#L88-L100) relative to the unchanged founder.

$$
a_j=\begin{cases}
t_j & x_j=y_j,\\
(3-e_j)/(3e_j) & x_j\ne y_j.
\end{cases}
$$

Use the larger mean over single sites or distinct pairs.

$$
V=\max\left(\frac{\sum_j a_j}{L},
\frac{2\sum_{i\lt j}a_i a_j}{L(L-1)}\right).
$$

The code multiplies each new term by the previous sum to accumulate pairs. A single-site sum reaching $L$ rules out attachment. The [quality prefilter](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/quality_families.hpp#L51-L63) skips reads whose lowest quality already gives a mismatch term at least $L$.

Exactly one placement must pass [composition](#why-composition-matters), contain no transitions and have $V\lt1$. The [ranking](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/quality_families.hpp#L242-L285) includes even failed placements. The qualifying placement must rank first and satisfy

$$
R_{\rm best}(1-V)\gt R_{\rm second}.
$$

An absent runner-up scores zero. Ties fail. At $V=0.8$ the lead must exceed fivefold. A G↔T or C↔A link also needs [another surviving child](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/quality_families.hpp#L383-L402) of that founder with neither change type and no shared mismatch position.

**Worked example.** In the [30-base pair](#why-the-search-finds-a-candidate), give both G→C differences Q10 and the other 28 sites Q30. Then $R_y=(1/27)^2$, the single-site mean is 0.645 and the pair mean is 0.215. With only these two bins, `auto` joins them. At Q30 each mismatch would contribute 999.67 to the single-site sum, preventing the join.

## Why composition matters

For base counts $n_b$, $H$ is the [log number of permutations](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/quality_families.hpp#L102-L110). The [neighborhood size](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/quality_families.hpp#L162-L179) $B_d$ counts sequences within $d=1$ or $2$ substitutions.

$$
H=\ln\frac{L!}{\prod_b n_b!},\qquad B_d=\sum_{r=0}^{d}\binom{L}{r}3^r.
$$

With $n_L$ eligible bins at length $L$ and $u$ allowed orientations (one or two), the [comparison count](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/quality_families.hpp#L138-L156) includes bins whose qualities preclude attachment.

$$
T=u\sum_{L\ge30}\binom{n_L}{2}.
$$

Under uniform permutation, the chance of a match within radius $d$ is at most $B_d\exp(-H)$ for a given comparison. The [filter](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/quality_families.hpp#L258-L264) requires both bounds multiplied by $T$ to be at most 0.01.

$$
\min(H_x,H_y)\ge\ln(T B_d/0.01).
$$

In the worked example $T=2$, $B_2=4006$ and the cutoff is 13.59. Both log counts exceed 35. A homopolymer gives zero. Genomic repeats can violate the permutation assumption.

## Capture and recurrent variants

```bash
fqdup derep -i sorted.fq.gz -o capture.fq.gz --family-model capture \
  --damage off --capture-evidence support.tsv
```

`capture` adds two checks after founder competition. For each founder copy $i$, [support](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/quality_families.hpp#L32-L41) uses its worst error probability $e_i^\star$ over the whole read, rounding down in units of $2^{-24}$.

$$
D=2^{-24}\sum_i\left\lfloor 2^{24}\left(1-\frac{e_i^\star}{3(1-e_i^\star)}\right)\right\rfloor.
$$

Any mismatch with $a_j-1\ge D$ [blocks the link](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/quality_families.hpp#L288-L300). In the [capture controls](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/tests/derep_families.sh#L132-L157), a Q10 difference gives $a_j-1\approx8.667$. Eight Q40 copies provide 7.9997 units and nine provide 8.9997. Only nine allow the join. One Q0 base in the ninth copy removes its contribution.

The [recurrence check](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/quality_families.hpp#L314-L368) protects a child if another bin one or two substitutions from the founder carries the same alternate at that coordinate. Two proposed children can protect each other. Even a bin assigned elsewhere counts. This check precedes the G↔T or C↔A witness test.

### Which variants reach the capture evidence table

`--capture-evidence` leaves assignments unchanged. Its [graph](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/capture_evidence.hpp#L72-L108) connects eligible equal-length bins of at least 30 bases by **one** substitution. The [report](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/capture_evidence.hpp#L219-L275) skips isolated bins and conflicting orientations. A site needs two bases in surviving representatives. A pair two differences apart can leave no row.

The first surviving anchor sets the orientation. `anchor_row` in the output FASTQ and `position` both start at one. Reverse complement minus-strand witnesses. `groups` counts bins, while [depth and allele counts](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/capture_evidence.hpp#L281-L297) include absorbed reads.

For $n_{aQ}$ calls of base $a$ at quality $Q$ and template fraction $p$ carrying $a$, factor out the common wrong-call probability. The [log-space calculation](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/capture_evidence.hpp#L150-L175) is equivalent to

$$
F_a(p)=\prod_Q[1+p(O(Q)-1)]^{n_{aQ}}.
$$

Average one template over four bases and two templates over both mixture directions at $p_g=2^{-g}$ for generations $g=1,\ldots,16$.

$$
U=\frac14\sum_a F_a(1),\qquad
A_{abg}=\frac{F_a(p_g)F_b(1-p_g)+F_b(p_g)F_a(1-p_g)}{2}.
$$

The reported pair weights generations equally. The inherited-error model averages over six pairs and weights generations by branch count.

$$
V_{ab}=\frac1{16}\sum_{g=1}^{16}A_{abg},\qquad
B=\frac16\sum_{a\lt b}\sum_{g=1}^{16}\frac{2^{g-1}}{2^{16}-1}A_{abg}.
$$

With [fixed rate](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/capture_evidence.hpp#L9-L12) $\phi=5.3\times10^{-7}$ per base per doubling, the [inherited-error comparison](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/capture_evidence.hpp#L177-L193) uses

$$
w=(2^{16}-1)\frac{\phi}{1-\phi},\qquad I=\frac{U+wB}{1+w}.
$$

`log_bf_quality` is $\ln(V_{ab}/U)$ and `log_bf_pcr` is $\ln(V_{ab}/I)$. Each flag requires its score to exceed $\ln(6L)$. To find rows passing both tests with fewer than two observations of at least one allele, run

```bash
awk -F '\t' 'NR==1 || (!$16 && $17 && $18)' support.tsv
```

Even when `two_copies` is true, copies can share an amplification history. Check placement and independent molecules before calling a polymorphism.

[Choose a model](Derep.md#other-family-models)
