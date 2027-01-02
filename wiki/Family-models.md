# Family models and mate evidence

In the [horse capture library](Shotgun-and-capture.md) we have 131,618 merged reads. We keep 124,240 representatives with `guarded` and 124,413 with `standard`. Can we tell which bases we lost by subtracting the two counts?

Let's go back to the merged reads. We would like to know whether a change seen in just one fragment was read by both mates. We kept the evidence when we ran `merge`, so we can do the comparison on exactly the same FASTQ.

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

With unique identifiers the first column gives us representatives found only in `oriented` and the second those found only in `guarded`. Look for `Mate-supported bins retained` in the log. It counts links rejected with the mate evidence. We can also [change the representative](#which-of-two-reads-do-we-keep) without changing the family size. This is why we compare IDs as well as counts.

We use `oriented` here to isolate the effect of the mates. [Standard correction](PCR-Error-Correction.md) has its own abundance, orientation and quality rules. The difference of 173 in the horse example cannot tell us how many alleles the mates protected.

## Why the search finds a candidate

We start with bins of identical sequences. The count of a bin is the number of copies we have of that sequence. For all four models below we use the original unmasked FASTQ, without extension grouping or prior counts. Leave correction on. We can use `--damage report` for a profile or `--damage off` as above. The standard correction settings do not carry over to these models.

| Model | Which bins can meet? | What decides the family? |
|---|---|---|
| `oriented` | Same orientation and length, from 21 bases | Connected sequences and recurrence at other lengths |
| `guarded` | The same candidates as `oriented` | Original mates can veto an assignment or settle a tie |
| `auto` | Singleton and repeated sequence, same length, from 30 bases | Child qualities, composition and competing placements |
| `capture` | The same candidates as `auto` | Additional tests of founder support and repeated changes |

Only eligible A, C, G and T sequences enter these searches. Shorter reads can still have exact copies. Throughout this page we count positions from zero unless we are reading a FASTQ or table with one-based coordinates.

Let's take two 30-base reads. We have changed G to C at offsets 4 and 16.

```text
Offsets    Repeated     Singleton
 0–9       ACCTGATTAC   ACCTCATTAC
10–19      GAGTCCGTCA   GAGTCCCTCA
20–29      TATGCCAGTA   TATGCCAGTA
```

Divide a sequence of length $L$ into $q$ blocks with boundaries $\lfloor iL/q\rfloor$ for $i=0,\ldots,q$. Each substitution spoils one block at most. With $d$ substitutions, at least $q-d$ blocks are intact. Here $q=3$ and the last block brings the two sequences together. We still have to check the original bases. An insertion can shift all the following blocks.

The `auto` and `capture` searches count the placement only at the first matching block, once per allowed orientation. The [standard search](PCR-Error-Correction.md#finding-parents-without-losing-eligible-matches) can use a single A/T versus C/G projection because it restricts the substitutions. We cannot make that assumption in the oriented graph.

## Following an oriented family

With `oriented` or `guarded` we keep the orientation in the file, including during exact grouping. Keep the reads in their original direction if we want that direction to carry information. Merged qualities play no part in building this graph.

For every length $L\ge21$ we draw an edge between bins $x$ and $y$ when

$$
d_H(x,y)=\sum_{j=0}^{L-1}\mathbf{1}[x_j\ne y_j]=1.
$$

We can find the neighbors by hiding one position at a time. The code XORs a fingerprint for each position and base, then XORs the term for the hidden position a second time to remove it. Hits must differ at that position and pass the full one-base comparison. One verified neighbor per masked string suffices to connect the bins. Any substitution can connect them, even between two singletons.

If $x$ joins $y$ and $y$ joins $z$, all three belong to one connected component. The ends of a long chain can differ at many sites. Before choosing one representative we check which differences recur elsewhere.

### The same base in fragments of different lengths

At each variable position $j$ we take 21 bases starting at

$$
s=\min\{\max(0,j-10),L-21\}.
$$

Near either end we slide the window inwards. We keep the smaller of the word and its reverse complement in two-bit order. Now we look for this word **anywhere** in every eligible bin with at least two copies, including bins outside our component. Let $W(w)$ be the set of distinct fragment lengths in which we find word $w$. A thousand copies at the same length contribute one length.

1. For each bin, including singletons, we count its allele as supported at $j$ if $|W(w)\setminus\{L\}|\ge2$. If at least two different bases have support, we split the component by the bases at that site. We group by the complete vector of bases across all such sites.
2. Within each resulting group with at least two repeated bins, we check the positions where those repeated bins disagree. This time only repeated bins can supply an allele and $|W(w)|\ge2$ suffices. Our own length counts. Again we split all members by the vector of bases at the qualifying sites.

Three distinct lengths per word suffice in memory since we exclude at most one. A split in either step protects the entire original component from singleton rescue. Within each final group we keep the bin with the most exact copies. A tie goes to the smaller internal bin ID. We measure each member's distance directly to this representative.

Try the [oriented example](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/tests/derep_oriented.sh) with two 40-base sequences differing at base 19. The first sequence we write has C and the second has A.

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

With the first five reads we keep `@00003`, the first of the three A copies. Adding the 41-base reads gives us `@00001`, `@00003`, `@00006` and `@00008`. Both words now occur in repeated bins of lengths 40 and 41. The second test separates C and A at each length. We have evidence for a recurrent sequence difference. In a repeat, the same word can come from several loci.

### Can we recover an isolated singleton?

From 30 bases onwards a singleton alone in its original component gets one more search. We use four blocks and index up to the first 32 bases of each block in bins with at least two exact copies. At distance three or less at least one full block agrees, so its prefix also agrees.

We check the full distance to each hit. All hits within three substitutions must belong to one unprotected component. A protected hit or a second component cancels the assignment, even if one hit was closer. Visit 4,097 also cancels it. Repeated visits and failed comparisons consume the 4,096 visits across all four blocks.

For example, change positions 1, 11 and 21 of a 40-base poly-A read to C, counting from one. With three copies of the original, the last block finds our anchor. Add two copies of a sequence with the same three changes and two more Cs at 31 and 40. We have two components in range and keep the singleton. A rescued singleton cannot recruit another one. The final distance to the component representative can exceed three because the hit may be another member.

## What the original mates can establish

If we saved `evidence.bin` with `fqdup merge --derep-evidence`, use the matching `merged.fq` unchanged and in order. The evidence file has one support byte per base and a checksum over the ordered headers, sequences, qualities and support. Alternatively, with the original [ID-sorted mates](Derep.md#protecting-rare-changes-with-the-original-reads) we can run

```bash
fqdup derep -i merged.sorted.fq.gz -o checked.fq.gz --damage off \
  --family-model guarded --mate1 R1.sorted.fq.gz --mate2 R2.sorted.fq.gz
```

Use one source of evidence. Supplying either source selects `guarded` if we omit the model. The raw files must be distinct, paired and strictly increasing by ID after removing mate suffixes. Extra raw pairs are fine. Each retained merged read needs its pair. The mates must start at opposite ends of the ungapped insert and overlap. For lengths $L_1,L_2$ we need $L<L_1+L_2$. We compare merged base $j$ with R1 at $j$ and the complement of R2 at $L-1-j$ wherever covered. A merged A, C, G or T absent from both reads fails the raw join. A consensus base introduced during merging can have zero support in saved evidence.

### Where both mates cover the base

For a Phred+33 quality $Q$ from 0 to 93 we use the error probability $e$ and the odds $O$ of the observed call under that base relative to one specified alternative.

$$
e(Q)=\min(0.75,10^{-Q/10}),\qquad O(Q)=\frac{3(1-e(Q))}{e(Q)}.
$$

The factor three comes from distributing the error over three alternatives. For two calls agreeing with the merged base we multiply the odds before rounding down to whole bits.

$$
b=\left\lfloor\log_2\left[O(Q_1)O(Q_2)\right]\right\rfloor.
$$

If either error reaches 0.75 or the pair fails to agree, the paired score is zero. At each position we take the strongest pair among copies in the child bin. Any overlap takes precedence over single coverage at that position, even a disagreement.

Let $N$ be the sum of all bin counts in the proposed family **before** any mate vetoes. We keep that same $N$ throughout. We have three alternative bases, $L$ sites and $N$ copies. One differing site with paired evidence vetoes the whole link if

$$
2^b>3LN.
$$

The implementation accepts $b\ge64$ directly to avoid a 64-bit shift. At $L=60$ and $N=10$ we have 1,800 possibilities. Ten bits fall short and eleven suffice.

In the [guarded control](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/tests/derep_guarded.sh), seven 40-base merged reads form one proposed family. Three are all A. Two start with C, one ends in T and one has an internal G. The threshold is $3\times40\times7=840$. One of the C copies has two Q40 calls, giving 29 bits. We keep that bin even though the other copy has weak support. Both mates confirm the terminal T and we keep it too. The weak G joins the A family. We get `@b`, `@e` and `@g`. Change only the R2 call opposite the T so the mates disagree and we keep just `@b` and `@e`. The merged quality at that site has stayed the same.

### Where only one mate covers each difference

If **every** difference in this link has only single coverage, let $k$ be the child count and $d$ the number of differences against the representative. Add the whole bits across child copies $i$ at each differing site $j$, saturating each site at 127 bits.

$$
S=\sum_{j=1}^{d}\min\left(127,\sum_{i=1}^{k}\lfloor\log_2 O(Q_{ij})\rfloor\right).
$$

One copy with one difference always stays joined on single coverage. Otherwise we assign each positive size $m$ weight $1/[m(m+1)]$, choose $k$ of $N$ copies and $d$ of $L$ positions uniformly, and allow three alternatives at each position. The negative log of that weight gives the cost in bits. We veto when

$$
S>\log_2\left[k(k+1)d(d+1)3^d\binom{N}{k}\binom{L}{d}\right].
$$

For two child copies and one difference at $N=10,L=60$, the cost is about 16.57 bits. Two Q40 calls give $14+14=28$ bits. A single Q40 call at just one site would fall under the exception. If some differences have paired coverage we use the paired test there and skip this joint test entirely.

### Which of two reads do we keep?

After the vetoes we can still reverse a surviving link between two singletons with original family size two, length at least 21, one difference and single coverage in both bins at that site. Write $b_c,b_p$ for the child's and current representative's single scores. We allow a bit for rounding and set

$$
M=b_c-b_p-1,\qquad K=\log_2(6L).
$$

We put each of the four bases into the 21-base window at the disputed offset and search all eligible fragments in both directions. For each word and offset we keep the strongest paired score. On equal positive scores we prefer the smaller left distance, then the smaller right distance in the matched orientation.

If a competing base has a score above $K$, we retain the incumbent. Otherwise we switch to the child if $M>0$, or if its strongest paired witness scores above $K-M$ and differs in **all three** of fragment length, distance to the left end and distance to the right end. This changes which original FASTQ record we write. The two copies still contribute to one family.

## Comparing a singleton with a founder

Suppose we have only the merged FASTQ and cannot rely on the orientation of the fragments. We can compare two models that use the qualities in the merged FASTQ.

```bash
fqdup derep -i paired/merged.fq -o auto.fq.gz --family-model auto --damage off
fqdup derep -i paired/merged.fq -o capture.fq.gz --family-model capture \
  --damage off --capture-evidence support.tsv
```

A founder is an exact bin with at least two copies. We compare a singleton $x$ with each founder $y$ one or two substitutions away, testing both directions unless we give `--no-revcomp`. For a reversed child we read the quality at $L-1-j$. Use the same capped error probability as for mates. Relative to a template identical to $x$, the likelihood for $y$ is

$$
t_j=\frac{e_j}{3(1-e_j)},\qquad R_y=\prod_{j:x_j\ne y_j}t_j.
$$

Only mismatches remain because matching calls cancel. One Q10 mismatch contributes about 0.037 and a Q30 mismatch about 0.000334.

Now change the template at one site, averaging over its three alternatives. At a match all three alternatives require an error. At a mismatch one explains the observed base exactly and two require errors. Relative to the unchanged founder we get

$$
a_j=\begin{cases}
t_j & x_j=y_j,\\
(3-e_j)/(3e_j) & x_j\ne y_j.
\end{cases}
$$

Average over single sites and then distinct pairs. We use the larger relative likelihood.

$$
V=\max\left(\frac{\sum_j a_j}{L},
\frac{2\sum_{i<j}a_i a_j}{L(L-1)}\right).
$$

We can accumulate the pair sum by multiplying each new term by the running sum of earlier terms. As soon as the single-site sum reaches $L$, attachment fails. Even before searching, if the lowest quality in the read gives a mismatch term at least $L$, no position can pass.

Exactly one placement must pass [composition](#why-composition-matters), contain no transitions and have $V<1$. We rank **all** placements within one or two changes by $R_y$, including those failing these tests. The qualifying placement must rank first and satisfy

$$
R_{\rm best}(1-V)>R_{\rm second}.
$$

An absent runner-up scores zero. Equal best scores fail. With $V=0.8$ we need more than a fivefold lead. As a final check, any G↔T or C↔A link needs another surviving child of that founder free of both types of change, with no mismatch position in common.

Return to our [30-base pair](#why-the-search-finds-a-candidate). Give the two changed sites Q10 and the remaining 28 sites Q30. We get $R_y=(1/27)^2$, a single-site mean of 0.645 and a pair mean of 0.215. Both G→C changes are allowed. With just this repeated founder and this singleton, composition passes and `auto` groups them. Two Q30 differences would each contribute about 999.67 to the single-site sum. The singleton would stay separate.

## Why composition matters

How many different sequences can we make with the same numbers $n_b$ of each base? The log of this number is $H$. A neighborhood of radius $d$ contains $B_d$ sequences.

$$
H=\ln\frac{L!}{\prod_b n_b!},\qquad B_d=\sum_{r=0}^{d}\binom{L}{r}3^r.
$$

With $n_L$ eligible exact bins at length $L$ and $u$ equal to one or two allowed orientations, the number of comparisons across the run is

$$
T=u\sum_{L\ge30}\binom{n_L}{2}.
$$

Three groups of length 40 and two of length 50 give four pairs, or eight comparisons in both orientations. We include eligible bins even when their qualities preclude attachment. For each string we require $T B_d\exp(-H)\le0.01$, or equivalently

$$
\min(H_x,H_y)\ge\ln(T B_d/0.01).
$$

In our two-bin example $T=2$, $B_2=4006$ and the cutoff is about 13.59. Both log counts exceed 35. A homopolymer gives zero. This bound assumes we can permute bases freely. Repeated genomic sequence can violate that assumption.

## Capture and recurrent variants

In `capture` we make two additional checks after the founder competition. For each founder copy $i$ we use its worst error probability $e_i^\star$ over the whole read. We round each contribution down in units of $2^{-24}$ and sum

$$
D=2^{-24}\sum_i\left\lfloor 2^{24}\left(1-\frac{e_i^\star}{3(1-e_i^\star)}\right)\right\rfloor.
$$

Any mismatch with $a_j-1\ge D$ blocks the link. In the [capture controls](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/tests/derep_families.sh) a Q10 difference gives $a_j-1=8.667$ approximately. Eight Q40 copies provide about 7.9997 units and the singleton survives. Nine provide about 8.9997 and it joins. Give just one base of that ninth copy Q0 and its contribution falls to zero. We keep the singleton again.

We also look for the same alternate at the same founder coordinate in another bin one or two changes from this founder. Two proposed children sharing that change protect each other. Even a high-quality sequence assigned elsewhere can supply the second observation. We check this before requiring a witness for G↔T or C↔A.

### Which variants reach the capture evidence table

`--capture-evidence` leaves the assignments unchanged. We connect eligible bins of the same length from 30 bases by **one** substitution, carrying their relative orientations. We skip isolated bins and components with inconsistent orientations. A site needs two different bases in surviving representatives. An isolated pair two substitutions apart can enter family resolution yet leave no row. Treat it as unassessed.

The first surviving anchor defines the coordinate system. `anchor_row` and `position` are one-based. Reverse complement a minus-strand witness before looking up its base. `groups` counts bins in the component. `depth` and the allele counts use the original retained reads, including absorbed copies.

To read the two log scores, let $n_{aQ}$ count observations of base $a$ at quality $Q$ at this site. Divide out the common probability of calls under a specified wrong template. With fraction $p$ of templates carrying $a$, the remaining factor is

$$
F_a(p)=\prod_Q[1+p(O(Q)-1)]^{n_{aQ}}.
$$

For one template we average over four bases. For two bases we average the two directions of the mixture at each of 16 generations $g$, with $p_g=2^{-g}$.

$$
U=\frac14\sum_a F_a(1),\qquad
A_{abg}=\frac{F_a(p_g)F_b(1-p_g)+F_b(p_g)F_a(1-p_g)}{2}.
$$

For the reported pair the generations have equal weight. For an inherited PCR error we average over six possible base pairs and weight each generation by its number of branches.

$$
V_{ab}=\frac1{16}\sum_{g=1}^{16}A_{abg},\qquad
B=\frac16\sum_{a<b}\sum_{g=1}^{16}\frac{2^{g-1}}{2^{16}-1}A_{abg}.
$$

The report fixes $\phi=5.3\times10^{-7}$ substitutions per base per doubling. With the odds of a branch error $w$, the comparison including inherited errors uses $I$.

$$
w=(2^{16}-1)\frac{\phi}{1-\phi},\qquad I=\frac{U+wB}{1+w}.
$$

`log_bf_quality` is $\ln(V_{ab}/U)$ and `log_bf_pcr` is $\ln(V_{ab}/I)$. Each support flag requires its own score to exceed $\ln(6L)$ strictly. There are six unordered pairs of different bases at each of the $L$ sites. We can find rows passing both tests but lacking two copies of each allele with

```bash
awk -F '\t' 'NR==1 || (!$16 && $17 && $18)' support.tsv
```

A single observation of each allele can pass both comparisons. Even when `two_copies` is true, the copies may share an amplification history. Before interpreting the site as a polymorphism we would check the original fragments, their placement and evidence from independent molecules.

[Choose a model](Derep.md#other-family-models) · [Oriented graph](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/derep_detail/oriented.hpp) · [Mate scores](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/derep_detail/mate_evidence.hpp) · [Mate decisions](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/derep_detail/mate_guard.hpp) · [Founder comparisons](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/derep_detail/quality_families.hpp) · [Capture report](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/derep_detail/capture_evidence.hpp)
