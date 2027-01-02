# How fqdup merges paired reads

We have sequenced a library with two reads of 75 bases per fragment. At position 60 of one fragment we see A in R1 and, after reverse-complementing R2, G in the other mate. Do we have two observations of the same position? Before we compare qualities we need to work out where R2 starts.

Let's keep the decisions and the original mate support so we can go back to this pair.

```bash
fqdup merge -1 library_R1.fastq.gz -2 library_R2.fastq.gz \
    -o library --debug --derep-evidence
head -n 1 library/outcomes.jsonl
head -n 4 library/merged.fq
```

There is one decision per input pair. Check the headers before comparing the two files. The first merged read can come from much further down the input. The log gives us the outcome. We will work out the evidence for a placement from the reads.

[Placement](#place-the-mates-before-quality-trimming) · [Short overlaps](#test-short-overlaps-against-competing-placements) · [Consensus](#call-bases-in-a-merged-fragment) · [Trimming](#trim-mates-that-remain-separate) · [Command and files](Merge.md)

## Place the mates before quality trimming

Suppose we place the start of reverse-complemented R2 at base 46. We reverse its qualities along with the sequence.

```text
Fragment       1–45       46–75       76–120
R1             =========|=======|
RC(R2)                  |=======|=========
                          30 bp
```

With mate lengths $n_1,n_2$ in bases and an end overlap of $w$ bases, the fragment length is

$$
L=n_1+n_2-w=75+75-30=120.
$$

Our A is at R1 cycle 60. We should look at cycle $120+1-60=61$ of the original R2 for its partner. If the fragment were 140 bases long, the same calculation would give cycle 81. R2 would never have reached the A.

For the calculations below we number bases from zero and use half-open intervals. At fragment index $i$ we compare R1 index $i$ with the complement of R2 index $j=L-1-i$ whenever both indices exist. Let $s$ be the offset of reverse-complemented R2 relative to R1. The insert length and width of the physical overlap are

$$
L=\max(0,s+n_2),\qquad
w=\max\{0,\min(n_1,L)-\max(0,s)\}.
$$

With a 50-base insert and two 75-base reads, $s=-25$ and $w=50$. Each mate has another 25 bases after the insert. Including these tails in the calculation $n_1+n_2-w$ would give 100 bases for a molecule of 50.

### Where does the adapter start?

The [adapter detector](Merge.md#choose-adapters) inspects up to the first 2,048 pairs. Starting at zero-based offset 11 it looks for a unique occurrence of `AGATCGGAAGAG` in the rest of R1. At that offset we need 12 bases in R2 to cast a vote.

| Mate | Adapter as sequenced | First 12 bases |
|---|---|---|
| R1 | `AGATCGGAAGAGCACACGTCTGAACTCCAG` | `AGATCGGAAGAG` |
| Standard R2 | `AGATCGGAAGAGCGTCGTGTAGGGAAAGAG` | `AGATCGGAAGAG` |
| Shortened R2 | `GGAAGAGCGTCGTGTAGGGAAAGAGTGTA` | `GGAAGAGCGTCG` |

The shortened start occurs inside the standard sequence. That is why we look at the offset identified by R1. If only one R2 start receives votes we use it. If neither does, fqdup reports the absence of matches and uses standard R2. Evidence for both stops detection even if one has many more votes. A known `--adapter2` sequence of at least 12 A, C, G or T bases bypasses this choice. R1 stays fixed.

We now check each pair. The [exact read-through test](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/native/emit.inc) looks for a single occurrence of each adapter's first 12 bases in the **whole** respective mate. The offsets must agree at $L\ge11$. All $L$ insert bases must be called and agree after reversing and complementing the second insert. This gives us the entire fragment directly. A pair that needs more work goes to the aligner.

### Score the placement

The [ungapped aligner](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/native/alignment.cpp) compares R1 with reverse-complemented R2, allowing for the R2 adapter to the left of R1 and the R1 adapter to the right of the oriented R2. The call allows a shift of two bases at the 5′ boundary. Quality trimming comes later. Removing a poor tail now could remove our only overlap.

Count $t$ aligned columns, including adapter comparisons, $u$ columns with an ambiguous call and $d$ disagreements between called letters. Write $c=t-u$. A match contributes one, a mismatch costs one and an ambiguous column contributes zero. The score and ordinary acceptance conditions are

$$
S=t-u-2d=c-2d,\qquad
S>0,\quad c\ge11,\quad d\le\lfloor0.08c\rfloor.
$$

We rank placements by score, then by greater $t$, then by smaller $u$. A remaining tie keeps the earlier placement. We test the winner. The 11 columns refer to the alignment. With adapter read-through, $c$ can exceed the physical overlap $w$.

For our 30 shared bases, with all calls present and two disagreements, $S=26$ and $\lfloor0.08\times30\rfloor=2$. At 12 called bases we can have no disagreements. At 13 we can have one. At 30 bases a third disagreement would fail the ordinary test.

### Reconsider a rejected pair

Keep that third difference for a moment. A positive-scoring winner rejected on mismatches can be saved for another attempt if $c\ge11$ and $w\ge16$. For $w$ from 16 through 50 it needs $d\le\lfloor0.12c\rfloor$. Our three differences in 30 columns now qualify, whatever their qualities. For $w>50$ let $f$ count called mismatches where at least one measured read quality is below Q20. An adapter letter has no measured quality. The requirement becomes

$$
d-f\le\lfloor0.08c\rfloor.
$$

The [second attempt](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/native/tail.inc) uses the same placement if the pair still has two separate mates after the other recovery checks. A high score can still leave the length in doubt.

* Consider an imperfect overlap of at least 11 bases with $L>\max(n_1,n_2)$. A different exact end overlap of at least 32 called bases can veto it. The rival must also extend beyond the longer read and have at least 12 columns at Q20 or better in both mates, covering at least three letters.
* For an insert longer than either mate, a disagreement tied at Q20 or above triggers another placement check. If that check fails, a matching family can confirm the length. The helper considers at most 32 candidate pairs. In the first 32 bases of each mate it allows up to four differences, each with a quality below Q20 on at least one side. It needs a qualifying exact donor overlap confirmed by the second placement check and no qualifying donor at a different length.

### Check a disputed long insert

Suppose we propose a length $L$ and the two mates disagree at a position where both have Q30. We can check the length by running [the native merger on that pair alone](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/native/expert.cpp). If it leaves the mates separate or gives a different length, the check fails. Even if it returns $L$, the base it chose at the disagreement matters.

The [router](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/merge_r8qkeep/repair.cpp#L91) uses the reported qualities here. Both training folds have zero observations. For mate $i$ we take $e_i=10^{-Q_i/10}$, clipped to $[10^{-10},1]$. Assume independent errors and equal probabilities for the three possible substitutions. The mates can disagree if exactly one is wrong or if both are wrong and choose different letters. Hence

$$
\begin{aligned}
D &= e_1(1-e_2)+(1-e_1)e_2+\tfrac23 e_1e_2\\
  &= e_1+e_2-\tfrac43 e_1e_2.
\end{aligned}
$$

Of those disagreements, the ones where mate 1 is wrong have probability mass $e_1(1-e_2)+2e_1e_2/3$. Dividing by $D$ gives the [conditional risk](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/merge_r8qkeep/repair_headers/pair_mixture_xc.hpp#L45) for each possible choice.

$$
r_1=\frac{e_1(1-e_2/3)}{D},\qquad
r_2=\frac{e_2(1-e_1/3)}{D}.
$$

With two Q30 calls each risk is about 0.5002. Both mates can be wrong, so the risks can sum to more than one. If the second mate has Q20 instead, choosing the Q30 call gives a risk of about 0.091.

The router examines disagreements at positions shared by all admissible alignments. It ignores agreements and input `N` calls. A consensus `N` at a called disagreement gets risk 1. If the correspondence is valid, the router rejects the merge when the largest risk of a chosen call is **at least 0.49**. This cutoff is a decision rule. The `0.316` passed to the function controls a shortcut for certifying clean records.

There is one distinction worth keeping in mind when reading [the caller](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/native/tail.inc#L131). If the geometry check cannot confirm the correspondence, the router abstains. An abstention leaves the same-length native merge in place. Only an explicit rejection sends that pair back for family support after the length has been confirmed.

### Recover a boundary when the alignment fails

We can clip an adapter even when we cannot call the fragment. Follow the [fallback code](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/native/tail.inc) with the original mates in sequencing orientation.

1. Look for exact 12-base adapter pieces at adapter offsets 0 and 12 where available. Subtract the piece offset from the hit position. All hits for a mate must imply a single start. Matching starts in the two mates cap both lengths.
2. A unique full adapter can shorten one mate. The helper also searches for a unique full-length hit with at most two differences. Dividing the adapter into thirds gives at least one exact piece at such a hit. To transfer that boundary to the other mate we need at least 12 insert bases, the first six adapter bases there and exact complementarity between the 12 R1 bases before the boundary and the first 12 R2 bases.
3. For two remaining mates of 24–512 bases, with a call below Q20 in either and no placement veto, try R1 words of length 12 at offsets $0,12,24,\ldots$. Each word must contain at least three distinct called letters and no `N`. A hit at position $j$ of oriented R2 for a word at $i$ in R1 implies $L=n'_2+i-j$, where $n'_2$ is the current R2 length. Exactly one length must have at least two hits. Of $h$ called columns with both qualities at least Q30, require $h\ge24$ and $50d_{30}\le h$, where $d_{30}$ counts their mismatches. At this placement a Q30 or better call can replace a conflicting call of Q10 or less in a separate mate.

For a proposed join with both raw reads at most 512 bases, the adapter search also uses three eight-base pieces at offsets 0, 8 and 16 of each adapter. Both adapters need 24 bases. We need a unique $L\ge11$ supported by both mates and at least three hits in total. In the absence of such a hit, the 12-base read words can support a longer insert if both reads are intact, the insert exceeds both read lengths and at least 36 bases overlap. Conflicting qualifying adapter lengths stop this search.

At a proposed length the retained prefixes must cover the insert without a gap or an uncalled base. Sum the uncertainty over the remaining disagreements after local corrections.

$$
U=\sum_{i:\,a_i\ne b_i}\frac{1}{1+10^{|Q_{1i}-Q_{2i}|/10}},
\qquad U\le0.10.
$$

A tie contributes 0.5. A difference of ten quality points contributes $1/11$, so one such disagreement fits and two exceed the budget. This is a separate rescue rule. It does not apply to every ordinary merge.

At disagreements where both qualities reach Q10, the [corroboration check](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/native/guard.inc) searches up to 32 prefix donors among the preceding 8,192 pairs. For a long insert we need a centred 25-base word matching the proposed call at Q30 throughout in either orientation. A site too close to the end fails. For read-through we can proceed without that witness, but if the proposed word lacks support and the alternative word has it, we stop.

Two further routes use related reads.

* At a tiled adapter boundary covered by both mates, at least two prefix donors with that span must supply the same R1 insert. Each template letter must occur in at least one oriented query mate. At a disagreement at least two donor pairs must reach Q30 on both sides.
* For [long inserts](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/native/long.inc), the query mates must be intact. At least two witnesses with matching read lengths must give the same confirmed insert length. The first 32 bases on each side allow at most two differences, each involving a call below Q20. The witness overlap must be exact over at least 11 bases with at least eight paired Q20 calls covering three letters. At a query disagreement two agreeing paired Q30 votes must select one of the query calls. Conflicting endorsements veto the join. At least six agreeing query columns must also have paired Q20 calls and two votes. The assembled sequence must contain only called bases.

### Clip the tails of mates we still cannot join

A common boundary can come from agreement between the adapter pieces and read words, or from the first six bases of both adapters at a supported read placement of at least 11 bases. We can also check a unique full adapter with at most two differences against the other mate at the same offset. We compare up to 24 adapter positions there. With at least 12 positions we need half or more matching, including three in each half. Alternatively, for $L\ge20$ we need 16 paired Q20 agreements in the insert, six per half, at least three different matching letters and at most one paired Q20 disagreement among called bases.

This last cross-check can also recover a complete join. Each disagreement must have a better quality of at least Q30, a lower quality below Q20 and a difference of at least 15. Every position needs called bases.

The [physical end check](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/native/boundary.hpp) looks for shorter boundaries in still separate mates. For shorter raw mate length $m$ from 34 through 512, it considers $32\le L\le m-2$ below the longer retained length. Candidates come from six-base tiles in the first 24 adapter bases or from leaving two to five bases on the shorter raw mate. Among the first 24 available adapter positions per side it counts matches and differences at Q20 or better. More than two such differences rules out a cut.

* The stricter test requires exact tails where fewer than six bases are available. It needs one exact ten-base start with at least seven Q20 matches in the window, or at least three Q20 matches per side and eight overall, or at least four exact short-tail bases and three Q20 matches overall. Across the insert we need 24 paired Q20 matches, six and three distinct letters in each outer third, and no paired Q25 conflict.
* The other test accepts the ten-base signal, three Q20 matches overall or two exact short-tail bases. It needs 48 paired Q20 matches and two thirds with at least eight matches and three letters each. Allow at most one paired Q25 conflict and require at least 50 matches per conflict. Another span from 24 through $n_1+n_2-24$ with at least 24 paired Q20 matches, at most two paired Q25 conflicts and at least 40 matches per conflict vetoes it.

Use a unique strict boundary first, otherwise a unique boundary from the second test. This can shorten both reads while leaving them separate.

After mate corrections, [one final exact check](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/native/postvote-merge.inc) can join two current reads of 24–512 bases if no pending mate site remains. Exactly one called end overlap among widths of at least 11 must match, and it must span at least 24 bases. We need 24 raw paired Q25 matches, five in each outer third and three letters overall. A rival width of at least 11 with 11 paired Q20 matches and no conflict, or 24 such matches and one conflict, blocks the join.

## Test short overlaps against competing placements

Go back to the 75-base reads. At 140 bases the insert gives us just ten shared positions. We have an exact match. Would we still join the reads if a 134-base fragment explained them almost as well?

### What probability are we estimating?

For an end overlap without read-through, set $n=\min(n_1,n_2)$. Let $H_0$ mean no shared position and $H_k$ mean exactly $k$ shared positions, $1\le k\le n$. Let $D$ be the observed letters conditional on read lengths, qualities and missing calls. With prior weights $h_k$ and likelihoods $\mathcal L_k=P(D\mid H_k)$,

$$
P(H_k\mid D)=\frac{h_k\mathcal L_k}{\sum_{j=0}^{n}h_j\mathcal L_j}.
$$

With a known length distribution we could assign each positive width the mass at $n_1+n_2-k$ and pool lengths at least $n_1+n_2$ under $H_0$. Here we condition on fragments at least as long as the longer read. fqdup uses fixed weights for this test.

### How much does one matching base tell us?

In Phred+33 FASTQ we subtract 33 from the character code to obtain $Q\in\{0,\ldots,93\}$. In the [short-overlap calculation](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/trim/short_join.hpp) the error probability is

$$
e(Q)=\min(0.75,10^{-Q/10}).
$$

For a true letter $b$ and reported letter $u$, let $E_j(u\mid b)$ be $1-e_j$ for a correct call and $e_j/3$ for a specified substitution in mate $j$. At the cap all four letters have probability $1/4$. For base frequencies $f_b$ summing to one and independent calls given $b$, the shared and single-letter likelihoods are

$$
J(u,v)=\sum_b f_b E_1(u\mid b)E_2(v\mid b),\qquad
m_j(u)=\sum_b f_b E_j(u\mid b).
$$

Independent positions give $m_1(u)m_2(v)$, so the likelihood ratio is $J(u,v)/[m_1(u)m_2(v)]$. With $f_b=1/4$ for A, C, G and T, all four ordered matches are equally likely and so are all twelve ordered mismatches. We can work with agreement alone. At column $i$, set $x=e(Q_{1i})$ and $y=e(Q_{2i})$. We agree if both calls are correct or if both are wrong and choose the same alternative.

$$
p_i=(1-x)(1-y)+xy/3.
$$

Unrelated calls agree with probability $1/4$. We obtain

$$
r_i(k)=
\begin{cases}
4p_i & \text{called match},\\
4(1-p_i)/3 & \text{called mismatch},\\
1 & \text{either call missing}.
\end{cases}
$$

At Q30 on both sides we get 3.9920 for a match and about 0.002665 for a disagreement. A single disagreement outweighs four agreements. An `N` adds no evidence and prevents an exact match.

At width $k$ compare the last $k$ letters of R1 with the first $k$ letters of oriented R2. Singly covered positions cancel from the ratio. Treating positions as independent gives

$$
B_k=\frac{\mathcal L_k}{\mathcal L_0}
=\prod_{i=1}^{k}r_i(k)
=\exp\left(\sum_{i=1}^{k}\log r_i(k)\right).
$$

### Why the 10-base test uses 999

The model divides the prior equally between no overlap and some overlap. It divides the second half equally among the $n$ possible widths.

$$
h_0=\frac12,\qquad h_k=\frac{1}{2n}\quad(1\le k\le n).
$$

Divide through by $\mathcal L_0$ and multiply by $2n$. No overlap now has weight $n$. Let $S$ sum the weights of the other positive widths.

$$
S=\sum_{\substack{1\le k\le n\\k\ne10}}B_k,\qquad
P(H_{10}\mid D)=\frac{B_{10}}{B_{10}+n+S}.
$$

The required probability of 0.999 gives odds of $0.999/0.001=999$ to one.

$$
B_{10}\ge999(n+S).
$$

This threshold describes the model. To measure errors in a library with known fragments, count misplaced overlaps and joins of nonoverlapping mates among accepted ten-base joins and divide by all accepted ten-base joins. Repeats, composition, correlated errors and the actual length distribution can all affect that fraction.

### A perfect match that fails

All calls shown are Q30. The brackets mark our exact match.

```text
R1 ends     TCGTAA[ACGTAAACGT]
RC(R2) starts     [ACGTAAACGT]AAACGA
```

Ten agreements give $B_{10}\approx1\,027\,806$. Against no overlap alone we need only $999\times75=74\,925$. Now move R2 six bases to the left.

```text
R1        TCGTAAACGTAAACGT
           ||||||||||||||
RC(R2)    ACGTAAACGTAAACGA
```

Two differences in 16 bases exceed the ordinary allowance of one. This placement still counts in the denominator.

$$
B_{16}\approx3.992^{14}\times0.002665^2\approx1\,854,\qquad
\frac{B_{10}}{75+S}\le\frac{B_{10}}{75+B_{16}}\approx533.
$$

We can stop here. Even this upper bound falls short of 999. We cannot use those ten matches to assign a length of 140 bases to this pair.

### How repeats can veto a join

The direct route takes mates of 34–512 bases each. The terminal ten bases must agree exactly, occur only once in their respective reads and have no period from one through five. A longer exact overlap rules out the proposal. We add seven bases on each side to make a 24-base junction word. All must be called and the word must differ from its reverse complement.

The [context check](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/trim/junction.inc) compares the terminal 17 bases of other available mate ends in the corresponding orientation. The same ten bases with a conflicting seven-base flank veto the join. Identical flanks add no votes.

### What a spanning read adds at 3–9 bases

If we cannot propose the direct join, we can look for a read crossing the junction. The [lookup](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/trim/crossing.inc) uses the final 24 called bases of R1, in either orientation. A reverse-complement palindrome or a repeated 12-base word in either orientation disqualifies this anchor. Supporting reads are 40–512 bases long. The anchor must be at least Q20 throughout. More than eight qualifying hits for a key disable the lookup. We exclude the query identifier when testing support. A different identifier can still belong to a PCR copy.

**Follow the extension.** With both mates 35–512 bases long, we can propose an exact width from four through nine with $B_w\ge99$. The last 16 positions of both mates must reach Q10 and those of R2 must be called. We need at least 16 consecutive called Q20 bases beyond the anchor in the oriented supporting read. A conflict with Q20 R1 in the clear sequence back through the anchor vetoes this route. The extension and R2 must identify a single width among zero through nine, consistent across usable hits. The selected width must itself pass the exact and factor tests. A rival $k\ge10$ with $B_k\ge999n$ vetoes the join.

Why start at four? The best possible evidence per position is four.

$$
B_w\le4^w,\qquad 4^3=64<99.
$$

The factor 99 compares this placement with unrelated bases. It gives no posterior probability across all placements.

**Match the two flanks.** The separate flank proposal needs mates of 40–512 bases and an exact candidate from three through nine. The trimmer can also try this test if an extension lookup fails to resolve a width. We compare 20 bases on each side and the overlap itself. The span is $20+w+20$, or 43 distinct bases for a three-base overlap. Every compared base in the supporting read must reach Q10, with Q20 still required across the anchor. Among widths one through ten the matches must identify a single width from three through nine. A longer exact overlap or a rival $k\ge11$ with $B_k\ge999n$ vetoes it. There is no factor-of-99 minimum here.

In both rival checks $999n$ compares a **single** width with no overlap. The direct ten-base test includes all competitors together.

### Which bases reach the output?

Both mates must keep their original starts and the lengths used for the proposal must still match the original records before interval selection. If the selected prefixes contain $a$ and $b$ bases, we need

$$
a+b\ge n_1+n_2-w.
$$

For the ten-base join the reconstructed junction must still contain the original 24-base word. Spanning joins require both full reads and no repeated called 12-base word in either orientation anywhere in the reconstructed fragment. Every doubly retained position must have identical called letters. The supporting read supplies the placement. All output letters and qualities come from the mates.


## Call bases in a merged fragment

Go back to position 60 of our 120-base fragment. R1 gives A at Q32. R2 gives C at Q20, hence G at Q20 after complementation. The ordinary overlap gives A with initial quality $|32-20|=12$. We have lost 20 quality points by looking at the second mate. A disagreement with a good call matters.

Here is how to read the **initial** qualities in [the alignment code](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/native/alignment.cpp) and [the output paths](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/native/tail.inc).

* With one covering mate, copy its base and quality. In an ordinary overlap a called letter wins over `N` with its own quality. Two missing calls give `N` at Q0.
* For ordinary agreeing calls keep $\max(Q_1,Q_2)$. The direct exact adapter test instead uses $\min(60,Q_1+Q_2)$. The tiled and witnessed rescues use that sum for unchanged agreements and the maximum if a mate was corrected. The exact join after mate correction and the late short joins use the maximum.
* For ordinary unequal called letters take the higher quality letter and report $|Q_1-Q_2|$. At equal quality the aligner initially puts `N` at Q0. The fallback writer recognises the tied called letters and puts back R1 at Q1 for subsequent checks. A rescue using a donor template can choose the less confident mate. Its quality is $\max(0,Q_{\mathrm{chosen}}-Q_{\mathrm{other}})$.

The subtraction is an approximation. To see the distinction, take four possible true letters $b$ with equal prior weights. Under the independent call model we would calculate

$$
P(b\mid u,v)=\frac{E_1(u\mid b)E_2(v\mid b)}
{\sum_{a\in\{A,C,G,T\}}E_1(u\mid a)E_2(v\mid a)},\qquad
Q^*(b)=-10\log_{10}[1-P(b\mid u,v)].
$$

This lets us compare the shortcut with a model that also allows both calls to be wrong. Neither calculation recognises a lesion copied into both observations.

### When other copies can change a base

The pair remains one FASTQ record throughout correction. Let's distinguish three comparisons before we get to the final vote.

1. For a disagreement at least eight columns inside both ends of an overlap and an initial quality at most Q10, a [local comparison](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/native/tail.inc) checks eight called flanking bases on each side in each mate. At least three matching donor pairs must agree on the other letter with both calls at least Q30. A qualifying contrary pair vetoes the change.
2. In [groups with the same insert length and two 20-base prefixes](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/native/helpers/consumer.cpp), the helper looks for at least three reads with two merged sequences, one occurring only once. It proposes changes in the singleton only where an original mate supports the other sequence. A separate lookup can withhold a change when a different identifier supports the original letter in both mates at Q20 or better. The [writer](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/native/helpers/apply.cpp) takes the minimum of Q20 and the original qualities supporting each replacement.
3. The [paired 12-base prefix pass](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/native/helpers/hot.cpp) groups at least three records of equal insert length of at least 24 bases. At each position a pair votes once if its raw mates agree on a called letter or just one mate covers it with a call. A disagreement abstains. Keep an existing call supported by both mates. To change another call we need at least two **other** votes for the same letter and no other votes against. If only one mate covers and supports the old call, require support on both read sides across voters or a higher supporting quality than the query. The revised quality is the smaller of the old quality and the best supporting quality.

These groups are ways of finding evidence. Two molecules can share their starts and lengths. We still have one record per joined pair. The [worked control](Consensus.md) shows where we can lose a genuine difference before we choose family representatives.

### Which sequences enter the final vote?

The [final copy comparison](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/guard.cpp) works separately at each integer length $2\le L\le255$. With $P$ input pairs define

$$
\tau_L=\frac{10^{-5}}{(\max(2,P)-1)(1+3L)}.
$$

There are $3L$ single substitutions and one unchanged sequence. We index a length only if $4^{-L}\le\tau_L$. The helper skips buckets with fewer than three indexed records or an estimated index arena above 60 GiB. The arena estimate for $N$ rows is $N$ times the size of one index entry plus three arrays of $2^{\lfloor\log_2N\rfloor}$ unsigned 32-bit indices.

We split each sequence after $\lfloor L/2\rfloor$ bases and index the two halves. Sequences one substitution apart must share a half. We start with a singleton key and compare the actual letters. We need one distinct alternative sequence differing at exactly one site. Two different alternatives stop the vote. Late short joins can enter the index and affect these comparisons but cannot be edited or supply a raw pair vote. With just one usable donor its key must also be a singleton and neither sequence may have another neighbour within one substitution.

Both sequences must pass two further screens.

**Composition.** Count A, C, G and T, rejecting other letters. Move one count from the smallest nonempty class to the largest after sorting, leaving an already constant sequence unchanged. Call the resulting counts $c_b$. This concentrates the counts as much as one substitution allows. We require

$$
\sum_{b:c_b>0} c_b\log(c_b/L)\le\log\tau_L.
$$

This is the log probability of a particular ordered sequence under its fitted independent frequencies. It is a screen for chance similarity, with no inference about the ancestry of a surviving pair.

**Periodicity.** For the original counts $n_b$, set $f_b=(n_b+1/2)/(L+2)$. At each shift $h=1,\ldots,L-1$, compare letter $s_i$ with $s_{i-h}$ for $i=h,\ldots,L-1$. Start with $m=d=0$ at each shift. Before counting this comparison, assign

$$
p_i(h)=
\begin{cases}
(m+1/2)/(m+d+1) & s_i=s_{i-h},\\
(d+1/2)/[3(m+d+1)] & s_i\ne s_{i-h}.
\end{cases}
$$

Then increment $m$ for a match or $d$ for a difference. A single shift satisfying

$$
\sum_{i=h}^{L-1}\log\frac{p_i(h)}{f_{s_i}}\ge\log[1000(L-1)]
$$

vetoes the edit. The factor $L-1$ counts the shifts tried. The 1,000 is a fixed margin.

### Check the length without relying on the disputed base

The final vote returns to the **raw** reads of each pair. Write $M=\max(n_1,n_2)$ for that pair. The guard has two ways to establish the placement.

**Both reads extend into adapter.** For $L<\min(n_1,n_2)$ take up to 12 letters beyond the insert in each mate $j$. For an adapter start $a$ calculate

$$
T_j(a)=\sum_{i=0}^{\min(12,n_j-L)-1}
\log[4E_j(u_{L+i}\mid a_i)].
$$

An `N` contributes zero to this log score because the helper uses likelihood $1/4$. Use the standard R1 start and the better of the standard and shortened R2 starts. This particular check uses the two built-in R2 words even if we supplied `--adapter2` for alignment. Require

$$
T_1>0,\qquad T_2>0,\qquad T_1+T_2\ge\log(2\times10^6 M).
$$

An insert shorter than just one mate fails the two-sided test and cannot use the next route either.

**Neither read extends into adapter.** Require $M\le L<n_1+n_2$ with both mates covering the disputed position. The query must show the two candidate letters at equal quality. It needs a valid molecule label. Each donor must agree on the proposed letter in both mates, pass the label check below and support the placement. In this route an unusable donor vetoes the edit.

With $w=n_1+n_2-L$, recompute the likelihood ratio at the proposed width omitting the disputed column. Score every other end overlap in full. For each pair require

$$
B_w^{(-i)}\ge 2\times10^6 M
\left(1+\sum_{\substack{1\le k\le\min(n_1,n_2)\\k\ne w}} B_k\right).
$$

The 1 is the unrelated baseline. We can reject immediately if $4^{w-1}<2\times10^6M$. At $M=75$ even 13 perfect remaining columns cannot reach 150 million. We need at least 15 shared positions including the one left out.

For a query and one donor with the same label, let $Q_0,Q_i$ be their assignment qualities and $\delta_i=\min(1,10^{-Q_0/10}+10^{-Q_i/10})$. Let $\ell_j(b)$ be the two-mate likelihood defined below. For the proposed letter $d$ require, **separately for every donor**,

$$
\delta_i<0.01,\qquad
(1-\delta_i)\ell_0(d)\ell_i(d)\ge
0.99\sum_{b\in\{A,C,G,T\}}\ell_0(b)\ell_i(b).
$$

This resolves a disagreement between mates. It will not make a row in the table for changes opposed by both mates.

### How much can one copy change the decision?

Write $s$ for the current letter, $d$ for its proposed replacement and $u_i,v_i$ for the two oriented observations of pair $i$. Use the qualities at this site, giving an uncalled observation likelihood $1/4$. The query is pair zero. We can include up to 128 eligible donors. If another would overflow the buffer the proposal is abandoned.

$$
\ell_i(b)=E_{i1}(u_i\mid b)E_{i2}(v_i\mid b),\qquad
(x_i,y_i)=\frac{(\ell_i(s),\ell_i(d))}
{\max(\ell_i(s),\ell_i(d))}.
$$

Thus $\max(x_i,y_i)=1$. Set $\epsilon=10^{-20/10}=0.01$, $q=\epsilon/3=1/300$ and $a=1-q$. We distribute the Q20 policy weight over the three possible substitutions. This choice supplies no estimate of the PCR mutation rate.

$$
K=\prod_i(a x_i+q y_i),\qquad
D=\prod_i(a y_i+q x_i).
$$

One pair can change $D/K$ by at most $a/q=299$ in either direction. The score passes when

$$
D\ge\frac{1-\epsilon}{\epsilon}(K+q^2)=99(K+q^2).
$$

Two observations supporting only the old letter force $D\le q^2$. No additional votes can raise that to $99q^2$. For one such query and two ideal donors supporting only the new letter we have $K=aq^2$ and $D=qa^2$. Hence

$$
\frac{D}{K+q^2}=\frac{(1-q)^2}{q(2-q)}\approx149.25.
$$

We pass the score. The factor 149.25 describes the vote under this rule. It gives us no measured probability of correcting the right base. Now we need to see what the query mates actually said.

### When both mates support the original base

Suppose both mates read A and the two donors read G. We could have sequenced a private A in one molecule. We could equally have started with G and introduced A in a descendant before sequencing. Given the same three descendant sequences and qualities, these histories give us the same distribution of mate calls.

Let $p$ be the probability that A is genuine given the data, $C_L$ the cost of losing it and $C_E$ the cost of retaining a copying error. We would change A if

$$
pC_L<(1-p)C_E,\qquad
p<\frac{C_E}{C_E+C_L}.
$$

We cannot read $p$ from the copy score. The default makes the following choices.

#### Without molecule labels

Keep A in the A/G example. The default protects transitions in both directions, A with G and C with T. This retains some copying errors as well as possible damage. For a transversion such as A to C we need all matching donors to be usable and each to favour C. We also check the measurements and the number of comparable observations in the library.

Compare the raw donor sequences and qualities over the insert, separately on each side. Mask the disputed site and its quality at index $j$ in R1 and $L-1-j$ in R2. Count the cycle numbers where donors vary on either mate, counting a cycle seen on both sides just once. At least two cycle numbers must vary. Two quality differences at different cycles suffice. Names and tails do not count. This leaves variation after masking any one cycle, though it cannot establish independent origin.

Could any two donors carry the decision? Every donor must have $y_i=1$ and $x_i<1$. Set $z=\max_{i>0}x_i$. Each contributes at least $a$ to the product for change and at most $az+q$ to the product for retention. The sufficient condition used by the guard is

$$
(a y_0+q x_0)a^2\ge99\left[(a x_0+q y_0)(az+q)^2+q^2\right].
$$

#### Counting opportunities

At one insert length let $c_i$ count indexed records with sequence key $i$ and $N=\sum_i c_i$. The chance of drawing the same key twice with replacement is $\sum_i(c_i/N)^2$. Its reciprocal gives the effective number of keys. With $A$ accepted unlabelled changes in this class require

$$
100 A\sum_i c_i^2<N^2.
$$

A record in group $i$ has $c_i-1$ possible matching donors. With at least $d$ donors, $2\le d\le128$, the opportunity count and the additional bound for a positive number $A_d$ of accepted changes at that depth or deeper are

$$
O_d=\sum_{i:\,c_i>d}c_i,\qquad 100 A_d<O_d.
$$

At length 60, 33 groups of three identical copies give $O_2=99$. One change fails. With 34 triplets we have 102 opportunities and one change fits this second limit. We still need to pass the first limit. If these triplets are the only records, the effective number of keys is only 34 and one change still fails. Adding many singleton keys can help the first limit but adds nothing to $O_2$.

The guard takes whole groups of proposals in increasing donor count. It stops before the first group that would reach equality or exceed either limit. A three-donor change uses space at both two and three donors. Counts include indexed singletons screened out of the neighbour search. Hash collisions can affect the counts even though a donor comparison checks the full sequence. These limits control edit volume. We could still lose a private transversion even if we changed fewer than one record in a hundred.

#### With molecule labels

If either mate of any contributing pair carries an `FQL` field, we cannot fall back to the unlabelled rule. The default can admit either kind of substitution with valid assignments. Use exactly one field such as `FQL:Z:mol42:35` after the name on each mate. The identifier contains 1–64 ASCII letters, digits, underscores or hyphens. The assignment quality is an integer from 0 to 60. Both fields in a pair must match. All pairs must identify the same molecule.

Let $S$ include the observations and the procedure that selected the query and donors. If the assignment quality $Q_i$ bounds the conditional probability of misassignment $B_i$ by $10^{-Q_i/10}$, then the union bound gives

$$
\Pr\left(\bigcup_i B_i\mid S\right)
\le\sum_i\Pr(B_i\mid S)
\le\sum_i10^{-Q_i/10}.
$$

Count each pair once, round each bound **up** to a millionth and require

$$
\sum_i\left\lceil10^{(60-Q_i)/10}\right\rceil<10\,000.
$$

Three Q25 assignments give 9,489 millionths and pass. Three Q24 assignments give 11,946 and fail. Missing, malformed, repeated or conflicting fields cannot pass. The union bound allows dependent assignments. Its usefulness depends on calibration after donor selection. Even perfect assignments cannot distinguish an error inherited by several copies.

### Write the changes and check the raw agreement

The guard collects proposals before changing any calls. For proposals opposed by both mates, `alleles.tsv` records the observed and proposed letters and qualities, the two raw qualities, donor count and action. The default uses the checks above. `--preserve-alleles` retains all these calls. `--copy-consensus` applies qualifying proposals without those extra membership or opportunity checks. Both switches leave earlier passes and the other class of final corrections in place. A final copy edit takes $Q_{\mathrm{new}}=\min(Q_{\mathrm{old}},20)$.

There is one more [protection against losing agreement](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/native/veto.inc). For original mates up to 255 bases each, a native merge with $\max(n_1,n_2)\le L<n_1+n_2$ can flag a position where the raw mates agree on a called base different from the draft. Mask that site in one mate and compare **all** positive spans $l=1,\ldots,H$ with $H=n_1+n_2-1$. Put $r=\max(0,1-4e/3)$ for each call and zero for a masked or missing call. Multiply over shared positions to get

$$
W_l=\prod_{i}
\begin{cases}
1+3r_{1i}r_{2i} & \text{match},\\
1-r_{1i}r_{2i} & \text{mismatch}.
\end{cases}
\qquad Z=H+\sum_{l=1}^{H}W_l.
$$

The best span must be $L$, cover the site and have $W_L\ge0.99 Z$. With unmasked reliabilities $u,v$ at the agreeing site put $F=(1+3u)(1+3v)$. Also require

$$
W_L F\ge0.99Z[F+3(1-u)(1-v)].
$$

Repeat with the other mate masked. If both tests confirm $L$ the site is recorded for protection. After the votes, a different called letter at that recorded site reverts to the raw agreement at $\min(Q_{\mathrm{current}},Q_1,Q_2,20)$. An unchanged call or `N` is left alone.

For a sense of the trade-off, in the [28 simulated libraries](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/docs/Scientific-decisions.md#what-changes-in-the-fastq) 5,499 proposals passed the score against agreeing mates. The default corrected 2,000, changed one wrong call to another wrong call and kept 3,498. Applying all proposals corrected 5,494 and lost four correct calls, including three damage events. The target was the damaged molecule before amplification. These libraries informed the rule, so we cannot transfer those rates to our sample.


## Trim mates that remain separate

For the pair we could not join, we still have two observations of the library. How far along each read can we go? First we find an interval on each mate. Support from other reads can change that interval. Late joins use the intervals before the final redistribution of paired bases.

### Initial interval

For a read of length $n$, put $Q_i=0$ at an `N`. The [Mott scan](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/trim/trim.cpp) maximises the following score over contiguous intervals $0\le a<b\le n$.

$$
e_i^{\mathrm{M}}=10^{-\max(3,Q_i)/10},\qquad
S(a,b)=\sum_{i=a}^{b-1}(0.01-e_i^{\mathrm{M}}).
$$

Start at zero, update the best interval only on a strict improvement and restart after a negative running sum. If no interval scores above zero we have no Mott span. For lengths through 32,767 the scanner uses integer units of $2^{-48}$, truncating the scaled threshold and each scaled error separately. Longer reads use floating point.

At Q30 we add 0.009. At Q10 we subtract 0.09. A final Q10 base shortens the interval. Put it between two runs of 20 Q30 bases and the complete interval scores $0.18-0.09+0.18=0.27$, more than either run alone. This is how we can retain a base below Q20.

### Evidence from other copies

We can now ask whether a weak call near the cut agrees with another read. The [interval checks](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/trim/stable.inc) collect paired 12-base words at up to four successive offsets. They distinguish letters present in the group, letters supported at Q20 or above and those surviving in retained intervals. Newly extended bases cannot supply their own evidence.

For example, consider a weak singleton call opposed by one other letter. Let $a,b$ be the Mott errors of the focal call and the strongest opposing observation. Where the focal quality is below Q20, the other at least Q20 and $0.99b\le0.01a$, the dissent cost is $a/(a+b)$. For agreeing observations the support calculation uses a different cost.

$$
C_{\mathrm{agree}}=\frac{\min(a,b)}{1-|a-b|}.
$$

A weak call needs a confirming quality of at least Q20 and a cost at most 0.01. For direct extension the letter must recur, be the only letter in the retained calls and the only one with Q20 support, and have a retained Q20 witness. When reconsidering a right end $r$ it scans backwards for the largest positive excess $\sum_{i=j}^{r-1}(C_i-0.01)$ containing a qualifying challenge. It checks that other retained observations still support the withdrawal. A supported extension can bridge unsupported called positions with a combined Mott error at most 0.01 if there is no competing retained or high-quality letter. Bases reached across the bridge are reserved for use after the join decision.

For another extension check, let $q,w$ be the focal and best other agreeing qualities. Clip their Phred errors to $[0.001,0.75]$, calling them $e,f$. Under symmetric substitutions, the chance of agreeing on a wrong letter conditional on agreement is

$$
J(q,w)=\frac{ef/3}{(1-e)(1-f)+ef/3}.
$$

This extension requires an agreeing witness at Q20 or better throughout, no conflicting live or high-quality call and cumulative $J$ at most 0.001. Across the extension either the focal calls must all reach Q20 or each site must have at least two other Q20 observations. The [terminal suffix check](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/trim/suffix.inc) can go further using a fitted cost for supported quality classes. It requires another call at Q10 or better and stops on conflicting retained or high-quality letters, missing bases or unsupported quality classes. The table uses focal quality, support, weak neighbours within four bases, mate, position in sixteenths of the read and whether the letter is T. For costs $t_i$ in millionths it keeps the longest eligible prefix of $k$ added positions satisfying

$$
\sum_{i=1}^{k}t_i\le10\,000,\qquad
\sum_{i=1}^{k}t_i\le500k.
$$

A [separate recovery pass](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/trim/recovery.inc) for surviving pairs groups exact 24-base prefixes on **both** mates. It works on mates of 24–151 bases, extending from either cut only into positions from base 26 onwards. Only retained calls at Q10 or higher vote. A missing vote, an ambiguous or conflicting vote, or an A/G or C/T difference from a called original base stops extension. At each position the calibration table uses support count capped at two, peak supporting quality, agreement with the original call, original quality, mate, proposed letter and position. It provides the emitted quality and risk $r_i$. Keep the longest eligible extension satisfying

$$
\sum_{i=1}^{k}r_i\le0.0003k.
$$

All these limits concern particular segments. A read can keep its original length even when a test finds support, for instance if the supporting region is already inside the interval.

### Balance the 3′ ends across the library

We have fixed the 5′ starts of the surviving pairs. We must keep the first base of each interval. For each optional base we estimate an error cost from [fitted counts](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/trim/features.inc). The budget can shorten one mate and let us retain more bases on another.

Start with $p=10^{-\max(3,Q)/10}$. At each successive table level take the cell with $E$ errors in $N$ observations. Use the previous probability as the centre of a prior with weight $\lambda$ and update it.

$$
\lambda=\min\left(10^4,\max\left(20,\frac{1}{\max(p,10^{-12})}\right)\right),
\qquad p_{\mathrm{next}}=\frac{E+\lambda p}{N+\lambda}.
$$

The levels add quality, whether the base was outside the earlier right cut, sequence support, the number of weak neighbours, base, mate and distance to the closer end. Count `N` or qualities below Q20 among the four positions on either side, grouped as zero, one, two to three or at least four. The end distances are 0–4, 5–19 and at least 20 bases. An internal `N` costs one. An `N` beyond the cut stops the candidate extension.

To get [sequence support](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/trim/witnesses.inc), compare up to four paired 16-base words from the start. Only called words in groups of 2–64 enter the lookup. Require at least two shared paired words after excluding the word containing the position under consideration. A conflicting call at Q20 or above takes precedence, then one at Q10 or above. Otherwise distinguish two or more Q20 agreements, a single Q20 agreement, a Q10 agreement and no such support.

We cannot keep a good base beyond a poor one without paying for both. Let $\hat e_i$ be the resulting costs. For a block $A$ of consecutive optional bases define

$$
C(A)=\sum_{i\in A}\hat e_i,\qquad \rho(A)=C(A)/|A|.
$$

Starting at the fixed first base, [pool adjacent optional blocks](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/trim/envelope.inc) whenever the preceding block has a rate greater than or equal to the next one. Recalculate after each pooling. This gives increasing marginal costs outwards along each mate.

If the next two positions cost 0.04 and 0.002 we pool them. Together they cost 0.042, or 0.021 per base. A single position costing 0.015 on another mate takes priority. Let $E_0$ sum the predicted errors over optional positions in the original paired intervals. The [library selection](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/balanced/trim/impl.inc) takes blocks in order of increasing rate, keeping ties together and stopping before a group would exceed

$$
\sum_{A\ \mathrm{selected}} C(A)\le0.95E_0.
$$

The mandatory first bases are outside this sum. When a mate grows and both sequence origins are zero, we check spans from the longer available sequence length through one less than the sum of the proposed endpoints. If a newly retained position conflicts inside the two proposed intervals and that placement has log likelihood ratio at least zero, both endpoints revert. After all such checks we keep the new endpoints only if the total number of paired bases has increased across the library. The 95% limit applies before these checks. A 5% decrease in observed errors would need to be measured separately.

## Implications for analysis

Let's count what happened to the pairs in `library`. Each surviving unmerged pair contributes one record to each of `r1.fq` and `r2.fq`. Count just one of these files when reconciling pairs.

```bash
awk 'FNR==1 {file=FILENAME} FNR%4==1 {n[file]++}
     END {for (i=1;i<ARGC;i++) print ARGV[i],n[ARGV[i]]+0}' \
    library/merged.fq library/r1.fq library/r2.fq library/orphan.fq
wc -l library/outcomes.jsonl
```

With $P$ logged pairs, $M$ merged records, $R$ records in `r1.fq` and $O$ single survivors in `orphan.fq`, the number without a surviving read is $P-M-R-O$. The count in `r2.fq` should equal $R$. In the `FQT` header the interval from `s` to `e` excludes `e`. For a merged sequence it runs from zero to the reconstructed length.

If we want the length distribution of the library, keeping only `merged.fq` favours short fragments. If we want terminal damage, check which ends we trimmed before running [profile](Damage.md). fqdup uses no reference here and cannot infer a treatment protocol. Run each library together. Splitting it changes which witnesses we see, the opportunities for a copy edit and the paired trimming budget.

For our disputed A we can now check three things in order. Does the fragment length put position 60 inside both reads? Which calls do the original mates support? Did another copy change the letter we took into deduplication? The [three-pair control](Consensus.md) walks through the last two checks. The [benchmark](Merge-benchmarks.md) counts exact fragments and retained positions separately so we can ask both questions of our own data.

[Run merge](Merge.md) · [Check reconstruction and errors](Merge-benchmarks.md)
