# How fqdup merges paired reads

Run each shotgun library together. Other pairs can confirm an overlap, change a base or affect how far a mate is trimmed.

```bash
fqdup merge -1 library_R1.fastq.gz -2 library_R2.fastq.gz \
    -o library --debug --derep-evidence
head -n 1 library/outcomes.jsonl
head -n 4 library/merged.fq
```

`outcomes.jsonl` has one row per input pair. Match headers before comparing it with `merged.fq`, which contains only joins.

[Placement](#place-the-mates-before-quality-trimming) · [Short overlaps](#test-short-overlaps-against-competing-placements) · [Consensus](#call-bases-in-a-merged-fragment) · [Trimming](#trim-mates-that-remain-separate) · [Options](Merge.md)

## Place the mates before quality trimming

**Example.** Two 75-base reads share 30 bases. Reverse-complement R2 and reverse its qualities.

```text
Fragment       1–45       46–75       76–120
R1             =========|=======|
RC(R2)                  |=======|=========
                          30 bp
```

Without read-through, $L=n_1+n_2-w=120$. R1 cycle 60 faces R2 cycle $120+1-60=61$. For a 140-base fragment the partner would be cycle 81, outside R2.

Use zero-based indices below. At fragment index $i$, [R2 index](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/emit.inc#L22-L25) $j=L-1-i$ supplies the complementary call when present. For offset $s$ of oriented R2 relative to R1, the [insert length](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/alignment.cpp#L189-L209) and [physical overlap](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/alignment.cpp#L427-L430) are

$$
L=\max(0,s+n_2),\qquad
w=\max\lbrace0,\min(n_1,L)-\max(0,s)\rbrace.
$$

With $s=-25$ and two 75-base reads, $L=w=50$. Each mate includes 25 bases beyond the insert.

### Where does the adapter start?

The [launcher](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/launch#L169-L188) runs `libexec/detect.pl` from the [bundled merger](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/cmake/BalancedEnds.cmake#L12-L31) on up to 2,048 pairs. From offset 11 onward, a unique R1 marker locates the 12 bases to test in R2.

| Mate | Adapter as sequenced | First 12 bases |
|---|---|---|
| R1 | `AGATCGGAAGAGCACACGTCTGAACTCCAG` | `AGATCGGAAGAG` |
| Standard R2 | `AGATCGGAAGAGCGTCGTGTAGGGAAAGAG` | `AGATCGGAAGAG` |
| Shortened R2 | `GGAAGAGCGTCGTGTAGGGAAAGAGTGTA` | `GGAAGAGCGTCG` |

One matching R2 type selects it. No hits select standard R2 with a warning. Hits for both stop the run. [`--adapter2`](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/launch#L87-L96) overrides detection with at least 12 A/C/G/T bases.

For each pair the [exact read-through test](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/emit.inc#L8-L26) requires a unique 12-base adapter start in each whole mate at the same $L\ge11$. All insert bases must be called and complementary. Otherwise [fqdup tries alignment](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/native.cpp#L231-L238).

### Score the placement

The [ungapped search](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/alignment.cpp#L354-L424) includes adapter columns and [allows a two-base shift](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/tail.inc#L200-L206). Of $t$ aligned columns, $u$ contain ambiguous calls and $d$ are called mismatches. With $c=t-u$, the [score and acceptance test](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/alignment.cpp#L114-L153) use the [balanced thresholds](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/native.cpp#L213-L214).

$$
S=t-u-2d=c-2d,\qquad
S\gt0,\quad c\ge11,\quad d\le\lfloor0.08c\rfloor.
$$

Break score ties by larger $t$, then smaller $u$, then search order. Test the winner. Adapter columns can make $c\gt w$. Two differences in 30 called columns give $S=26$ and pass. Three fail.

### Reconsider a rejected pair

For $S\gt0$, $c\ge11$ and $w\ge16$, [save the rejected placement](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/alignment.cpp#L427-L451) if

$$
\begin{cases}
d\le\lfloor0.12c\rfloor & 16\le w\le50,\\
d-f\le\lfloor0.08c\rfloor & w\gt50.
\end{cases}
$$

Here $f$ counts mismatches with at least one measured quality below Q20. [Retry that placement](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/tail.inc#L542-L546) only if both mates remain separate after rescue.

For an imperfect overlap of at least 11 bases with $L\gt\max(n_1,n_2)$, a [different exact overlap](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/tail.inc#L178-L198) can veto the join. It must also give a long insert, span at least 32 called bases and include 12 paired Q20 matches covering three letters.

### Check a disputed long insert

A [called disagreement tied at Q20 or higher](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/tail.inc#L207-L213) on a long insert triggers a [second merge of that pair alone](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/expert.cpp#L7-L24). It must return the same length. Empty training folds select [raw Phred errors](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/merge_r8qkeep/repair_headers/native_quality.hpp#L10-L17) $e_i=10^{-Q_i/10}$ clipped to $[10^{-10},1]$.

With independent, equally likely substitutions the [disagreement probability and conditional risks](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/merge_r8qkeep/repair_headers/pair_mixture_xc.hpp#L45-L48) for choosing mate 1 or 2 are

$$
\begin{aligned}
D &= e_1(1-e_2)+(1-e_1)e_2+\tfrac23 e_1e_2\\
  &= e_1+e_2-\tfrac43 e_1e_2.
\end{aligned}
$$

$$
r_1=\frac{e_1(1-e_2/3)}{D},\qquad
r_2=\frac{e_2(1-e_1/3)}{D}.
$$

Two Q30 calls each carry risk about 0.5002. Against Q20, choosing Q30 carries risk about 0.091. The [router](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/merge_r8qkeep/repair.cpp#L91-L113) tests called disagreements invariant across admissible alignments. An output `N` there costs 1. It rejects a valid comparison at maximum risk $\ge0.49$. A geometry abstention leaves the same-length merge in place. The 0.316 argument controls a shortcut.

If this check fails, [family confirmation](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/tail.inc#L144-L176) needs an exact donor overlap passing the second check at $L$ and none at another length. For up to 32 candidates, allow at most four differences in each mate’s first 32 bases, each involving a quality below Q20.

### Recover a boundary when the alignment fails

[Adapter clipping](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/tail.inc#L216-L243) can save separate mates. Exact [12-base pieces](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/tail.inc#L106-L130) at adapter offsets 0 and 12 must imply one common start. A unique full adapter with up to two differences can cap one mate. Transfer the cut at $L\ge12$ if the other adapter starts with six matches there and the preceding 12 R1 bases complement the first 12 R2 bases in reverse order.

For mates of 24–512 bases with a quality below Q20 and no placement veto, [search called R1 words](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/tail.inc#L247-L272) of length 12 at offsets $i=0,12,\ldots$ containing at least three letters. A hit at $j$ in oriented R2 of current length $m$ implies $L=m+i-j$. Only one length may have two or more hits. Require $h\ge24$ paired Q30 columns and $50d_{30}\le h$ for their mismatch count. [Q30 calls can replace conflicting calls at Q10 or below](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/tail.inc#L282-L289).

The [rescue join](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/tail.inc#L346-L389) tests raw mates up to 512 bases. Eight-base adapter pieces at offsets 0, 8 and 16 must give a unique $L\ge11$ with hits on both sides and at least three overall. Without a qualifying boundary, the read words can support an intact long insert with at least 36 shared bases. Called prefixes must cover the insert without gaps. Remaining disagreements cost

$$
U=\sum_{i:\thinspace a_i\ne b_i}\frac{1}{1+10^{|Q_{1i}-Q_{2i}|/10}},
\qquad U\le0.10.
$$

A ten-point difference costs $1/11$. Two exceed the limit. Where both calls reach Q10, [search up to 32 donors among the previous 8,192 pairs](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/guard.inc#L1-L49). A long insert requires a centred 25-base match at Q30 throughout in either orientation. For read-through, support for the alternative alone vetoes the join.

* [Read-through donors](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/tail.inc#L395-L419) must supply at least two identical R1 inserts at the tiled boundary. Each template letter must occur in a query mate. Disagreements need two donors at paired Q30.
* [Long-insert donors](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/long.inc#L2-L62) must match read lengths and confirm one span twice. Each 32-base prefix allows two differences involving sub-Q20 calls. Exact overlaps need at least 11 bases and eight paired Q20 matches covering three letters. Two paired Q30 votes must resolve each disagreement and confirm at least six paired Q20 agreements. Conflicting votes veto the join.

### Clip the tails of mates we still cannot join

A [common cut](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/tail.inc#L470-L491) can follow matching adapter and read placements or two six-base adapter starts at a supported $L\ge11$. A [full adapter on one side](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/tail.inc#L437-L469) can confirm the cut with either of these signals.

* Among 12–24 opposite adapter bases, at least half match, with three matches per half.
* At $L\ge20$, at least 16 paired Q20 insert matches cover three letters, with six matches per half and at most one paired Q20 mismatch.

A [complete join at this cut](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/tail.inc#L492-L516) requires called bases. At disagreements require a better call of at least Q30, a weaker call below Q20 and a gap of at least 15.

The [physical end check](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/boundary.hpp#L1-L57) tests $32\le L\le m-2$ below the longer retained length when the shorter raw mate has $34\le m\le512$ bases. Six-base adapter tiles or tails of 2–5 bases nominate cuts. Allow at most two Q20 adapter mismatches across the first 24 available bases per side. A strong start matches ten bases exactly with seven Q20 matches in the window.

* [Strict cuts](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/boundary.hpp#L56-L65) need exact tails below six bases and either a strong start, three Q20 matches per side and eight total, or four exact short-tail bases and three Q20 matches overall. Require 24 paired Q20 insert matches, six covering three letters in each outer third, and no paired Q25 conflict.
* [Fallback cuts](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/boundary.hpp#L57-L84) need a strong start, three Q20 matches or two exact short-tail bases. Require 48 paired Q20 matches, eight covering three letters in each of two thirds, at most one paired Q25 conflict and 50 matches per conflict. A rival span with at least 24 paired Q20 matches, at most two paired Q25 conflicts and 40 matches per conflict vetoes the cut.

Prefer a unique strict cut, then a unique fallback. After corrections, [a final exact join](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/postvote-merge.inc#L7-L32) on 24–512-base mates requires no pending mate sites and a unique exact width among widths $\ge11$, with 24 raw paired Q25 matches, five per outer third and three letters overall. A rival with 11 paired Q20 matches and no conflict, or 24 and one conflict, blocks it.

## Test short overlaps against competing placements

### What probability are we estimating?

For end overlaps without read-through, let $n=\min(n_1,n_2)$, $H_k$ denote width $k$ and $H_0$ no overlap. With prior weights $h_k$ and likelihoods $\mathcal L_k$ for the observed calls $D$ given qualities and lengths, Bayes' rule gives

$$
P(H_k\mid D)=\frac{h_k\mathcal L_k}{\sum_{j=0}^{n}h_j\mathcal L_j}.
$$

This derivation explains the [ten-base test](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/short_join.hpp#L69-L91). fqdup compares weights directly.

### How much does one matching base tell us?

The [short-overlap model](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/short_join.hpp#L57-L67) uses Phred+33 qualities $Q=0,\ldots,93$ and independent errors.

$$
e(Q)=\min(0.75,10^{-Q/10}).
$$

For true base $b$, $E_j(u\mid b)$ is $1-e_j$ for a correct call and $e_j/3$ for each substitution. At base frequencies $f_b$, the shared and single-call likelihoods would be

$$
J(u,v)=\sum_b f_b E_1(u\mid b)E_2(v\mid b),\qquad
m_j(u)=\sum_b f_b E_j(u\mid b).
$$

With uniform frequencies, unrelated calls agree with probability $1/4$. For errors $x,y$ at a shared column, the agreement probability and [likelihood ratio](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/short_join.hpp#L74-L88) are

$$
p_i=(1-x)(1-y)+xy/3.
$$

$$
r_i(k)=
\begin{cases}
4p_i & \text{called match},\\
4(1-p_i)/3 & \text{called mismatch},\\
1 & \text{either call missing}.
\end{cases}
$$

At Q30 on both sides, a match contributes about 3.992 and a mismatch 0.002665. Missing calls prevent an exact match. Compare the R1 suffix with the oriented R2 prefix at each width $k$.

$$
B_k=\frac{\mathcal L_k}{\mathcal L_0}
=\prod_{i=1}^{k}r_i(k)
=\exp\left(\sum_{i=1}^{k}\log r_i(k)\right).
$$

### Why the 10-base test uses 999

The [direct test](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/short_join.hpp#L69-L91) is equivalent to splitting prior mass equally between no overlap and all positive widths combined.

$$
h_0=\frac12,\qquad h_k=\frac{1}{2n}\quad(1\le k\le n).
$$

$$
S=\sum_{k=1,\ k\ne10}^{n}B_k,\qquad
P(H_{10}\mid D)=\frac{B_{10}}{B_{10}+n+S}.
$$

A model probability of 0.999 gives odds of 999 to one. The implemented test is

$$
B_{10}\ge999(n+S).
$$

The observed error rate also depends on repeats, composition, correlated errors and fragment lengths.

### A perfect match that fails

**Worked example.** Both reads are 75 bases at Q30. Brackets mark ten exact matches.

```text
R1 ends     TCGTAA[ACGTAAACGT]
RC(R2) starts     [ACGTAAACGT]AAACGA
```

$B_{10}\approx1\thinspace 027\thinspace 806$ exceeds $999\times75=74\thinspace 925$. Shift R2 six bases left.

```text
R1        TCGTAAACGTAAACGT
           ||||||||||||||
RC(R2)    ACGTAAACGTAAACGA
```

Two mismatches in 16 bases fail ordinary alignment but still count against width ten.

$$
B_{16}\approx3.992^{14}\times0.002665^2\approx1\thinspace 854,\qquad
\frac{B_{10}}{75+S}\le\frac{B_{10}}{75+B_{16}}\approx533.
$$

Even this upper bound falls below 999.

### How repeats can veto a join

[Direct joins](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/short_join.hpp#L105-L118) require 34–512-base mates, a [unique terminal ten-base word without period 1–5](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/short_join.hpp#L46-L53) on each side and no longer exact overlap. Seven called bases on either side complete a 24-base junction distinct from its reverse complement. A [terminal 17-base word](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/junction.inc#L79-L88) with the same ten bases and a conflicting flank vetoes the join.

### What a spanning read adds at 3–9 bases

The [lookup](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/crossing.inc#L19-L44) uses the last 24 called R1 bases in either orientation. Exclude reverse-complement palindromes and [repeated 12-base words](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/junction.inc#L44-L49). Supporting reads span 40–512 bases with Q20 throughout the anchor. More than eight hits disable the key. Exclude the query identifier.

**Extension.** For [35–512-base mates](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/short_join.hpp#L149-L159), the last 16 bases of both mates must reach Q10, with R2 called throughout that window. [At least 16 called Q20 bases beyond the anchor](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/crossing.inc#L76-L127) must identify a single consistent width among 0–9 without conflicting with Q20 R1. The [chosen overlap](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/short_join.hpp#L123-L132) must be exact, 4–9 bases and satisfy $B_w\ge99$. A rival $k\ge10$ with $B_k\ge999n$ vetoes it.

Each factor is at most four. This theoretical bound explains the four-base minimum.

$$
B_w\le4^w,\qquad 4^3=64\lt99.
$$

**Two flanks.** The [separate proposal](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/short_join.hpp#L134-L147) requires 40–512-base mates. The [trimmer](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/junction.inc#L96-L108) also tries flanks when extension lookup fails. A [spanning read](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/crossing.inc#L38-L74) must match $20+w+20$ bases at Q10 or better, including the Q20 anchor. Widths 1–10 must identify one width of 3–9. A longer exact overlap or a [rival](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/short_join.hpp#L84-L91) $k\ge11$ with $B_k\ge999n$ vetoes it. This route has no 99-fold minimum.

### Which bases reach the output?

[Final assembly](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/junction.inc#L96-L137) checks original lengths and starts. The retained prefixes of lengths $a,b$ must cover the insert.

$$
a+b\ge n_1+n_2-w.
$$

Direct joins must retain the original junction word. Spanning joins require full reads and [no repeated called 12-base word in either orientation](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/distinct.inc#L4-L21) anywhere in the fragment. Shared calls must agree. Only the mates supply output bases and qualities.

## Call bases in a merged fragment

**Example.** At R1 cycle 60 of the 120-base insert, A at Q32 beats oriented G at Q20. The [ordinary merger](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/alignment.cpp#L510-L563) reports A at $|32-20|=12$.

| Observation | Initial call and quality |
|---|---|
| One covering mate or one called base opposite `N` | Copy the base and quality. Two missing calls give `N` at Q0. |
| Ordinary agreement, [post-correction join](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/postvote-merge.inc#L28-L32) or [late short join](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/junction.inc#L115-L124) | Keep $\max(Q_1,Q_2)$. |
| [Exact adapter read-through](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/emit.inc#L36-L57) | Use $\min(60,Q_1+Q_2)$. |
| [Tiled rescue](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/tail.inc#L379-L387) or [witnessed agreement](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/long.inc#L54-L60) | Use the capped sum for unchanged calls, the maximum after correction. |
| Ordinary disagreement | Choose the higher quality and report the absolute difference. A tie gives `N` at Q0, then the [writer](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/tail.inc#L295-L304) restores R1 at Q1. |
| [Donor template](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/tail.inc#L409-L419) | Use $\max(0,Q_{\mathrm{chosen}}-Q_{\mathrm{other}})$. |

For comparison, a uniform-prior posterior under independent errors would give the following qualities. The ordinary merger uses subtraction for disagreements.

$$
P(b\mid u,v)=\frac{E_1(u\mid b)E_2(v\mid b)}
{\sum_{a\in\lbrace A,C,G,T\rbrace}E_1(u\mid a)E_2(v\mid a)},\qquad
Q^*(b)=-10\log_{10}[1-P(b\mid u,v)].
$$

### When other copies can change a base

Each joined pair still produces one record. Three checks can change the draft before the final vote.

1. [Local flanks](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/tail.inc#L305-L336). At a disagreement with initial quality at most Q10, three donor pairs must match eight called bases on each flank in each mate and agree on the alternative at paired Q30. A contrary qualifying pair vetoes the change.
2. [Paired 20-base prefixes](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/helpers/consumer.cpp#L173-L188). Among at least three equal-length inserts with two sequences, change the singleton only where a raw mate supports the alternative. [Another identifier supporting the old call at paired Q20](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/helpers/cached-loop.inc#L11-L15) can block it. The [writer](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/helpers/apply.cpp#L8-L12) takes the minimum of Q20 and all supporting raw qualities.
3. [Paired 12-base prefixes](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/helpers/hot.cpp#L115-L150). Group at least three equal-length inserts of at least 24 bases. [Each pair votes once](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/helpers/hot.cpp#L54-L88) on agreement or single coverage. Preserve calls supported by both mates. Otherwise require two other votes for one letter and none against. To overrule a sole covering call, require support on both read sides or higher quality. Take the smaller of the old and best supporting qualities.

### Which sequences enter the final vote?

For $P$ input pairs the [guard](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L673-L678) indexes lengths $2\le L\le255$ satisfying $4^{-L}\le\tau_L$, where

$$
\tau_L=\frac{10^{-5}}{(\max(2,P)-1)(1+3L)}.
$$

[Skip](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L717-L725) lengths with fewer than three rows or an [estimated index](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L449-L453) above **60 MiB**. For $N$ rows the estimate is $N$ entries plus three arrays of $2^{\lfloor\log_2N\rfloor}$ 32-bit indices.

[Search both halves](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L542-L619) of a singleton sequence for one distinct neighbour differing at exactly one base. Verify the letters. Late short joins can affect the search but cannot vote or be edited. A [single usable donor](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L619-L654) must be a singleton with no other neighbour within one substitution.

**Composition.** For [each sequence](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L402-L415), reject non-ACGT letters. Move one count from the smallest nonempty class to the largest unless the sequence is constant. The resulting counts $c_b$ must satisfy

$$
\sum_{b:c_b\gt0} c_b\log(c_b/L)\le\log\tau_L.
$$

**Periodicity.** The [repeat screen](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L201-L214) uses original counts $n_b$ and $f_b=(n_b+1/2)/(L+2)$. At each shift $h=1,\ldots,L-1$, start with zero matches $m$ and differences $d$. Score each comparison before incrementing its count.

$$
p_i(h)=
\begin{cases}
(m+1/2)/(m+d+1) & s_i=s_{i-h},\\
(d+1/2)/[3(m+d+1)] & s_i\ne s_{i-h}.
\end{cases}
$$

Reject either sequence if any shift satisfies

$$
\sum_{i=h}^{L-1}\log\frac{p_i(h)}{f_{s_i}}\ge\log[1000(L-1)]
$$

### Check the length without relying on the disputed base

The [guard](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L152-L179) tests each raw pair with $M=\max(n_1,n_2)$. Read-through on just one side fails.

**Both mates read through.** For $L\lt\min(n_1,n_2)$, [score up to 12 adapter bases](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L112-L116) using [call likelihoods](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L78-L85) with $E=1/4$ for `N`.

$$
T_j(a)=\sum_{i=0}^{\min(12,n_j-L)-1}
\log[4E_j(u_{L+i}\mid a_i)].
$$

[Use standard R1 and the better built-in R2 start](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L171-L175), even with `--adapter2`. Require

$$
T_1\gt0,\qquad T_2\gt0,\qquad T_1+T_2\ge\log(2\times10^6 M).
$$

**Neither mate reads through.** For $M\le L\lt n_1+n_2$, the query must show the two candidate letters at equal quality and carry a valid molecule label. Each donor must support the proposed letter in both mates. An unusable donor vetoes the edit.

The [masked overlap score](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L119-L144) differs from the short-join ratio. For each call put $u=1-4e/3$ and similarly $v$ for its mate. Multiply over shared called positions, omitting site $i$ only at the proposed width $w=n_1+n_2-L$.

$$
G_k=\prod_j
\begin{cases}
1+u_jv_j & \text{match},\\
1-u_jv_j/3 & \text{mismatch}.
\end{cases}
$$

$$
G_w^{(-i)}\ge 2\times10^6 M
\left(1+\sum_{k=1,\ k\ne w}^{\min(n_1,n_2)} G_k\right).
$$

The code first screens with $4^{w-1}\ge2\times10^6M$. A tighter theoretical bound follows from the actual factors, $G_w^{(-i)}\le2^{w-1}$. At $M=75$, $2^{27}\lt150\thinspace 000\thinspace 000$. Even perfect calls need at least 29 shared positions including the omitted site.

[Check each donor separately](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L87-L109) against the query under the same molecule identifier. For assignment qualities $Q_0,Q_i$ let $\delta_i=\min(1,10^{-Q_0/10}+10^{-Q_i/10})$. With two-mate likelihood $\ell$ below and proposed letter $d$, require

$$
\delta_i\lt0.01,\qquad
(1-\delta_i)\ell_0(d)\ell_i(d)\ge
0.99\sum_{b\in\lbrace A,C,G,T\rbrace}\ell_0(b)\ell_i(b).
$$

### How much can one copy change the decision?

For current base $s$ and replacement $d$, [normalise each pair's likelihoods](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L152-L179) from oriented calls $u_i,v_i$. Pair zero is the query. [More than 128 usable donors](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L589-L601) cancel the proposal.

$$
\ell_i(b)=E_{i1}(u_i\mid b)E_{i2}(v_i\mid b),\qquad
(x_i,y_i)=\frac{(\ell_i(s),\ell_i(d))}
{\max(\ell_i(s),\ell_i(d))}.
$$

The [copy score](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L181-L200) sets $\epsilon=0.01$, $q=\epsilon/3=1/300$ and $a=1-q$. These are policy weights. The test compares retention $K$ with change $D$.

$$
K=\prod_i(a x_i+q y_i),\qquad
D=\prod_i(a y_i+q x_i).
$$

$$
D\ge\frac{1-\epsilon}{\epsilon}(K+q^2)=99(K+q^2).
$$

**Bounds.** A pair can shift $D/K$ by at most $a/q=299$ in either direction. Two pairs supporting only $s$ force $D\le q^2$, which cannot pass.

**Example.** One ideal query supporting only $s$ and two ideal donors supporting only $d$ give $K=aq^2$ and $D=qa^2$. The score passes.

$$
\frac{D}{K+q^2}=\frac{(1-q)^2}{q(2-q)}\approx149.25.
$$

### When both mates support the original base

A private allele and an early PCR error can produce identical observations. The [three-pair control](Consensus.md) shows how the default protects an agreeing pair.

**Decision theory.** If the allele is genuine with probability $p$, losing it costs $C_L$ and keeping an error costs $C_E$, an edit lowers expected loss when

$$
pC_L\lt(1-p)C_E,\qquad
p\lt\frac{C_E}{C_E+C_L}.
$$

The copy score does not estimate $p$.

#### Without molecule labels

[Keep transitions](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L589-L600) (A/G and C/T in either direction). A transversion needs every matching donor to be usable and favour $d$. [Mask the disputed calls and qualities](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L300-L338) at indices $j$ and $L-1-j$. Donor insert bases or qualities must vary at two distinct cycle numbers across the mates. Names and tails do not count.

For $y_i=1$, $x_i\lt1$ in all donors and $z=\max_{i\gt0}x_i$, the guard requires this sufficient bound for any two donors to pass.

$$
(a y_0+q x_0)a^2\ge99\left[(a x_0+q y_0)(az+q)^2+q^2\right].
$$

#### Counting opportunities

Within a length, let $c_i$ count rows with [sequence key](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L543-L555) $i$, $N=\sum_i c_i$ and $A$ count accepted unlabelled edits. The [guard limits](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L368-L390) edits to less than 1% of the effective number of keys.

$$
100 A\sum_i c_i^2\lt N^2.
$$

At donor depth $2\le d\le128$, count rows with at least $d$ other copies. For a positive number $A_d$ of edits at this depth or deeper require

$$
O_d=\sum_{i:\thinspace c_i\gt d}c_i,\qquad 100 A_d\lt O_d.
$$

Accept whole groups in increasing donor count until either strict bound fails. Counts include screened singletons and can reflect hash collisions.

**Example.** At 33 triplets $O_2=99$, too few for one edit. At 34 triplets $O_2=102$ passes the depth test, but 34 effective keys alone still fail the first limit. Singleton keys can raise the effective count without changing $O_2$.

#### With molecule labels

Any [`FQL` field](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L38-L58) in a contributing pair disables the unlabelled route. Both mates need one matching field such as `FQL:Z:mol42:35` after the name. Use 1–64 ASCII letters, digits, underscores or hyphens for the common identifier and one or two digits for quality 0–60. Either substitution type can qualify.

**Derivation.** Given observations and donor selection $S$, assume $10^{-Q_i/10}$ bounds the conditional probability of misassignment $B_i$. The union bound allows dependent assignments.

$$
\Pr\left(\bigcup_i B_i\mid S\right)
\le\sum_i\Pr(B_i\mid S)
\le\sum_i10^{-Q_i/10}.
$$

The [membership test](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L265-L288) rounds each pair's risk up to a millionth and requires

$$
\sum_i\left\lceil10^{(60-Q_i)/10}\right\rceil\lt10\thinspace 000.
$$

Three Q25 assignments total 9,489 and pass. Three Q24 assignments total 11,946 and fail. These bounds depend on calibration after selection.

### Write the changes and check the raw agreement

The [guard freezes votes](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L762-L798) before editing and records proposals opposed by both raw mates in `alleles.tsv`. Applied edits take $Q_{\rm new}=\min(Q_{\rm old},20)$.

| Final vote | Calls supported by both mates |
|---|---|
| Default | Require trusted labels or the unlabelled checks above. |
| `--preserve-alleles` | Retain every disputed call. |
| `--copy-consensus` | Apply passing proposals without those extra checks. |

The overrides are [mutually exclusive](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/launch#L76-L79). Earlier passes and corrections of mate disagreements still run.

For [native merges](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/nominate.inc#L1-L11) with mates up to 255 bases and $M\le L\lt n_1+n_2$, a draft may differ from two agreeing raw calls. [Mask that site in one mate](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/veto.inc#L4-L39) and score every span $l=1,\ldots,H$ with $H=n_1+n_2-1$. Set $r=\max(0,1-4e/3)$ and use zero for masked or missing calls.

$$
W_l=\prod_{i}
\begin{cases}
1+3r_{1i}r_{2i} & \text{match},\\
1-r_{1i}r_{2i} & \text{mismatch}.
\end{cases}
\qquad Z=H+\sum_{l=1}^{H}W_l.
$$

The best span must equal $L$, cover the site and satisfy $W_L\ge0.99Z$. For unmasked site reliabilities $u,v$, put $F=(1+3u)(1+3v)$ and require

$$
W_L F\ge0.99Z[F+3(1-u)(1-v)].
$$

Repeat with the other mate masked. If both tests pass, [restore the raw agreement](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L800-L814) after voting at $\min(Q_{\rm current},Q_1,Q_2,20)$. Leave unchanged calls and `N` alone.

## Trim mates that remain separate

The [trimmer](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/trim.cpp#L317-L330) selects intervals, settles late joins, then recovers bases for surviving pairs before balancing their 3′ ends.

### Initial interval

The [Mott scan](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/trim.cpp#L186-L205) sets `N` to Q0 before applying the Q3 floor. It maximises the positive score over contiguous intervals $[a,b)$.

$$
e_i^{\mathrm{M}}=10^{-\max(3,Q_i)/10},\qquad
S(a,b)=\sum_{i=a}^{b-1}(0.01-e_i^{\mathrm{M}}).
$$

Restart after a negative sum. Update only on strict improvement. No positive score gives an empty span. Through length 32,767 the scan truncates threshold and errors separately to units of $2^{-48}$, then uses floating point for longer reads.

**Example.** A terminal Q10 base subtracts 0.09. Between two runs of 20 Q30 bases it stays because $0.18-0.09+0.18=0.27$ beats either run alone.

### Evidence from other copies

[Up to four paired 12-base words](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/stable.inc#L207-L227) identify related reads. For focal and witness Mott errors $a,b$, the [dissent and confirmation costs](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/stable.inc#L56-L68) are

$$
C_{\mathrm{dissent}}=\frac{a}{a+b},\qquad
C_{\mathrm{agree}}=\frac{\min(a,b)}{1-|a-b|}.
$$

Dissent applies to a weak singleton below Q20 opposed by one other letter at Q20 or better with $0.99b\le0.01a$. The [withdrawal scan](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/stable.inc#L452-L490) seeks the largest positive $\sum_{i=j}^{r-1}(C_i-0.01)$ containing a qualifying challenge. A weak agreement needs a Q20 witness and cost at most 0.01.

[Direct extension](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/stable.inc#L541-L569) needs a repeated letter with retained Q20 support and no retained or high-quality competitor. Supported calls can bridge unopposed called bases with total Mott error at most 0.01. Bases across the bridge wait until after joining.

For [further extension](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/stable.inc#L571-L588), clip focal and best other agreeing Phred errors $e,f$ to $[0.001,0.75]$. The [conditional error given agreement](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/stable.inc#L438-L449) is

$$
J(q,w)=\frac{ef/3}{(1-e)(1-f)+ef/3}.
$$

Require a Q20 witness throughout, no retained or high-quality conflict and cumulative $J\le0.001$. Either every focal call reaches Q20 or each site has two other Q20 observations.

The [terminal suffix test](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/suffix.inc#L5-L30) needs another Q10 call and stops at missing bases, unsupported qualities or retained or high-quality conflicts. Fitted costs $t_i$ in millionths use quality, support, weak neighbours within four bases, mate, position in sixteenths and whether the letter is T. Keep the longest eligible prefix of $k$ new bases satisfying

$$
\sum_{i=1}^{k}t_i\le10\thinspace 000,\qquad
\sum_{i=1}^{k}t_i\le500k.
$$

[Recovery after joins](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/ordered_joins.inc#L75-L96) groups distinct identifiers by exact 24-base prefixes on both mates. For [24–151-base mates](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/ordered_joins.inc#L35-L67), extend from either cut at positions 26 onward. Only [retained calls of Q10 or better vote](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/ordered_joins.inc#L8-L16). Stop on absent, ambiguous or conflicting votes or a transition from a called original. Support count capped at two, peak quality, original call agreement and quality, mate, proposed base and position determine emitted quality and risk $r_i$. Keep the longest eligible extension satisfying

$$
\sum_{i=1}^{k}r_i\le0.0003k.
$$

### Balance the 3′ ends across the library

Keep each surviving interval's start and first base. For optional bases the [fitted model](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/features.inc#L5294-L5311) starts with $p=10^{-\max(3,Q)/10}$. At each level use $E$ errors in $N$ observations to update the previous estimate.

$$
\lambda=\min\left(10^4,\max\left(20,\frac{1}{\max(p,10^{-12})}\right)\right),
\qquad p_{\mathrm{next}}=\frac{E+\lambda p}{N+\lambda}.
$$

[Levels](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/envelope.inc#L15-L40) add quality, whether the base lies beyond the old cut, sequence support, weak neighbours, base, mate and distance to the nearer end. Within four bases on either side count `N` or sub-Q20 neighbours in bins 0, 1, 2–3 and 4+. End distances are 0–4, 5–19 and 20+. An internal `N` costs one. Beyond the cut it stops extension.

[Support](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/witnesses.inc#L52-L89) uses up to four paired 16-base words in groups of 2–64. Require two shared words excluding the focal word. Q20 conflicts outrank Q10 conflicts, followed by two or more Q20 agreements, one Q20 agreement, Q10 agreement and no support.

For consecutive optional bases with fitted costs $\hat e_i$, [pool adjacent blocks](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/envelope.inc#L42-L54) while the preceding rate equals or exceeds the next.

$$
C(A)=\sum_{i\in A}\hat e_i,\qquad \rho(A)=C(A)/|A|.
$$

**Example.** Costs 0.04 and 0.002 pool to 0.021 per base. A block costing 0.015 per base on another mate takes priority.

Let $E_0$ sum optional costs inside the old intervals. [Take whole ties in increasing rate order](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/impl.inc#L60-L84) within the [library budget](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/impl.inc#L108-L116).

$$
\sum_{A\ \mathrm{selected}} C(A)\le0.95E_0.
$$

When a mate grows and both sequence origins are zero, the [conflict test](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/features.inc#L22-L39) checks spans from the longer available sequence length to one less than the sum of proposed endpoints. A newly retained conflict at log likelihood ratio $\ge0$ restores both cuts. [Keep the adjustments](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/impl.inc#L119-L130) only if the library gains paired bases overall. The 95% limit applies to predicted costs before these reversions.

## Implications for analysis

```bash
awk 'FNR==1 {file=FILENAME} FNR%4==1 {n[file]++}
     END {for (i=1;i<ARGC;i++) print ARGV[i],n[ARGV[i]]+0}' \
    library/merged.fq library/r1.fq library/r2.fq library/orphan.fq
wc -l library/outcomes.jsonl
```

**Count check.** With $P$ logged pairs, $M$ joins, $R$ records in `r1.fq` and $O$ orphans, $P-M-R-O$ pairs left no surviving read. Expect $R$ records in `r2.fq` too. [`FQT` intervals](Merge.md#read-the-output) exclude the right endpoint.

Using only merged reads favours short fragments. Check trimmed ends before [profiling damage](Damage.md). The [benchmark](Merge-benchmarks.md) reports exact fragments and retained bases separately.
