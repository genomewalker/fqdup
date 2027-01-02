# Paired-end merge benchmarks

These [archived measurements](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/README.md#L1-L16) cover **fqdup v2**.
For v3 conflict handling and allele evidence, see [Merge](Merge.md)
and the [merge algorithm](Merge-algorithm.md).

## Merge accuracy and throughput

Compare profiles within a panel. F and M used different molecules and
fqdup builds. DS means double-stranded and SS means single-stranded.

| Comparison | fqdup builds | Measure |
|---|---|---|
| [Independent holdout M](#independent-holdout-m) | Candidate `57aaa2e94653c07d`, staged `d4a7c0195e08f13e` and 19 external profiles | Accuracy on fresh draws |
| [Development panel F](#development-panel-f) | Retest `8becc7d63974b7e5` and 19 external profiles | Accuracy and runtime on reusable simulations |
| [Real libraries](#real-libraries-10-million-pairs-each) | Retest, previous package and evidence writers listed below | Time and memory on 10 million pairs |

## Independent holdout M

The [protocol](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/protocol/protocol.md#L3-L14) fixed settings and decision criteria
before simulation. Nine artificial references used seed 2026122060.
M-L1 through M-L4 used seeds 2026122061–2026122064, respectively,
with 100,000 pairs of 151-base reads each. The reported checks found
no indels, coordinate errors or truth-base mismatches across
$4\times100{,}000\times2\times151=120{,}800{,}000$ bases.
These were fresh draws from four existing profiles. Related copies
limit the number of independent observations.

### Fragment recovery

Of 400,000 pairs, 361,652 had a target and 38,348 had none.
The [scorer](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/protocol/score.rb#L68-L89) treats null, empty, `-` and literal `null` as
no target. Let $T$ contain IDs with targets $t_i$, $J$ those with
merged outputs $y_i$, and $[P]$ equal 1 when $P$ holds and 0 otherwise.

$$
\begin{aligned}
E &= \sum_{i\in T\cap J}[y_i=t_i],\\
S &= \sum_{i\in T\cap J}[|y_i|=|t_i|][y_i\ne t_i],\\
L &= \sum_{i\in T\cap J}[|y_i|\ne |t_i|],\\
U &= |T\setminus J|,\qquad F=|J\setminus T|.
\end{aligned}
$$

$E$ counts exact fragments, $S$ correct-length fragments with one or
more substitutions, and $L$ wrong lengths. $U$ counts missed targets
even if both mates survive. $F$ counts false joins. Thus
$|T|=E+S+L+U$ and $|J|=E+S+L+F$.
[Rank](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/tables.rb#L49-L54) is $1+\sum_q[E_q\gt E_p]$ for profile $p$. Ties share rank.

| Profile | Rank | Exact | Missed | False | Length errors | Substitutions |
|---|---:|---:|---:|---:|---:|---:|
| fqdup candidate | 1 | 349,380 | 2,965 | 0 | 0 | 9,307 |
| fqdup staged | 2 | 349,379 | 2,966 | 0 | 0 | 9,307 |
| SeqPrep | 3 | 346,372 | 3,633 | 0 | 9 | 11,638 |
| leeHom-1.2.15 | 4 | 346,280 | 2,805 | 3 | 0 | 12,567 |
| leeHom-1.3.1 | 5 | 346,254 | 2,805 | 3 | 0 | 12,593 |
| PEAR-default | 6 | 345,989 | 2,789 | 235 | 13 | 12,861 |
| PEAR-strict | 7 | 345,834 | 3,179 | 0 | 4 | 12,635 |
| vsearch | 8 | 345,785 | 3,689 | 0 | 0 | 12,178 |
| AR2-no-trim | 9 | 345,746 | 4,028 | 0 | 0 | 11,878 |
| AR2-Q20 | 10 | 345,258 | 4,028 | 0 | 913 | 11,453 |
| NGmerge | 11 | 344,656 | 5,194 | 0 | 0 | 11,802 |
| AR3-speed | 12 | 344,361 | 4,028 | 0 | 0 | 13,263 |
| AR3-default | 13 | 344,090 | 2,871 | 3 | 2,303 | 12,388 |
| fastp | 14 | 343,902 | 4,832 | 0 | 0 | 12,918 |
| fastp-correction | 14 | 343,902 | 4,832 | 0 | 0 | 12,918 |
| AR3-Mott-0.05 | 16 | 343,620 | 4,028 | 0 | 2,165 | 11,839 |
| AR3-t29 | 17 | 342,616 | 2,871 | 3 | 7,996 | 8,169 |
| AR3-Mott-0.01 | 18 | 339,845 | 4,028 | 0 | 9,830 | 7,949 |
| FLASH2 | 19 | 317,380 | 30,517 | 0 | 0 | 13,755 |
| BBMerge-strict-ecct | 20 | 201,280 | 150,940 | 0 | 0 | 9,432 |
| BBMerge-strict | 21 | 162,216 | 191,507 | 0 | 0 | 7,929 |

The candidate recovered one more exact fragment than staged fqdup
and 3,008 more than SeqPrep, the highest external profile. PEAR default
missed 176 fewer targets than the candidate but made 235 false joins.
Both leeHom versions missed 160 fewer and made three false joins each.

### Base retention and error

Count each [input molecule coordinate](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/protocol/score.rb#L122-L136) once per unambiguous pair,
excluding adapters. At position $p$ of pair $i$, let $c_{ip}$ and
$w_{ip}$ count correct and incorrect observations across passing
outputs. The [scorer](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/protocol/score.rb#L85-L112) classifies each position as correct only
($C$), wrong only ($W$), conflict ($M$) or omitted ($O$).

$$
\begin{aligned}
C&=\sum_{i,p}[c_{ip}\gt0][w_{ip}=0],&
W&=\sum_{i,p}[c_{ip}=0][w_{ip}\gt0],\\
M&=\sum_{i,p}[c_{ip}\gt0][w_{ip}\gt0],&
O&=\sum_{i,p}[c_{ip}=0][w_{ip}=0].
\end{aligned}
$$

One correct and one incorrect mate give a conflict. Two incorrect
mates count once as wrong only. [Pool counts](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/tables.rb#L17-L21) before dividing
by covered positions. The [per-library scorer](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/protocol/score.rb#L139-L144) returns `NA` for zero coverage.

$$
D=C+W+M,\qquad \mathrm{wrong\text{-}only\ ppm}=10^6\frac{W}{D}
\quad (D\gt0).
$$

**Example.** The candidate covered $35{,}163{,}290+20{,}035+28=35{,}183{,}353$
positions. Its 20,035 wrong-only positions give 569.45 ppm.
The denominator excludes 983,053 omissions.

| Profile | Correct only | Wrong only | Wrong-only ppm | Conflict | Omitted | Excluded pairs | Adapter bases |
|---|---:|---:|---:|---:|---:|---:|---:|
| fqdup candidate | 35,163,290 | 20,035 | 569.45 | 28 | 983,053 | 0 | 0 |
| fqdup staged | 35,073,500 | 20,340 | 579.59 | 28 | 1,072,538 | 0 | 0 |
| SeqPrep | 36,065,795 | 77,703 | 2149.60 | 4,130 | 18,778 | 0 | 34 |
| leeHom-1.2.15 | 36,086,984 | 78,181 | 2161.76 | 335 | 906 | 0 | 0 |
| leeHom-1.3.1 | 36,086,965 | 78,200 | 2162.28 | 335 | 906 | 0 | 0 |
| PEAR-default | 36,012,745 | 78,375 | 2171.56 | 452 | 74,834 | 0 | 0 |
| PEAR-strict | 36,085,865 | 78,607 | 2173.55 | 746 | 1,188 | 0 | 0 |
| vsearch | 36,083,154 | 78,394 | 2167.59 | 4,858 | 0 | 0 | 14,646 |
| AR2-no-trim | 36,081,472 | 77,992 | 2156.48 | 6,942 | 0 | 0 | 74,194 |
| AR2-Q20 | 35,921,021 | 74,313 | 2064.16 | 6,175 | 164,897 | 0 | 72,774 |
| NGmerge | 36,074,941 | 77,942 | 2155.09 | 13,523 | 0 | 0 | 295,118 |
| AR3-speed | 36,079,783 | 79,681 | 2203.18 | 6,942 | 0 | 0 | 74,194 |
| AR3-default | 35,748,941 | 69,902 | 1951.53 | 303 | 347,260 | 0 | 194 |
| fastp | 36,077,368 | 79,150 | 2188.55 | 8,940 | 948 | 0 | 15,580 |
| fastp-correction | 36,077,368 | 79,150 | 2188.55 | 8,940 | 948 | 0 | 15,580 |
| AR3-Mott-0.05 | 35,771,779 | 69,973 | 1952.01 | 4,939 | 319,715 | 0 | 65,639 |
| AR3-t29 | 33,102,696 | 20,354 | 614.50 | 6 | 3,043,350 | 0 | 65 |
| AR3-Mott-0.01 | 33,032,339 | 20,359 | 615.95 | 74 | 3,113,148 | 9 | 27,219 |
| FLASH2 | 36,070,473 | 80,352 | 2221.73 | 15,581 | 0 | 0 | 6,314,146 |
| BBMerge-strict-ecct | 36,044,541 | 78,227 | 2162.97 | 43,638 | 0 | 0 | 31,987,874 |
| BBMerge-strict | 36,028,721 | 77,724 | 2149.07 | 59,961 | 0 | 0 | 39,539,446 |

Compared with AR3 Mott 0.01, the candidate had 2,130,095 fewer omissions
and 324 fewer wrong-only positions. AR3 had fewer substitution-bearing
fragments, but its 9,830 wrong-length merges count every input molecule
position in those pairs as omitted. Trimming alone cannot explain the gap.

Compared with leeHom 1.3.1, the candidate had 58,165 fewer wrong-only
positions and 982,147 more omissions. Both leeHom versions omitted 906.
Seven profiles omitted none and retained at least 14,646 adapter bases
each. For damage analysis, inspect end profiles separately. Totals
cannot show which end lost bases.

### How the scorer places reads

The [channel readers](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/protocol/score-all.rb#L8-L52) combine AR2 collapsed files,
reverse-complement PEAR’s unassembled R2 and skip failed leeHom reads.
[Pair IDs](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/protocol/score.rb#L15-L33) use the first header token without `@` or a trailing
`/1` or `/2`. Duplicate or incompatible outputs stop scoring.

* [Correct-length merges](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/protocol/score.rb#L76-L89) map directly to targets. False and
  wrong-length merges receive no coordinate credit. Their combined
  output length is the synthetic base count
  $\sum_{i\in J\setminus T}|y_i|+\sum_{i\in J\cap T}|y_i|[|y_i|\ne|t_i|]$.
* [Mate placement](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/protocol/score.rb#L43-L66) uses the `FQT` mate and zero-based interval
  $[s,e)$ with $0\le s$, $e=s+\text{output length}\le\text{input length}$.
  Without a trace, require a unique match in the indicated mate or
  search both for an unlabelled singleton. No match stops scoring.
  `fastp-correction` and `BBMerge-strict-ecct` disable trimming, so
  the reader fixes $s=0$ to preserve substitutions.
* [Unmerged bases](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/protocol/score.rb#L89-L112) use truth in mate orientation. Each retained
  non-molecule base counts as adapter. Ambiguity excludes the whole
  pair from coordinate and adapter counts only (nine pairs for AR3 Mott 0.01).

Outside $J$, two passing reads count as paired, one as orphan and
zero as dropped. These counts plus $|J|$ sum to 400,000 per profile.

| Profile | Paired | Orphan | Dropped | Synthetic bases |
|---|---:|---:|---:|---:|
| fqdup candidate | 41,313 | 0 | 0 | 0 |
| fqdup staged | 41,314 | 0 | 0 | 0 |
| SeqPrep | 41,904 | 0 | 77 | 613 |
| leeHom-1.2.15 | 41,150 | 0 | 0 | 867 |
| leeHom-1.3.1 | 41,150 | 0 | 0 | 867 |
| PEAR-default | 40,902 | 0 | 0 | 38,621 |
| PEAR-strict | 41,527 | 0 | 0 | 596 |
| vsearch | 42,037 | 0 | 0 | 0 |
| AR2-no-trim | 42,376 | 0 | 0 | 0 |
| AR2-Q20 | 42,376 | 0 | 0 | 144,188 |
| NGmerge | 43,542 | 0 | 0 | 0 |
| AR3-speed | 42,376 | 0 | 0 | 0 |
| AR3-default | 41,216 | 0 | 0 | 258,399 |
| fastp | 43,180 | 0 | 0 | 0 |
| fastp-correction | 43,180 | 0 | 0 | 0 |
| AR3-Mott-0.05 | 42,376 | 0 | 0 | 229,199 |
| AR3-t29 | 40,835 | 381 | 0 | 921,140 |
| AR3-Mott-0.01 | 42,376 | 0 | 0 | 971,986 |
| FLASH2 | 68,865 | 0 | 0 | 0 |
| BBMerge-strict-ecct | 189,288 | 0 | 0 | 0 |
| BBMerge-strict | 229,855 | 0 | 0 | 0 |

### Library effects

[Candidate counts](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/evidence/scores.tsv#L1-L85) by preparation. UDG denotes uracil-DNA glycosylase.

| Library | Preparation | Targets | Exact | Missed | Wrong only | Omitted |
|---|---:|---:|---:|---:|---:|---:|
| M-L1 | DS, untreated | 90,317 | 87,495 | 672 | 4,410 | 45,369 |
| M-L2 | DS, partial UDG | 90,416 | 86,637 | 742 | 6,340 | 415,903 |
| M-L3 | SS, untreated | 90,152 | 86,977 | 815 | 5,943 | 491,771 |
| M-L4 | DS, untreated | 90,767 | 88,271 | 736 | 3,342 | 30,010 |

M-L2 and M-L3 account for 907,674 of 983,053 omissions.
[Differences](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/tables.rb#L30-L48) use $\Delta X=X_{\mathrm{candidate}}-X_{\mathrm{staged}}$
and subtract unrounded rates for ppm.

| Library | Exact | Missed | False | Length errors | Substitutions | Correct only | Wrong only | Conflict | Omitted | Excluded | Adapter bases | Wrong-only ppm |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| M-L1 | 0 | 0 | 0 | 0 | 0 | +1,543 | -103 | 0 | -1,440 | 0 | 0 | -11.53 |
| M-L2 | +1 | -1 | 0 | 0 | 0 | +15,217 | -147 | 0 | -15,070 | 0 | 0 | -18.37 |
| M-L3 | 0 | 0 | 0 | 0 | 0 | +70,678 | +6 | 0 | -70,684 | 0 | 0 | -5.02 |
| M-L4 | 0 | 0 | 0 | 0 | 0 | +2,352 | -61 | 0 | -2,291 | 0 | 0 | -6.90 |
| Combined | +1 | -1 | 0 | 0 | 0 | +89,790 | -305 | 0 | -89,485 | 0 | 0 | -10.14 |

The candidate met all pooled criteria. Exact and correct-only counts
rose, misses and omissions fell, and none of the six remaining checks
(false joins, length errors, wrong-only positions, conflicts, exclusions
and adapter bases) increased.

**M-L3 example.** Both builds recovered 86,977 exact fragments.
The candidate covered 70,684 more positions, including 70,678 correct
only and six wrong only. The larger denominator lowered the rate by
5.02 ppm despite six additional errors. Inspect the [two rows](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/evidence/scores.tsv#L44-L64)
from the repository root.

```bash
awk -F '\t' 'NR==1 || ($1=="M-L3" && ($2=="fqdup" || $2=="fqdup56"))' \
    benchmarks/merge/holdout-m/evidence/scores.tsv
```

On [repeat-rich development panel R](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/dev/paired.tsv#L10-L17), summing the four
`fqdup` rows gives 5,757 false joins and 2,661 length errors in
400,000 pairs. Zero false joins on M did not carry over to repeats.

## Comparing the four development libraries

F-L1 through F-L4 used [reference seed](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/README.md#L189-L193) 2026121880 and
library seeds 2026121881–2026121884. The [retest](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/retest/README.md#L9-L14)
replaced staged fqdup with `8becc7d63974b7e5`, keeping the other
19 binaries and arguments fixed. First-round predictions covered
361,351 targets and 38,649 pairs without targets.

### Fragment reconstruction

In the [F retest](#development-panel-f), fqdup recovered 3,044 more
exact fragments than SeqPrep. Relative to fqdup, PEAR default missed
101 fewer targets and made 252 false joins. Both leeHom versions
missed 85 fewer and made two false joins each.

### Base errors and omissions

These [sums](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/full.rb#L72-L78) use the same [placement rules](#how-the-scorer-places-reads)
for all [80 library rows](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/retest/scores.tsv). See the [retest table](#development-panel-f)
for omissions, adapter bases and exclusions.

| Profile | Correct only | Wrong only | Conflict | Paired | Orphan | Dropped | Synthetic bases |
|---|---:|---:|---:|---:|---:|---:|---:|
| fqdup | 35,327,419 | 19,738 | 22 | 41,646 | 0 | 0 | 0 |
| SeqPrep | 36,249,785 | 77,618 | 4,274 | 42,293 | 0 | 66 | 404 |
| leeHom-1.3.1 | 36,268,646 | 78,165 | 357 | 41,559 | 0 | 0 | 579 |
| leeHom-1.2.15 | 36,268,616 | 78,195 | 357 | 41,559 | 0 | 0 | 579 |
| PEAR-default | 36,187,623 | 78,502 | 469 | 41,293 | 0 | 0 | 37,324 |
| AR2-no-trim | 36,263,098 | 77,914 | 6,760 | 42,705 | 0 | 0 | 0 |
| vsearch | 36,264,300 | 78,534 | 4,938 | 42,416 | 0 | 0 | 0 |
| PEAR-strict | 36,267,039 | 78,788 | 770 | 41,992 | 0 | 0 | 348 |
| AR2-Q20 | 36,103,826 | 74,195 | 6,099 | 42,705 | 0 | 0 | 142,923 |
| NGmerge | 36,256,387 | 77,938 | 13,447 | 43,879 | 0 | 0 | 0 |
| AR3-speed | 36,261,344 | 79,668 | 6,760 | 42,705 | 0 | 0 | 0 |
| fastp | 36,259,559 | 78,926 | 8,538 | 43,541 | 0 | 0 | 0 |
| fastp-correction | 36,259,559 | 78,926 | 8,538 | 43,541 | 0 | 0 | 0 |
| AR3-default | 35,937,548 | 70,039 | 296 | 41,608 | 1 | 0 | 251,083 |
| AR3-Mott-0.05 | 35,953,577 | 69,947 | 4,959 | 42,705 | 0 | 0 | 229,541 |
| AR3-t29 | 33,259,220 | 20,567 | 2 | 41,264 | 345 | 0 | 934,759 |
| AR3-Mott-0.01 | 33,191,626 | 20,557 | 60 | 42,705 | 0 | 0 | 982,722 |
| FLASH2 | 36,252,106 | 80,180 | 15,486 | 68,807 | 0 | 0 | 0 |
| BBMerge-strict-ecct | 36,225,789 | 78,194 | 43,789 | 188,946 | 0 | 0 | 0 |
| BBMerge-strict | 36,209,413 | 77,691 | 60,668 | 229,510 | 0 | 0 | 0 |

**Example.** The fqdup [rate](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/full.rb#L33-L36) is
$10^6\times19{,}738/(35{,}327{,}419+19{,}738+22)=558.40$ ppm
after rounding. AR3 Mott 0.01 excluded four pairs on F.

### Time and memory on panel F

For profile $p$, library $l$ and repetition $r$, $t_{plr}$ includes
startup and writing but excludes scoring. $R_{plr}$ is peak sampled
process-tree RSS in MiB. The [aggregation](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/full.rb#L79-L101) and
[rounding](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/retest/report.rb#L20-L26) give

$$
t_p=\sum_{l=1}^4\mathrm{median}_{r=1,2,3} t_{plr},
\qquad R_p=\left\lceil\max_{l,r} R_{plr}\right\rceil.
$$

The [240 runs](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/retest/README.md#L53-L62) used local NVMe and CPUs 80–95 on a shared
node (initial one-minute load 86 on 96 logical CPUs). Order rotated.
Thread counts varied by program. After a loader failure, the 12
leeHom 1.3.1 cases ran separately with GCC 13.2 libstdc++.
Failed launches contributed no timings.

## Retest results

The [retest](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/retest/RESULTS.md) used `8becc7d63974b7e5` for fqdup with and without
evidence. The real-library comparison used a separate allocation.
Its previous package `13a0b3cd9bd70204` was the [M candidate](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/README.md#L9-L12)
repackaged without local build paths.

<!-- begin retest -->
### Development panel F

Each profile saw 400,000 pairs including 361,351 merge targets. Rank counts exact reconstructions. Wrong-only ppm uses covered positions across all output channels. Omissions and excluded pairs are separate. The time column sums four library medians, each from three runs. RSS is the largest process-tree sample across those runs.

| Profile | Rank | Exact | Missed | False | Length errors | Substitutions | Wrong-only ppm | Omitted | Adapter bases | Excluded pairs | Seconds | RSS MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| fqdup | 1 | 349,033 | 2,997 | 0 | 0 | 9,321 | 558.40 | 1,000,593 | 0 | 0 | 4.14 | 88 |
| SeqPrep | 2 | 345,989 | 3,710 | 0 | 4 | 11,648 | 2136.37 | 16,095 | 124 | 0 | 89.67 | 4 |
| leeHom-1.3.1 | 3 | 345,759 | 2,912 | 2 | 0 | 12,680 | 2150.51 | 604 | 0 | 0 | 6.08 | 179 |
| leeHom-1.2.15 | 4 | 345,740 | 2,912 | 2 | 0 | 12,699 | 2151.34 | 604 | 0 | 0 | 66.66 | 224 |
| PEAR-default | 5 | 345,336 | 2,896 | 252 | 17 | 13,102 | 2164.58 | 81,178 | 0 | 0 | 9.64 | 156 |
| AR2-no-trim | 6 | 345,335 | 4,056 | 0 | 0 | 11,960 | 2143.57 | 0 | 64,266 | 0 | 4.01 | 12 |
| vsearch | 7 | 345,153 | 3,767 | 0 | 0 | 12,431 | 2160.63 | 0 | 14,138 | 0 | 1.24 | 29 |
| PEAR-strict | 8 | 345,125 | 3,344 | 1 | 3 | 12,879 | 2167.69 | 1,175 | 0 | 0 | 9.15 | 156 |
| AR2-Q20 | 9 | 344,818 | 4,056 | 0 | 921 | 11,556 | 2050.49 | 163,652 | 63,548 | 0 | 4.13 | 12 |
| NGmerge | 10 | 344,193 | 5,230 | 0 | 0 | 11,928 | 2144.23 | 0 | 282,756 | 0 | 0.75 | 3 |
| AR3-speed | 11 | 343,912 | 4,056 | 0 | 0 | 13,383 | 2191.83 | 0 | 64,266 | 0 | 1.11 | 61 |
| fastp | 12 | 343,572 | 4,892 | 0 | 0 | 12,887 | 2171.46 | 749 | 13,743 | 0 | 21.06 | 1460 |
| fastp-correction | 12 | 343,572 | 4,892 | 0 | 0 | 12,887 | 2171.46 | 749 | 13,743 | 0 | 16.53 | 1461 |
| AR3-default | 14 | 343,565 | 2,963 | 3 | 2,312 | 12,511 | 1945.10 | 339,889 | 0 | 0 | 1.06 | 65 |
| AR3-Mott-0.05 | 15 | 343,172 | 4,056 | 0 | 2,205 | 11,918 | 1941.44 | 319,289 | 57,047 | 0 | 1.22 | 63 |
| AR3-t29 | 16 | 342,132 | 2,963 | 3 | 8,042 | 8,214 | 618.00 | 3,067,983 | 0 | 0 | 1.06 | 63 |
| AR3-Mott-0.01 | 17 | 339,476 | 4,056 | 0 | 9,833 | 7,986 | 618.96 | 3,135,348 | 23,747 | 4 | 1.33 | 62 |
| FLASH2 | 18 | 317,474 | 30,158 | 0 | 0 | 13,719 | 2205.91 | 0 | 6,206,398 | 0 | 0.82 | 32 |
| BBMerge-strict-ecct | 19 | 201,539 | 150,297 | 0 | 0 | 9,515 | 2151.27 | 0 | 31,779,458 | 0 | 11.35 | 803 |
| BBMerge-strict | 20 | 162,512 | 190,861 | 0 | 0 | 7,978 | 2137.43 | 0 | 39,334,472 | 0 | 8.00 | 254 |

### Real libraries, 10 million pairs each

Each cell shows median wall seconds (range) and peak sampled proportional memory in MiB. Each program wrote plain FASTQ. A warm-up precedes three measured runs. The last column measures the added elapsed time for saving mate support relative to default fqdup.

| Input | fqdup | AR3 Mott 0.01 | Previous fqdup | fqdup with evidence | Extra time |
| --- | ---: | ---: | ---: | ---: | ---: |
| ds plain | 4.30 (4.27–4.46) / 138 | 5.01 (5.00–5.08) / 94 | 4.14 (4.08–4.37) / 145 | 10.46 (10.24–10.63) / 148 | +6.16 s |
| ss plain | 4.60 (4.59–4.62) / 152 | 4.95 (4.93–5.09) / 83 | 4.71 (4.62–4.90) / 164 | 10.31 (10.21–10.33) / 162 | +5.72 s |
| ds gzip | 5.90 (4.99–5.97) / 147 | 5.43 (5.23–5.62) / 80 | 5.91 (5.89–6.02) / 136 | 11.39 (11.13–12.09) / 145 | +5.49 s |
| ss gzip | 5.75 (5.66–5.79) / 146 | 5.53 (5.48–5.57) / 74 | 6.21 (5.94–6.25) / 164 | 11.11 (10.81–11.85) / 161 | +5.36 s |
<!-- end retest -->

The [Ellesmere runs](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/retest/README.md#L85-L107) used 16 physical cores on `dandycmpn01fl`,
standard R2 for DS and shortened R2 for SS. Plain and level-1 gzip
inputs contained the same first 10 million pairs per library.
The [driver](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/retest/throughput.sh#L47-L68) checked all four fqdup FASTQs at warm-up.
Order rotated. An earlier attempt used the wrong SS adapter and was
excluded. These reads have no known sequence truth.

For [median time](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/retest/report.rb#L37-L45) $t$, throughput is $10/t$ million pairs
per second. **Example.** Plain DS took 4.30 s, about 2.33 million
pairs per second. Default fqdup finished sooner on plain inputs
and AR3 on gzip. AR3 used less proportional memory in all four rows.

The [sampler](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/time.rb#L5-L35) sums Linux process counters. In the idealized
page accounting below, $b_p$ is page size in bytes, $n_p$ the number
of sharers and $j(s)$ the pages resident in process $j$ at sample $s$.

$$
\mathrm{RSS}=2^{-20}\max_s\sum_j\sum_{p\in j(s)} b_p,
\qquad
\mathrm{PSS}=2^{-20}\max_s\sum_j\sum_{p\in j(s)}\frac{b_p}{n_p}.
$$

[Sampling](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/time.rb#L47-L67) can miss short peaks. Unmapped tmpfs files use
additional RAM. Three runs describe the observed range on this host.

### Saving mate evidence

[Extra time](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/retest/report.rb#L37-L45) is $t_{\mathrm{evidence}}-t_{\mathrm{default}}$
using unrounded medians. Warm-up evidence files held 529,197,256 bytes
for DS and 415,999,009 for SS. Each separate experiment below used
10 million pairs, 16 physical cores, a warm-up and three timed runs
per arm in rotation. Compare arms within each row.

The [writer comparison](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/retest/writer/README.md) used `fdffacffdcebf36f` for default
and parallel, `8becc7d63974b7e5` for serial. Both writers saved evidence.
[Savings](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/retest/writer/report.rb#L12-L22) are $t_{\mathrm{serial}}-t_{\mathrm{parallel}}$
before rounding. The [driver](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/retest/writer/compare.sh#L46-L63) checked FASTQ and evidence digests.

<!-- begin writer -->
| Library | Default (s) | Serial (s) | Parallel (s) | Saved (s) | PSS MiB, default / serial / parallel |
| --- | ---: | ---: | ---: | ---: | ---: |
| ds plain | 5.44 | 11.65 | 6.78 | 4.87 | 155 / 153 / 215 |
| ss plain | 5.37 | 10.75 | 6.85 | 3.89 | 162 / 163 / 206 |
| ds gzip | 7.50 | 14.94 | 9.03 | 5.91 | 153 / 151 / 200 |
| ss gzip | 7.94 | 13.51 | 9.34 | 4.16 | 164 / 157 / 208 |
<!-- end writer -->

The [inline comparison](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/retest/inline/README.md) used `fdffacffdcebf36f` for replay with
evidence and `4e54a35f8fc4757f` for default without evidence and inline
with evidence. Paired columns show replay then inline.
[Summaries](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/retest/inline/report.rb#L11-L23) use median wall and CPU seconds,
maximum sampled PSS and maximum [allocated scratch](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/time.rb#L38-L67)
including staged outputs and temporary files ($2^{30}$ bytes per GiB).
After a sampler failure the incomplete SS gzip block was discarded
and repeated on other cores of the same shared host.

| Library | Default (s) | Replay (s) | Inline (s) | CPU s | PSS MiB | Scratch GiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| ds plain | 5.26 | 6.99 | 7.08 | 61.6 / 60.5 | 194 / 152 | 3.33 / 4.47 |
| ss plain | 5.67 | 6.88 | 7.21 | 64.6 / 63.2 | 224 / 153 | 2.78 / 3.69 |
| ds gzip | 7.53 | 9.37 | 9.50 | 81.4 / 79.3 | 218 / 155 | 4.66 / 5.80 |
| ss gzip | 6.82 | 8.10 | 8.19 | 76.6 / 73.6 | 228 / 142 | 4.13 / 5.04 |

## Programs and settings

All profiles received identical pairs within a panel. These v2 builds
used Mott 0.01 and an end model on unmerged mates. AR3 Mott 0.01 could
also shorten merged fragments. PEAR and FLASH2 received no adapters.

| Program | Version | Profiles in the tables |
|---|---|---|
| fqdup | `8becc7d63974b7e5` (F), `57aaa2e94653c07d` (M), `d4a7c0195e08f13e` (staged) | Balanced Ends, automatic R2 selection on the simulated libraries |
| AdapterRemoval 3 (AR3) | 3.0.2 | Default with merging enabled. Untrimmed, Mott 0.01 and Mott 0.05 use the overlap and filter settings below. Additive uses Mott 0.01 with additive consensus qualities. |
| AdapterRemoval 2 (AR2) | 2.3.4 | Collapse with quality trimming off or Q20 |
| leeHom | 1.2.15 and 1.3.1 | Ancient DNA mode with both adapters, no separate quality trim |
| fastp | 1.1.0 | Merge with and without base correction, quality and length filtering off |
| BBMerge | 39.26 | Strict, with and without `ecct` correction, no extension |
| NGmerge | 0.3 | Dovetails enabled, 11-base minimum, 0.08 mismatch fraction |
| PEAR | 0.9.6 | 11-base minimum, significance 0.01 or 0.0001 (strict) |
| FLASH2 | 2.2.00 | 11–150 bases, mismatch fraction 0.08 |
| SeqPrep | 1.3.2 | Both adapters, 11-base minimum overlap |
| VSEARCH | 2.29.1 | Staggered overlaps allowed, 11-base minimum, 8% maximum differences |

The three matched AR3 profiles used minimum length 1, at most
1,000,000 Ns, overlap and merge thresholds 11, mismatch rate 0.08 and
both poly-X filters off. Additive used merge threshold 11 and disabled
both poly-X filters while keeping default length and N filters.
`AR3-speed` means untrimmed and `AR3-t29` additive.

AR2 used one worker and seed 1729. leeHom 1.3.1 used seed 20261217
and gzip level zero. The older version used default compression.
See the [profiles](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/profiles.tsv), [commands](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/protocol/predict#L35-L101),
[M pins](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/protocol/pins.tsv) and [F binaries](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/retest/binaries.tsv).

## Check the numbers

From the repository root, use Ruby 3 and CSV to check the archive
without reads. `full.rb --summary` reports the older F reference.
The diffs check the separate retest and holdout reports.

```bash
cd benchmarks/merge
ruby full.rb --summary
(cd retest && ruby report.rb | diff -u RESULTS.md -)
(cd retest/writer && ruby report.rb | diff -u RESULTS.md -)
(cd retest/inline && ruby report.rb | diff -u RESULTS.md -)
(cd holdout-m && ruby tables.rb | diff -u RESULTS.md -)
```

On M, `fqdup56` denotes the candidate and `fqdup` the staged build.
On F, `fqdup` denotes the retest candidate in `retest/scores.tsv`.
M used one prediction per profile per library. Repeating the experiments
requires the simulator, quality profiles, pinned binaries and original
reads. See the [commands and checksums](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/retest/README.md).

[Run fqdup merge](Merge.md) · [How it works](Merge-algorithm.md) · [Performance](Performance.md)
