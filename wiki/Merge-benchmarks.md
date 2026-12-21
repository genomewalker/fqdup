# Paired-end merge benchmarks

[Run fqdup merge](Merge.md) · [How it works](Merge-algorithm.md) · [Per-library counts](../benchmarks/merge/holdout-m/evidence/scores.tsv)

**fqdup reconstructed 349,380 of 361,652 target fragments exactly** on
four simulated ancient DNA libraries. It made 3,008 more exact merges
than SeqPrep, the next program. PEAR default missed 176 fewer targets
than fqdup, but made 235 false joins. Both leeHom versions missed 160
fewer and made three false joins each.

Balanced Ends `57aaa2e94653c07d` had the lowest [wrong-only rate](#base-retention-and-error)
across all outputs. Seven configurations omitted no positions. Each
retained at least 14,646 adapter bases in unmerged reads.

The [speed and memory measurements](#speed-and-memory) use real
libraries. Only fqdup and AdapterRemoval 3 have directly comparable
production timings in that experiment.

The public package `13a0b3cd9bd70204` removes local library and source paths
from the frozen helpers. The executable code sections are unchanged.
The results below refer to the original benchmark build `57aaa2e94653c07d`.

## Fragment recovery

Each of the 21 configurations processed the same 400,000 pairs.
The simulator specified a merge target for 361,652 pairs and no target
for 38,348. A target is the complete expected fragment sequence.
Rank uses **exact** matches in both sequence and length. Ties share rank.

Each target contributes to exactly one of four columns.

* **Exact** counts complete, error-free reconstructions.
* **Substitutions** counts correct-length fragments with one or more base
  differences. Ten differences in one fragment count once.
* **Wrong length** includes truncated or extended reconstructions.
* **Missed** counts targets without a merged output, even if both mates survive.

**False** counts joins among pairs without a target. It is separate from
the four target outcomes. The two fqdup rows distinguish the current
merger (`57aaa2e94653c07d`) from the earlier control (`d4a7c0195e08f13e`).

| Rank | Profile | Exact | Substitutions | Wrong length | Missed | False |
|---:|---|---:|---:|---:|---:|---:|
| 1 | **fqdup** | 349,380 | 9,307 | 0 | 2,965 | 0 |
| 2 | fqdup control | 349,379 | 9,307 | 0 | 2,966 | 0 |
| 3 | SeqPrep | 346,372 | 11,638 | 9 | 3,633 | 0 |
| 4 | leeHom 1.2.15 | 346,280 | 12,567 | 0 | 2,805 | 3 |
| 5 | leeHom 1.3.1 | 346,254 | 12,593 | 0 | 2,805 | 3 |
| 6 | PEAR default | 345,989 | 12,861 | 13 | 2,789 | 235 |
| 7 | PEAR strict | 345,834 | 12,635 | 4 | 3,179 | 0 |
| 8 | VSEARCH | 345,785 | 12,178 | 0 | 3,689 | 0 |
| 9 | AR2 no-trim | 345,746 | 11,878 | 0 | 4,028 | 0 |
| 10 | AR2 Q20 | 345,258 | 11,453 | 913 | 4,028 | 0 |
| 11 | NGmerge | 344,656 | 11,802 | 0 | 5,194 | 0 |
| 12 | AR3 untrimmed | 344,361 | 13,263 | 0 | 4,028 | 0 |
| 13 | AR3 default | 344,090 | 12,388 | 2,303 | 2,871 | 3 |
| 14 | fastp | 343,902 | 12,918 | 0 | 4,832 | 0 |
| 14 | fastp correction | 343,902 | 12,918 | 0 | 4,832 | 0 |
| 16 | AR3 Mott 0.05 | 343,620 | 11,839 | 2,165 | 4,028 | 0 |
| 17 | AR3 additive | 342,616 | 8,169 | 7,996 | 2,871 | 3 |
| 18 | AR3 Mott 0.01 | 339,845 | 7,949 | 9,830 | 4,028 | 0 |
| 19 | FLASH2 | 317,380 | 13,755 | 0 | 30,517 | 0 |
| 20 | BBMerge strict + ecct | 201,280 | 9,432 | 0 | 150,940 | 0 |
| 21 | BBMerge strict | 162,216 | 7,929 | 0 | 191,507 | 0 |

For fqdup the four target counts sum to
$349{,}380+9{,}307+0+2{,}965=361{,}652$.
The 9,307 fragments with substitutions explain why a zero false-join
count does not imply perfect sequence accuracy.

## Base retention and error

A tool can lower its apparent error count by trimming more sequence.
This comparison includes **merged fragments, surviving mates and
singletons**. Count each true molecule position observed in the input
once per pair, even when both mates cover it.

* **Correct only** and **wrong only** mean that every retained copy is
  correct or every copy is incorrect, respectively.
* **Mixed** means that at least one correct and one incorrect copy survive.
* **Omitted** means no copy survives at a scored position.
* **Adapter** counts retained non-molecule bases in unmerged outputs.
  These bases have no molecule coordinate.

With $C$ correct-only, $W$ wrong-only and $M$ mixed positions, the rate
per million covered positions is

$$
\mathrm{wrong\text{-}only\ ppm}=10^6\,\frac{W}{C+W+M}.
$$

Omissions are outside that denominator. Rows follow the fragment ranking.

| Profile | Correct only | Wrong only | Wrong-only ppm | Mixed | Omitted | Adapter |
|---|---:|---:|---:|---:|---:|---:|
| **fqdup** | 35,163,290 | 20,035 | 569.45 | 28 | 983,053 | 0 |
| fqdup control | 35,073,500 | 20,340 | 579.59 | 28 | 1,072,538 | 0 |
| SeqPrep | 36,065,795 | 77,703 | 2149.60 | 4,130 | 18,778 | 34 |
| leeHom 1.2.15 | 36,086,984 | 78,181 | 2161.76 | 335 | 906 | 0 |
| leeHom 1.3.1 | 36,086,965 | 78,200 | 2162.28 | 335 | 906 | 0 |
| PEAR default | 36,012,745 | 78,375 | 2171.56 | 452 | 74,834 | 0 |
| PEAR strict | 36,085,865 | 78,607 | 2173.55 | 746 | 1,188 | 0 |
| VSEARCH | 36,083,154 | 78,394 | 2167.59 | 4,858 | 0 | 14,646 |
| AR2 no-trim | 36,081,472 | 77,992 | 2156.48 | 6,942 | 0 | 74,194 |
| AR2 Q20 | 35,921,021 | 74,313 | 2064.16 | 6,175 | 164,897 | 72,774 |
| NGmerge | 36,074,941 | 77,942 | 2155.09 | 13,523 | 0 | 295,118 |
| AR3 untrimmed | 36,079,783 | 79,681 | 2203.18 | 6,942 | 0 | 74,194 |
| AR3 default | 35,748,941 | 69,902 | 1951.53 | 303 | 347,260 | 194 |
| fastp | 36,077,368 | 79,150 | 2188.55 | 8,940 | 948 | 15,580 |
| fastp correction | 36,077,368 | 79,150 | 2188.55 | 8,940 | 948 | 15,580 |
| AR3 Mott 0.05 | 35,771,779 | 69,973 | 1952.01 | 4,939 | 319,715 | 65,639 |
| AR3 additive | 33,102,696 | 20,354 | 614.50 | 6 | 3,043,350 | 65 |
| AR3 Mott 0.01 | 33,032,339 | 20,359 | 615.95 | 74 | 3,113,148 | 27,219 |
| FLASH2 | 36,070,473 | 80,352 | 2221.73 | 15,581 | 0 | 6,314,146 |
| BBMerge strict + ecct | 36,044,541 | 78,227 | 2162.97 | 43,638 | 0 | 31,987,874 |
| BBMerge strict | 36,028,721 | 77,724 | 2149.07 | 59,961 | 0 | 39,539,446 |

**Where the choice matters.** Compared with AR3 Mott 0.01, fqdup
omitted 2,130,095 fewer positions and had 324 fewer wrong-only
positions. AR3 Mott 0.01 produced fewer correct-length fragments
with substitutions, but 9,830 merges had the wrong length. Compared
with leeHom 1.3.1, fqdup omitted 982,147 more positions and had 58,165
fewer wrong-only positions. If retaining both ends matters, consider
both counts alongside terminal damage profiles.

**Placement rules.** A correct-length merge maps directly to the target.
A false or wrong-length merge receives no coordinate credit. For
unmerged reads the scorer uses reported spans or a unique occurrence in
the original mate. For the two correction profiles with fixed starts,
it uses the known start rather than choosing a placement by agreement
with truth. Ambiguous placement excluded nine AR3 Mott 0.01 pairs from
coordinate scoring and none for the other profiles. The fragment counts
still include those pairs.

## Library effects

Holdout M used new simulated molecules from nine artificial references
and four fresh random seeds. Each library contained 100,000 pairs of
151-base reads. Three simulated double-stranded libraries (DS) and one
single-stranded library (SS) varied in duplicate rate, damage and uracil
removal. The table shows fqdup results. The last two columns give changes
from the control, with negative values indicating fewer positions.

| Library | Preparation | Targets | Exact | Missed | Wrong only | Omitted | Δ wrong only | Δ omitted |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| M-L1 | DS, untreated | 90,317 | 87,495 | 672 | 4,410 | 45,369 | −103 | −1,440 |
| M-L2 | DS, partial UDG | 90,416 | 86,637 | 742 | 6,340 | 415,903 | −147 | −15,070 |
| M-L3 | SS, untreated | 90,152 | 86,977 | 815 | 5,943 | 491,771 | +6 | −70,684 |
| M-L4 | DS, untreated | 90,767 | 88,271 | 736 | 3,342 | 30,010 | −61 | −2,291 |

Against the earlier fqdup control, the current merger recovered **one**
additional exact fragment. Most of the gain came from unmerged sequence.
It omitted 89,485 fewer positions and had 305 fewer wrong-only positions.
L3 accounted for 70,684 fewer omissions but had six more wrong-only
positions. Its wrong-only rate fell because coverage increased.

This was a new draw from familiar simulation profiles. The model and
settings were fixed before generation. The simulator checks covered
120.8 million input bases and found no coordinate or truth-base mismatches.
There were no simulated indels. Copies within a library can be related.
On a separate [repeat-rich development panel](../benchmarks/merge/holdout-m/dev/paired.tsv)
of 400,000 pairs, the same merger made 5,757 false joins and 2,661
wrong-length merges. The zero counts on
holdout M should not be extrapolated to repetitive libraries.

## Speed and memory

We timed the first 10 million pairs from each of two real Ellesmere
libraries, first as plain FASTQ and again as gzip level 1 input. Both programs
wrote plain FASTQ on the same host with 16 physical cores and RAM-backed
scratch. The adapter sequences were known. AR3 ran with 16 threads,
minimum overlap and merge threshold 11, mismatch rate 0.08, poly-X
trimming off and Mott rate 0.01.

Times are median seconds after warm-up, with the three-run range in
parentheses. The percentage is elapsed time saved relative to AR3.
Memory is the separately sampled peak proportional set size (PSS) of
the process tree in MiB.

| Input | fqdup (s) | AR3 (s) | Time saved | fqdup MiB | AR3 MiB |
|---|---:|---:|---:|---:|---:|
| DS, plain | 5.20 (5.05–6.50) | 6.44 (6.35–6.65) | 19.3% | 154.0 | 83.6 |
| SS, plain | 5.44 (5.25–5.46) | 6.45 (6.30–6.49) | 15.7% | 149.3 | 75.2 |
| DS, gzip | 7.25 (7.18–7.31) | 8.41 (8.39–8.79) | 13.8% | 163.6 | 80.3 |
| SS, gzip | 7.45 (7.15–7.73) | 8.33 (8.17–8.93) | 10.6% | 160.0 | 73.8 |

fqdup had a shorter median in each comparison and used roughly twice
the process memory. The plain DS timing ranges overlap. PSS excludes
unmapped scratch files, so it understates the total RAM needed on tmpfs.
Real reads have no known target sequences here. These timings cannot
establish accuracy or rank the other programs by speed.

## Programs and settings

All profiles received the same pairs. The tools differ in what they
clip, trim and discard. For example, fqdup applies Mott trimming to
unmerged mates, while AR3 Mott 0.01 can also shorten a merged fragment.
PEAR and FLASH2 received no adapter sequence. Compare a program and
its settings together.

| Program | Version | Profiles in the tables |
|---|---|---|
| fqdup | `57aaa2e94653c07d` and control `d4a7c0195e08f13e` | Balanced Ends, automatic R2 selection on the simulated libraries |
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

The three matched AR3 profiles use a minimum length of one, at most
1,000,000 Ns, overlap and merge thresholds of 11, mismatch rate 0.08
and no pre- or post-trim poly-X filter. The additive profile uses a
merge threshold of 11 and disables both poly-X filters but retains the
default length and N filters. The raw tables call the untrimmed profile
`AR3-speed` and the additive profile `AR3-t29`.

## Check the numbers

The [per-library table](../benchmarks/merge/holdout-m/evidence/scores.tsv)
contains all 84 results. `fqdup56` is the current merger and `fqdup`
is the control. In the [plain](../benchmarks/merge/holdout-m/real/plain.tsv),
[gzip](../benchmarks/merge/holdout-m/real/gzip.tsv) and
[memory](../benchmarks/merge/holdout-m/real/memory.tsv) tables, `bundle`
is the current merger. `scan` is a development build, separate from the
accuracy control.

From the repository root, rebuild the [archived tables](../benchmarks/merge/holdout-m/RESULTS.md)
with Ruby and the CSV library. This compares the aggregates without
rerunning the tools or downloading reads.

```bash
cd benchmarks/merge/holdout-m
ruby tables.rb | diff -u RESULTS.md -
```

The [protocol](../benchmarks/merge/holdout-m/protocol/protocol.md) specifies
the acceptance criteria against the earlier control. The
[tool commands](../benchmarks/merge/holdout-m/protocol/predict),
[channel mappings](../benchmarks/merge/holdout-m/protocol/score-all.rb)
and [scorer](../benchmarks/merge/holdout-m/protocol/score.rb) document
how the counts were obtained. Repeating the original experiment requires
the simulator, quality profiles, pinned tools and input reads.

## Historical comparison on development panel F

This earlier comparison used a previous fqdup build and different simulated
reads. Compare the 20 profiles below only with one another. Of 400,000
pairs, 361,351 had a merge target. Time is the sum of four per-library
medians, including startup. Peak memory is the largest observed RSS.

<!-- begin merge table -->
| Rank | Profile | Exact merges | Missed | False | Wrong-only ppm | Seconds | Peak MiB |
|---|---|---:|---:|---:|---:|---:|---:|
| 1 | fqdup | 349,021 | 3,013 | 0 | 567.24 | 4.252 | 79.3 |
| 2 | SeqPrep | 345,989 | 3,710 | 0 | 2136.37 | 88.922 | 3.4 |
| 3 | leeHom-1.3.1 | 345,759 | 2,912 | 2 | 2150.51 | 2.373 | 186.9 |
| 4 | leeHom-1.2.15 | 345,751 | 2,912 | 2 | 2150.02 | 71.052 | 223.9 |
| 5 | PEAR-default | 345,336 | 2,896 | 252 | 2164.58 | 12.757 | 155.4 |
| 6 | AR2-no-trim | 345,335 | 4,056 | 0 | 2143.57 | 4.262 | 11.2 |
| 7 | vsearch | 345,153 | 3,767 | 0 | 2160.63 | 0.999 | 28.9 |
| 8 | PEAR-strict | 345,125 | 3,344 | 1 | 2167.69 | 12.685 | 155.3 |
| 9 | AR2-Q20 | 344,818 | 4,056 | 0 | 2050.49 | 3.627 | 11.2 |
| 10 | NGmerge | 344,193 | 5,230 | 0 | 2144.23 | 0.910 | 2.6 |
| 11 | AR3-speed | 343,912 | 4,056 | 0 | 2191.83 | 1.007 | 58.7 |
| 12 | fastp | 343,572 | 4,892 | 0 | 2171.46 | 6.011 | 1461.4 |
| 12 | fastp-correction | 343,572 | 4,892 | 0 | 2171.46 | 5.910 | 1463.2 |
| 14 | AR3-default | 343,565 | 2,963 | 3 | 1945.10 | 1.011 | 58.6 |
| 15 | AR3-Mott-0.05 | 343,172 | 4,056 | 0 | 1941.44 | 1.008 | 59.8 |
| 16 | AR3-t29 | 342,132 | 2,963 | 3 | 618.00 | 1.014 | 58.5 |
| 17 | AR3-Mott-0.01 | 339,476 | 4,056 | 0 | 618.96 | 1.003 | 58.6 |
| 18 | FLASH2 | 317,474 | 30,158 | 0 | 2205.91 | 0.850 | 31.2 |
| 19 | BBMerge-strict-ecct | 201,539 | 150,297 | 0 | 2151.27 | 12.126 | 788.4 |
| 20 | BBMerge-strict | 162,512 | 190,861 | 0 | 2137.43 | 10.417 | 252.0 |
<!-- end merge table -->

[Full results](../benchmarks/merge/LEADERBOARD.md) · [Reproduction instructions](../benchmarks/merge/README.md)
