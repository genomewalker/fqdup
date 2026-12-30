# Paired-end merge benchmarks

[Run fqdup merge](Merge.md) · [How it works](Merge-algorithm.md) · [Per-library counts](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/evidence/scores.tsv)

## Which results apply to my data?

| Question | Comparison | What it measures |
|---|---|---|
| How well did the method generalize? | [Independent holdout M](#independent-holdout-m) | Fragment and base accuracy of `57aaa2e94653c07d` on four simulated libraries held out from development |
| What changed in December? | [Development panel F](#retest-on-27-december-2026) | Exact merges, errors and omissions for `8becc7d63974b7e5` and 19 competitor configurations |
| How long will merging take? | [Real libraries](#real-libraries-10-million-pairs-each) | Time and memory for 10 million pairs with plain or compressed input |
| What does saving evidence for `derep` cost? | [Evidence writer](#computing-support-during-merge) | Time and memory for different ways of recording mate support |

The two simulated panels contain different fragments. A difference in exact counts between panels cannot measure the gain from a software update. [Check the numbers](#check-the-numbers) for a comparison within one panel.

## Retest on 27 December 2026

On development panel F, **fqdup ranked first for exact reconstruction**
with 349,033 exact merges, 3,044 ahead of SeqPrep. It made no false
joins or wrong-length merges. Across all output channels it had the
lowest wrong-only rate at 558.40 per million covered positions.

If you need to preserve fragment ends, look at omissions as well as
exact merges. Each leeHom version omitted only 604 positions compared
with 1,000,593 for fqdup. Both missed 85 fewer targets than fqdup and
made two false joins each. Their wrong-only rates exceeded 2,150 per
million covered positions. PEAR default missed 101 fewer targets than
fqdup and made 252 false joins. The [profile settings](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/profiles.tsv)
show which methods trim ends. See [position accounting](#base-retention-and-error)
for definitions.

We reran all 19 competitor configurations against Balanced Ends
`8becc7d63974b7e5`. The updated package produced identical FASTQ to
`13a0b3cd9bd70204` in all 16 development files. The [run record](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/retest/README.md)
contains the commands, checksums and runtime recovery for leeHom 1.3.1.
The F jobs ran on a busy shared host. Use the separate 10-million-pair
test to compare throughput.

A missed target can still yield two useful mates. Read the
[fragment counts](#fragment-reconstruction) alongside the
[base errors and omissions](#base-errors-and-omissions) to see how much
sequence survived. The [four target outcomes](#fragment-recovery)
sum to 361,351 for every profile on F. False joins come from the
other 38,649 pairs.

<!-- begin retest -->
### Development panel F

Each profile saw 400,000 pairs including 361,351 merge targets. Rank counts exact reconstructions. Wrong-only ppm uses covered positions across all output channels. Omissions and excluded pairs are separate. The time column sums four library medians, each from three runs. RSS is the largest process-tree sample across those runs.

#### Fragment reconstruction

| Profile | Rank | Exact | Missed | False | Length errors | Substitutions |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| fqdup | 1 | 349,033 | 2,997 | 0 | 0 | 9,321 |
| SeqPrep | 2 | 345,989 | 3,710 | 0 | 4 | 11,648 |
| leeHom-1.3.1 | 3 | 345,759 | 2,912 | 2 | 0 | 12,680 |
| leeHom-1.2.15 | 4 | 345,740 | 2,912 | 2 | 0 | 12,699 |
| PEAR-default | 5 | 345,336 | 2,896 | 252 | 17 | 13,102 |
| AR2-no-trim | 6 | 345,335 | 4,056 | 0 | 0 | 11,960 |
| vsearch | 7 | 345,153 | 3,767 | 0 | 0 | 12,431 |
| PEAR-strict | 8 | 345,125 | 3,344 | 1 | 3 | 12,879 |
| AR2-Q20 | 9 | 344,818 | 4,056 | 0 | 921 | 11,556 |
| NGmerge | 10 | 344,193 | 5,230 | 0 | 0 | 11,928 |
| AR3-speed | 11 | 343,912 | 4,056 | 0 | 0 | 13,383 |
| fastp | 12 | 343,572 | 4,892 | 0 | 0 | 12,887 |
| fastp-correction | 12 | 343,572 | 4,892 | 0 | 0 | 12,887 |
| AR3-default | 14 | 343,565 | 2,963 | 3 | 2,312 | 12,511 |
| AR3-Mott-0.05 | 15 | 343,172 | 4,056 | 0 | 2,205 | 11,918 |
| AR3-t29 | 16 | 342,132 | 2,963 | 3 | 8,042 | 8,214 |
| AR3-Mott-0.01 | 17 | 339,476 | 4,056 | 0 | 9,833 | 7,986 |
| FLASH2 | 18 | 317,474 | 30,158 | 0 | 0 | 13,719 |
| BBMerge-strict-ecct | 19 | 201,539 | 150,297 | 0 | 0 | 9,515 |
| BBMerge-strict | 20 | 162,512 | 190,861 | 0 | 0 | 7,978 |

#### Base errors and omissions

| Profile | Wrong-only ppm | Omitted | Adapter bases | Excluded pairs |
| --- | ---: | ---: | ---: | ---: |
| fqdup | 558.40 | 1,000,593 | 0 | 0 |
| SeqPrep | 2136.37 | 16,095 | 124 | 0 |
| leeHom-1.3.1 | 2150.51 | 604 | 0 | 0 |
| leeHom-1.2.15 | 2151.34 | 604 | 0 | 0 |
| PEAR-default | 2164.58 | 81,178 | 0 | 0 |
| AR2-no-trim | 2143.57 | 0 | 64,266 | 0 |
| vsearch | 2160.63 | 0 | 14,138 | 0 |
| PEAR-strict | 2167.69 | 1,175 | 0 | 0 |
| AR2-Q20 | 2050.49 | 163,652 | 63,548 | 0 |
| NGmerge | 2144.23 | 0 | 282,756 | 0 |
| AR3-speed | 2191.83 | 0 | 64,266 | 0 |
| fastp | 2171.46 | 749 | 13,743 | 0 |
| fastp-correction | 2171.46 | 749 | 13,743 | 0 |
| AR3-default | 1945.10 | 339,889 | 0 | 0 |
| AR3-Mott-0.05 | 1941.44 | 319,289 | 57,047 | 0 |
| AR3-t29 | 618.00 | 3,067,983 | 0 | 0 |
| AR3-Mott-0.01 | 618.96 | 3,135,348 | 23,747 | 4 |
| FLASH2 | 2205.91 | 0 | 6,206,398 | 0 |
| BBMerge-strict-ecct | 2151.27 | 0 | 31,779,458 | 0 |
| BBMerge-strict | 2137.43 | 0 | 39,334,472 | 0 |

#### Time and memory on panel F

| Profile | Seconds | RSS MiB |
| --- | ---: | ---: |
| fqdup | 4.14 | 88 |
| SeqPrep | 89.67 | 4 |
| leeHom-1.3.1 | 6.08 | 179 |
| leeHom-1.2.15 | 66.66 | 224 |
| PEAR-default | 9.64 | 156 |
| AR2-no-trim | 4.01 | 12 |
| vsearch | 1.24 | 29 |
| PEAR-strict | 9.15 | 156 |
| AR2-Q20 | 4.13 | 12 |
| NGmerge | 0.75 | 3 |
| AR3-speed | 1.11 | 61 |
| fastp | 21.06 | 1460 |
| fastp-correction | 16.53 | 1461 |
| AR3-default | 1.06 | 65 |
| AR3-Mott-0.05 | 1.22 | 63 |
| AR3-t29 | 1.06 | 63 |
| AR3-Mott-0.01 | 1.33 | 62 |
| FLASH2 | 0.82 | 32 |
| BBMerge-strict-ecct | 11.35 | 803 |
| BBMerge-strict | 8.00 | 254 |

### Real libraries, 10 million pairs each

Each cell shows median wall seconds (range) and peak sampled proportional memory in MiB. Each program wrote plain FASTQ. A warm-up precedes three measured runs. The last column measures the added elapsed time for saving mate support relative to default fqdup.

| Input | fqdup | AR3 Mott 0.01 | Previous fqdup | fqdup with evidence | Extra time |
| --- | ---: | ---: | ---: | ---: | ---: |
| ds plain | 4.30 (4.27–4.46) / 138 | 5.01 (5.00–5.08) / 94 | 4.14 (4.08–4.37) / 145 | 10.46 (10.24–10.63) / 148 | +6.16 s |
| ss plain | 4.60 (4.59–4.62) / 152 | 4.95 (4.93–5.09) / 83 | 4.71 (4.62–4.90) / 164 | 10.31 (10.21–10.33) / 162 | +5.72 s |
| ds gzip | 5.90 (4.99–5.97) / 147 | 5.43 (5.23–5.62) / 80 | 5.91 (5.89–6.02) / 136 | 11.39 (11.13–12.09) / 145 | +5.49 s |
| ss gzip | 5.75 (5.66–5.79) / 146 | 5.53 (5.48–5.57) / 74 | 6.21 (5.94–6.25) / 164 | 11.11 (10.81–11.85) / 161 | +5.36 s |
<!-- end retest -->

In the real-library table, the slash separates elapsed seconds from
peak memory. Extra time uses unrounded medians. For example, on plain
SS input the difference is 10.31109 − 4.59535 = 5.71574 seconds,
which rounds to 5.72 seconds.

On 16 physical cores, default fqdup finished 0.71 s sooner on plain
double-stranded (DS) input and 0.35 s sooner on plain single-stranded
(SS) input. AR3 finished 0.47 s sooner on gzipped DS and 0.22 s sooner
on gzipped SS. AR3 used less proportional memory in all four cases.
These comparisons cover AR3 Mott 0.01 and fqdup on the same host with
uncompressed output. The other programs were timed only on panel F in
this retest.

The new default ranged from 0.46 s faster to 0.16 s slower than the
previous package. With three repeats, small differences are uncertain.
All four FASTQ channels matched across packages, input encodings and
evidence settings. The serial `--derep-evidence` pass added 5.36–6.16 s
and wrote 529 MB for DS and 416 MB for SS. The release uses the
[parallel writer](#parallel-mate-evidence-writer) measured separately below.

### Parallel mate evidence writer

For `--derep-evidence` in the release package `fdffacffdcebf36f`, use
the **Parallel** column below. On 10 million pairs, saving evidence
added 1.35–1.53 s to the default merge. Compared with the serial writer,
the parallel writer reduced total elapsed time by 31–42%.
The four FASTQ files matched the previous retest.
The serial and parallel writers produced identical evidence files for
both libraries with plain and gzip input.

<!-- begin writer -->
| Library | Default (s) | Serial (s) | Parallel (s) | Saved (s) | PSS MiB, default / serial / parallel |
| --- | ---: | ---: | ---: | ---: | ---: |
| ds plain | 5.44 | 11.65 | 6.78 | 4.87 | 155 / 153 / 215 |
| ss plain | 5.37 | 10.75 | 6.85 | 3.89 | 162 / 163 / 206 |
| ds gzip | 7.50 | 14.94 | 9.03 | 5.91 | 153 / 151 / 200 |
| ss gzip | 7.94 | 13.51 | 9.34 | 4.16 | 164 / 157 / 208 |
<!-- end writer -->

Each time is the median of three runs after a warm-up. Saved seconds
are the serial median minus the parallel median, calculated before rounding.
PSS is the peak sampled proportional memory use across the processes,
excluding RAM-backed scratch. The parallel writer used 43–62 MiB more
than the serial writer.

This follow-up used 16 physical cores on one shared node. We rotated
the three commands within each input. Compare times within a row
because node load differed from the earlier AR3 comparison. Default
and parallel used package `fdffacffdcebf36f`. Serial used
`8becc7d63974b7e5`. The [reproduction files](https://github.com/genomewalker/fqdup/tree/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/retest/writer)
include all 48 runs, the output checksums and the table generator.

### Computing support during merge

We kept the parallel writer. An experimental writer scored both mates
during assembly and saved a journal for corrections and late joins.
It avoided rereading the raw mates but still had to check the final
merged FASTQ. The FASTQ and evidence bytes matched the archived outputs.

| Library | Default (s) | Replay (s) | Inline (s) | CPU s | PSS MiB | Scratch GiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| ds plain | 5.26 | 6.99 | 7.08 | 61.6 / 60.5 | 194 / 152 | 3.33 / 4.47 |
| ss plain | 5.67 | 6.88 | 7.21 | 64.6 / 63.2 | 224 / 153 | 2.78 / 3.69 |
| ds gzip | 7.53 | 9.37 | 9.50 | 81.4 / 79.3 | 218 / 155 | 4.66 / 5.80 |
| ss gzip | 6.82 | 8.10 | 8.19 | 76.6 / 73.6 | 228 / 142 | 4.13 / 5.04 |

Paired values show parallel replay / inline. Each row uses the same
16 physical cores for all three commands, with a warm-up and three
timed runs per command. Times are medians. PSS and scratch are sampled
maxima. Replay used package `fdffacffdcebf36f`. Default and inline
used experimental package `4e54a35f8fc4757f`.

Inline reduced CPU time and process memory in every row. It used
roughly one GiB more temporary storage per 10 million pairs. That
space also consumes memory on tmpfs. Inline took 0.09–0.33 s longer than replay
at the median in all four comparisons. Three runs on a shared node give
little precision for differences this small. See the
[measurements and method](https://github.com/genomewalker/fqdup/tree/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/retest/inline).

## Independent holdout M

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

The holdout scores refer to `57aaa2e94653c07d`. The December retest
used a later package on panel F. Keep the two panels separate when
comparing exact counts because they contain different molecules.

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
the four target outcomes. The two fqdup rows distinguish the tested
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

A program can remove both correct and incorrect calls by trimming
a low-quality tail. To see the cost, follow each molecule position
observed in the input through the merged fragments, surviving mates and
singletons. Count a position once per pair even when both mates cover it.
For example, if one surviving mate has the correct base and the other
has a substitution at the same position, the scorer records one mixed
position.

* **Correct only** and **wrong only** mean that every retained copy is
  correct or every copy is incorrect, respectively.
* **Mixed** means that at least one correct and one incorrect copy survive.
* **Omitted** means the scorer credits no copy at a molecule position.
  This includes positions absent from all outputs and every input molecule
  position in a false or wrong-length merge, even if some bases survive.
* **Adapter** counts retained non-molecule bases in unmerged outputs.
  These bases have no molecule coordinate.

With $\mathrm{C}$ correct-only, $\mathrm{W}$ wrong-only and $\mathrm{M}$ mixed positions, the rate
per million covered positions is

$$
\mathrm{\mathrm{wrong\text{-}only\ ppm}=10^6 \times \frac{W}{C+W+M}.}
$$

For fqdup the denominator is 35,163,290 + 20,035 + 28 = 35,183,353
covered positions. The 983,053 omitted positions contribute to neither
the numerator nor the denominator. This is why a low rate alone cannot
tell you how much usable sequence survived. Rows follow the fragment ranking.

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
with substitutions, but 9,830 merges had the wrong length. Those merges
contribute to the omission count. The table cannot tell us how much of
the gap comes from trimming alone.

Compared with leeHom 1.3.1, fqdup omitted 982,147 more positions and had 58,165
fewer wrong-only positions. If retaining both ends matters, consider
both counts alongside terminal damage profiles.

**Placement rules.** A correct-length merge maps directly to the target.
For a false or wrong-length merge the scorer leaves every input molecule
position for that pair uncovered. Those positions count as omissions.
For unmerged reads the scorer uses reported spans or a unique occurrence in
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

The candidate recovered one additional exact fragment compared with the
control. The larger change was in base retention. Across all four
libraries it omitted 89,485 fewer positions and had 305 fewer wrong-only
positions. M-L3 accounted for 70,684 of the recovered positions.
Its wrong-only count rose from 5,937 to 5,943, yet its rate fell from
695.81 to 690.79 per million because more positions had coverage.

This was a new draw from familiar simulation profiles. The model and
settings were fixed before generation. The simulator checks covered
120.8 million input bases and found no coordinate or truth-base mismatches.
There were no simulated indels. Copies within a library can be related.
On a separate [repeat-rich development panel](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/dev/paired.tsv)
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

In this earlier experiment, fqdup had the shorter median time in all
four comparisons and used roughly twice the process memory. The plain
DS timing ranges overlap. In the [December retest](#real-libraries-10-million-pairs-each),
AR3 was faster on gzip input. Use the rows closest to your input format
and measure your own libraries before allocating compute time.

PSS excludes unmapped scratch files, so it understates the total RAM
needed on tmpfs. The real reads have no known target sequences here.
These timings cannot establish accuracy or rank the other programs by speed.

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

The [per-library table](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/evidence/scores.tsv)
contains all 84 results. `fqdup56` is the holdout candidate and `fqdup`
is the control. In the [plain](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/real/plain.tsv),
[gzip](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/real/gzip.tsv) and
[memory](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/real/memory.tsv) tables, `bundle`
is the holdout build. `scan` is a development build, separate from the
accuracy control.

From the repository root, rebuild the [archived tables](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/RESULTS.md)
with Ruby and the CSV library. This compares the aggregates without
rerunning the tools or downloading reads.

```bash
cd benchmarks/merge/holdout-m
ruby tables.rb | diff -u RESULTS.md -
```

An empty diff means the regenerated tables match the archive.

The [protocol](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/protocol/protocol.md) specifies
the acceptance criteria against the earlier control. The
[tool commands](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/protocol/predict),
[channel mappings](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/protocol/score-all.rb)
and [scorer](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/holdout-m/protocol/score.rb) document
how the counts were obtained. Repeating the original experiment requires
the simulator, quality profiles, pinned tools and input reads.

## Historical comparison on development panel F

The December retest reused these four F libraries. The independent
holdout M used different simulated reads. Here the earlier fqdup build
`d4a7c0195e08f13e` recovered 349,021 fragments exactly, 12 fewer than
in the retest. The [run record](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/retest/README.md)
also documents an 11-fragment difference for leeHom 1.2.15, which ran
without a fixed seed.

Of 400,000 pairs, 361,351 had a merge target. Time sums four per-library
medians including startup. Peak memory is the largest observed RSS.
Compare timings within this table because host load varied between runs.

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

[Full results](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/LEADERBOARD.md) · [Reproduction instructions](https://github.com/genomewalker/fqdup/blob/8a46438aff7d05661bf9e7898436040dc3aa99c8/benchmarks/merge/README.md)
