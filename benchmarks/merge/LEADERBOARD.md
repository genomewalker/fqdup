# Merge leaderboard • 18 December 2026

[Methods and limitations](../../wiki/Merge-benchmarks.md) · [Reproduce](README.md)

## All methods on the F panel

Four libraries of 100,000 simulated pairs each. 361,351 pairs had a merge target.
Rank uses exact fragment sequence and length. Equal counts share rank. Time ranks use the same four libraries.

| Rank | Profile | Exact | Missed | False | Length error | Substitution | Time rank | Seconds | Peak MiB |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | fqdup | 349,021 | 3,013 | 0 | 0 | 9,317 | 11 | 4.252 | 79.3 |
| 2 | SeqPrep | 345,989 | 3,710 | 0 | 4 | 11,648 | 20 | 88.922 | 3.4 |
| 3 | leeHom-1.3.1 | 345,759 | 2,912 | 2 | 0 | 12,680 | 9 | 2.373 | 186.9 |
| 4 | leeHom-1.2.15 | 345,751 | 2,912 | 2 | 0 | 12,688 | 19 | 71.052 | 223.9 |
| 5 | PEAR-default | 345,336 | 2,896 | 252 | 17 | 13,102 | 18 | 12.757 | 155.4 |
| 6 | AR2-no-trim | 345,335 | 4,056 | 0 | 0 | 11,960 | 12 | 4.262 | 11.2 |
| 7 | vsearch | 345,153 | 3,767 | 0 | 0 | 12,431 | 3 | 0.999 | 28.9 |
| 8 | PEAR-strict | 345,125 | 3,344 | 1 | 3 | 12,879 | 17 | 12.685 | 155.3 |
| 9 | AR2-Q20 | 344,818 | 4,056 | 0 | 921 | 11,556 | 10 | 3.627 | 11.2 |
| 10 | NGmerge | 344,193 | 5,230 | 0 | 0 | 11,928 | 2 | 0.910 | 2.6 |
| 11 | AR3-speed | 343,912 | 4,056 | 0 | 0 | 13,383 | 5 | 1.007 | 58.7 |
| 12 | fastp | 343,572 | 4,892 | 0 | 0 | 12,887 | 14 | 6.011 | 1461.4 |
| 12 | fastp-correction | 343,572 | 4,892 | 0 | 0 | 12,887 | 13 | 5.910 | 1463.2 |
| 14 | AR3-default | 343,565 | 2,963 | 3 | 2,312 | 12,511 | 7 | 1.011 | 58.6 |
| 15 | AR3-Mott-0.05 | 343,172 | 4,056 | 0 | 2,205 | 11,918 | 6 | 1.008 | 59.8 |
| 16 | AR3-t29 | 342,132 | 2,963 | 3 | 8,042 | 8,214 | 8 | 1.014 | 58.5 |
| 17 | AR3-Mott-0.01 | 339,476 | 4,056 | 0 | 9,833 | 7,986 | 4 | 1.003 | 58.6 |
| 18 | FLASH2 | 317,474 | 30,158 | 0 | 0 | 13,719 | 1 | 0.850 | 31.2 |
| 19 | BBMerge-strict-ecct | 201,539 | 150,297 | 0 | 0 | 9,515 | 16 | 12.126 | 788.4 |
| 20 | BBMerge-strict | 162,512 | 190,861 | 0 | 0 | 7,978 | 15 | 10.417 | 252.0 |

Seconds sum the per-library medians of three runs. Peak RSS is the largest sample across 12 runs. Each run includes program startup and output.

### Coverage across merged reads, surviving pairs and singletons

Rows stay in exact-merge order. Read wrong-only rates alongside omissions and excluded pairs. Adapter bases count retained non-molecular bases in unmerged reads.

| Profile | Wrong-only ppm | Correct only | Wrong only | Conflicting | Omitted | Adapter bases | Excluded pairs |
|---|---:|---:|---:|---:|---:|---:|---:|
| fqdup | 567.24 | 35,247,187 | 20,005 | 22 | 1,080,558 | 0 | 0 |
| SeqPrep | 2136.37 | 36,249,785 | 77,618 | 4,274 | 16,095 | 124 | 0 |
| leeHom-1.3.1 | 2150.51 | 36,268,646 | 78,165 | 357 | 604 | 0 | 0 |
| leeHom-1.2.15 | 2150.02 | 36,268,664 | 78,147 | 357 | 604 | 0 | 0 |
| PEAR-default | 2164.58 | 36,187,623 | 78,502 | 469 | 81,178 | 0 | 0 |
| AR2-no-trim | 2143.57 | 36,263,098 | 77,914 | 6,760 | 0 | 64,266 | 0 |
| vsearch | 2160.63 | 36,264,300 | 78,534 | 4,938 | 0 | 14,138 | 0 |
| PEAR-strict | 2167.69 | 36,267,039 | 78,788 | 770 | 1,175 | 0 | 0 |
| AR2-Q20 | 2050.49 | 36,103,826 | 74,195 | 6,099 | 163,652 | 63,548 | 0 |
| NGmerge | 2144.23 | 36,256,387 | 77,938 | 13,447 | 0 | 282,756 | 0 |
| AR3-speed | 2191.83 | 36,261,344 | 79,668 | 6,760 | 0 | 64,266 | 0 |
| fastp | 2171.46 | 36,259,559 | 78,926 | 8,538 | 749 | 13,743 | 0 |
| fastp-correction | 2171.46 | 36,259,559 | 78,926 | 8,538 | 749 | 13,743 | 0 |
| AR3-default | 1945.10 | 35,937,548 | 70,039 | 296 | 339,889 | 0 | 0 |
| AR3-Mott-0.05 | 1941.44 | 35,953,577 | 69,947 | 4,959 | 319,289 | 57,047 | 0 |
| AR3-t29 | 618.00 | 33,259,220 | 20,567 | 2 | 3,067,983 | 0 | 0 |
| AR3-Mott-0.01 | 618.96 | 33,191,626 | 20,557 | 60 | 3,135,348 | 23,747 | 4 |
| FLASH2 | 2205.91 | 36,252,106 | 80,180 | 15,486 | 0 | 6,206,398 | 0 |
| BBMerge-strict-ecct | 2151.27 | 36,225,789 | 78,194 | 43,789 | 0 | 31,779,458 | 0 |
| BBMerge-strict | 2137.43 | 36,209,413 | 77,691 | 60,668 | 0 | 39,334,472 | 0 |

### Run profiles

Only some programs trim by quality. A sequence setting uses the supplied adapter. Assembly-only methods infer overlap without a supplied adapter.

| Profile | Version | Quality trimming | Adapter handling |
|---|---|---|---|
| fqdup | d4a7c0195e08f13e | Mott 0.01 + end model, mates | sequence |
| SeqPrep | 1.3.2 | off | sequence |
| leeHom-1.3.1 | 1.3.1 | off | sequence |
| leeHom-1.2.15 | 1.2.15 | off | sequence |
| PEAR-default | 0.9.6 | off | assembly |
| AR2-no-trim | 2.3.4 | off | sequence |
| vsearch | 2.29.1 | off | staggered |
| PEAR-strict | 0.9.6 | off | assembly |
| AR2-Q20 | 2.3.4 | Q20 | sequence |
| NGmerge | 0.3 | off | dovetail |
| AR3-speed | 3.0.2 | off | sequence |
| fastp | 1.1.0 | off | sequence |
| fastp-correction | 1.1.0 | off | sequence |
| AR3-default | 3.0.2 | Mott 0.05, default filters | sequence |
| AR3-Mott-0.05 | 3.0.2 | Mott 0.05 | sequence |
| AR3-t29 | 3.0.2 | Mott 0.01, additive | sequence |
| AR3-Mott-0.01 | 3.0.2 | Mott 0.01 | sequence |
| FLASH2 | 2.2.00 | off | assembly |
| BBMerge-strict-ecct | 39.26 | off | overlap check |
| BBMerge-strict | 39.26 | off | overlap check |

## Elapsed time • real paired FASTQ

Sorted by median wall time within each library. Peaks are maxima across three runs.

### Double-stranded • 10,000,000 pairs

| Tool | Seconds (range) ↓ | M pairs/s ↑ | RSS (MiB) ↓ | Work space (GiB) ↓ | Merged |
|---|---:|---:|---:|---:|---:|
| AR3 | 6.49 (6.05–6.53) | 1.54 | 79 | 1.99 | 89.38% |
| fqdup | 7.60 (7.57–7.61) | 1.31 | 104 | 5.92 | 93.39% |
| leeHom | 42.21 (40.15–44.44) | 0.24 | 175 | 1.75 | 91.53% |

### Single-stranded • 26,436,806 pairs

| Tool | Seconds (range) ↓ | M pairs/s ↑ | RSS (MiB) ↓ | Work space (GiB) ↓ | Merged |
|---|---:|---:|---:|---:|---:|
| AR3 | 16.49 (16.37–16.50) | 1.60 | 80 | 4.12 | 78.09% |
| fqdup | 22.24 (22.19–22.33) | 1.19 | 240 | 14.58 | 79.28% |
| leeHom | 100.86 (97.97–104.58) | 0.26 | 171 | 5.45 | 79.38% |

