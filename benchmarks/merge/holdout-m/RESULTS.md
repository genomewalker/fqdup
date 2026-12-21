# Holdout M results

The frozen candidate **passed all aggregate requirements** against staged fqdup. The panel contained 400,000 pairs, including 361,652 with a merge target.

## Candidate minus staged fqdup

| Library | Exact | Missed | False | Length errors | Substitutions | Correct only | Wrong only | Conflict | Omitted | Excluded | Adapter bases | Wrong-only ppm |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| M-L1 | 0 | 0 | 0 | 0 | 0 | +1,543 | -103 | 0 | -1,440 | 0 | 0 | -11.53 |
| M-L2 | +1 | -1 | 0 | 0 | 0 | +15,217 | -147 | 0 | -15,070 | 0 | 0 | -18.37 |
| M-L3 | 0 | 0 | 0 | 0 | 0 | +70,678 | +6 | 0 | -70,684 | 0 | 0 | -5.02 |
| M-L4 | 0 | 0 | 0 | 0 | 0 | +2,352 | -61 | 0 | -2,291 | 0 | 0 | -6.90 |
| Combined | +1 | -1 | 0 | 0 | 0 | +89,790 | -305 | 0 | -89,485 | 0 | 0 | -10.14 |

## All profiles ranked by exact merges

Exact requires the full correct sequence and length. Substitution counts are merged fragments with the correct length and at least one base error. A new correct-length merge can add one such fragment without adding an incorrect base across channels.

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

## All output channels, in the same order

A wrong-only position has at least one incorrect observation and no correct copy. The rate uses covered positions as its denominator. Omitted positions have no observation. Ambiguous placements are excluded from coordinate counts. Interpret errors alongside omissions and exclusions. See [settings](protocol/profiles.tsv) for trimming differences.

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

## Real Ellesmere input, 10 million pairs per library

Times are medians of three timed runs after warm-up. Brackets give the observed minimum and maximum. Memory is a separate sampled peak process-tree PSS in MiB. It excludes unmapped scratch files. The gzip label describes the input. All programs write plain FASTQ. Only the candidate and scan use the fqdup algorithm.

| Input | Scan s | Candidate s | AR3 s | Time vs AR3 | Scan MiB | Candidate MiB | AR3 MiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| plain DS | 5.23 [5.04–5.37] | 5.20 [5.05–6.50] | 6.44 [6.35–6.65] | -19.3% | 144.1 | 154.0 | 83.6 |
| plain SS | 5.22 [5.16–5.39] | 5.44 [5.25–5.46] | 6.45 [6.30–6.49] | -15.7% | 160.3 | 149.3 | 75.2 |
| gzip DS | 7.42 [7.41–7.61] | 7.25 [7.18–7.31] | 8.41 [8.39–8.79] | -13.8% | 150.2 | 163.6 | 80.3 |
| gzip SS | 7.61 [6.99–7.64] | 7.45 [7.15–7.73] | 8.33 [8.17–8.93] | -10.6% | 149.3 | 160.0 | 73.8 |

