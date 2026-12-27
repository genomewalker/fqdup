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
