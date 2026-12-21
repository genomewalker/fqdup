# fqdup

Merge paired-end ancient DNA reads, profile terminal damage and deduplicate
fragments with damage-aware hashing and PCR error correction.

## Merge a paired library

```bash
fqdup merge --check
fqdup merge -1 library_R1.fastq.gz -2 library_R2.fastq.gz -o new_library
```

Run once per library with synchronized mates. Choose a new output directory.
Use `new_library/merged.fq` for reconstructed fragments. Keep `r1.fq`,
`r2.fq` and `orphan.fq` if longer fragments matter to your analysis.
Selecting only merged reads favors molecules short enough to overlap.

[Installation](#installation) · [Merge guide](wiki/Merge.md) ·
[Algorithm](wiki/Merge-algorithm.md) · [All 21 benchmark profiles](wiki/Merge-benchmarks.md)

## Merge benchmarks

Balanced Ends `13a0b3cd9bd70204` · [Scoring and results](wiki/Merge-benchmarks.md) · [Reproduce the tables](benchmarks/merge/README.md)

On four simulated ancient DNA libraries, **fqdup recovered 349,380 of
361,652 target fragments exactly**. It had the highest exact count and
the lowest rate of positions with only incorrect copies across all output
files. PEAR and leeHom missed fewer targets. The table shows selected
profiles from the [full comparison of 11 programs](wiki/Merge-benchmarks.md).

| Profile | Exact fragments | Missed targets | False joins | Omitted positions | Wrong-only per million covered |
|---|---:|---:|---:|---:|---:|
| **fqdup** | **349,380** | 2,965 | 0 | 983,053 | **569.45** |
| SeqPrep | 346,372 | 3,633 | 0 | 18,778 | 2,149.60 |
| leeHom 1.3.1 | 346,254 | 2,805 | 3 | 906 | 2,162.28 |
| PEAR default | 345,989 | 2,789 | 235 | 74,834 | 2,171.56 |
| AdapterRemoval 3 default | 344,090 | 2,871 | 3 | 347,260 | 1,951.53 |
| AdapterRemoval 3 Mott 0.01 | 339,845 | 4,028 | 0 | 3,113,148 | 615.95 |

On 10 million real double-stranded pairs with uncompressed input, median
wall time was **5.20 s for fqdup and 6.44 s for AdapterRemoval 3 Mott 0.01**.
Sampled peak process-tree PSS was 154 and 84 MiB, respectively. The
[real-data tests](wiki/Merge-benchmarks.md#speed-and-memory) also cover
gzip input and a single-stranded library. They measure performance only.

## How it works

**Paired input.** `fqdup merge` places R1 against reverse-complemented
R2 before quality trimming. It clips read-through adapters, builds a
consensus for accepted overlaps and checks uncertain calls against other
reads in the library. Short matches need stronger evidence because they
occur more often by chance.

For unmerged mates, Balanced Ends first finds a high-quality interval.
It then estimates the error cost of retaining more sequence at each 3′ end.
The final adjustment keeps more paired sequence across the library or
falls back to the original endpoints. The [method](wiki/Merge-algorithm.md)
explains the overlap odds, the trimming score and the shared error budget.

**After merging.** Sort the reconstructed fragments by ID before
deduplication. `merge` keeps duplicate observations as separate records.

**0. `fqdup profile` (optional diagnostic)**: standalone multi-threaded damage
profiler. Scans the input reads and reports d_max, lambda, background rate, and
per-position C→T/G→A frequencies. Classifies the library as double-stranded or
single-stranded via a 7-model BIC competition before fitting. Run this before the
full pipeline to confirm that `--damage collapse` is warranted, check the mask
threshold, or obtain parameters for manual `--damage-dmax`/`--damage-lambda`
overrides. It does not modify reads. When adapter stubs are detected it reports
the fraction of reads affected (e.g. `5'=CTCTTC (1.2% of reads)`).

**0a. `fqdup trim` (optional pre-processing, DS libraries only)**: remove adapter
stubs that end up at the start of ultra-short collapsed reads that have read into
the ligation junction. fastp trims the 3′ adapter but doesn't catch these on the
5′ end. Uses hexamer frequency analysis on the first `--scan-reads` reads;
single-pass — the scan buffer is replayed into the clip pipeline with no second
file open. Run when `fqdup profile` reports adapter stubs at > ~0.5% of reads.

**DS libraries only.** Single-stranded (SS) libraries prepared with the
CircLigase protocol (Gansauge & Meyer) ligate only a 3′ adapter; the 5′ end of
every molecule is native ancient DNA with no P5 ligation junction. No `CTCTTC`
stub can form. `fqdup profile` will not detect 5′ stubs in SS data; skip
`fqdup trim` for SS libraries.

**1. Sort** the merged FASTQ by read ID with `fqdup sort`.

**2. Deduplicate** with `fqdup derep`. Choose plain deduplication, automatic
extension grouping (`--extend`), or grouping with precomputed extensions
(`--extended FILE`). Extensions can help match copies trimmed to different
lengths. The program retains the longest original for each matching extension.
Three mechanisms:

- **PCR error correction (Phase 3, default: on).** A pigeonhole Hamming
  search finds low-count clusters that differ from a high-count cluster by one
  or two interior substitutions (H≤2). An empirical posterior-odds model scores
  each candidate edge using cross-bundle recurrence; reads are absorbed only when
  the evidence favours PCR error over a real variant.
  C↔T and G↔A mismatches are never absorbed; they are indistinguishable from
  damage signal and are always kept.

- **Damage variant collapsing (default: off).** When enabled with `--damage collapse`,
  terminal positions where the observed C→T or G→A rate exceeds a threshold are
  replaced with a neutral byte before hashing. Reads that differ only by
  deamination collapse into the same cluster. Library type is detected
  automatically via a 7-model BIC competition; override with
  `--library-type ds|ss`.

- **Phase B3: damage-aware H>2 merge (default: on when `--damage collapse/report`).** For
  libraries with d_max ≥ 0.25, PCR copies of the same ancient molecule can
  accumulate 3–5 deamination events at positions just outside the mask zone,
  placing them beyond Phase 3's H≤2 reach. Phase B3 normalizes damage-probable
  interior positions (T→C / A→G), hashes the result, and gates candidate pairs
  by a composite key combining the damage-normalized interior hash with the
  `bundle_key` locus anchor (`start_kmer ⊕ end_kmer`). Only reads sharing
  both the same genomic locus **and** the same normalized interior are compared.
  Within each bucket, all mismatches must be deamination-consistent and pass a
  count-ratio LRT before absorption. See [[Damage-Aware-Deduplication]] for
  details.

  **Leave this off if you plan to run metaDMG or mapDamage on the fqdup output.**
  Here is why. Say one molecule was sequenced 5 times and 3 of those reads
  picked up a C→T at position 1:

  ```
  read_1  TGCATGA...   <- deaminated at pos 1
  read_2  CGCATGA...   <- undamaged
  read_3  TGCATGA...   <- deaminated at pos 1
  read_4  CGCATGA...   <- undamaged
  read_5  TGCATGA...   <- deaminated at pos 1
  ```

  Without `--damage collapse`, all 5 reads are passed to metaDMG or mapDamage.
  At position 1 they count T=3, C=2, giving a C→T frequency of 0.60 — a
  clear damage signal.

  With `--damage collapse`, fqdup recognises that these differ only at a
  deaminated terminal position and collapses all 5 into one representative
  (whichever read ID sorted first). Downstream tools see a single read. At
  position 1 they count either T=1 or C=1. The frequency is either 0 or 1 for
  that one molecule, and across the library the per-position frequencies are
  unreliable because coverage is reduced to 1x per molecule.

  Enable `--damage collapse` only when you need an accurate unique-molecule count
  and are not running downstream damage analysis.

Use `--no-error-correct` to disable PCR error correction. For non-aDNA data,
PCR error correction (on by default) is the only relevant step; damage-variant
collapsing is off by default unless `--damage collapse`
is passed, so no flag is needed to skip it.

---

## Quick start

### Deduplication with extensions

```bash
fqdup sort -i new_library/merged.fq -o sorted.fq.gz --max-memory 8G
fqdup derep -i sorted.fq.gz -o dedup.fq.gz --extend
```

Omit `--extend` for direct deduplication. To reuse extensions, replace it with
`--extended extended.sorted.fq.gz`. The two files must describe the same reads
in the same order. Supply merged originals and their extensions, never R1 and R2.

### Non-aDNA (modern DNA)

```bash
fqdup sort -i reads.fq.gz -o reads.sorted.fq.gz --max-memory 32G
fqdup derep -i reads.sorted.fq.gz -o reads.deduped.fq.gz \
  --min-length 30
```

---

## Installation

If you have the built package, keep its entire `bin/` directory together
and add it to your `PATH`. Run `fqdup merge --check` before using it.

The default build packages the precompiled Linux x86-64 merger with
the CLI. It needs AVX2, POPCNT, the glibc loader, Bash, Perl, awk and
GNU core utilities. The [installation guide](wiki/Installation.md)
lists the build dependencies.

```bash
cmake -S . -B build -DFETCHCONTENT_SOURCE_DIR_LIBTAPH=/path/to/libtaph
cmake --build build --target fqdup -j 4
cmake --install build --component fqdup --prefix "$HOME/.local"
"$HOME/.local/bin/fqdup" merge --check
```

Replace `/path/to/libtaph` with a clean checkout at the revision in
[`LIBTAPH_PIN`](LIBTAPH_PIN), or use `-DFQDUP_ALLOW_REMOTE_LIBTAPH=ON`
instead of the local path. `cmake --install` requires CMake 3.15 or later.
CMake verifies `vendor/fqdup-balanced-named.tar.gz` before extraction.
The compatibility build (`-DFQDUP_BALANCED_ENDS=OFF`) uses a different
merger and command line.

These instructions require CMake 3.15+, a C++17 compiler, zlib, xxHash and the pinned libtaph checkout.

```bash
# Ubuntu/Debian
sudo apt-get install cmake g++ zlib1g-dev libxxhash-dev

# RHEL/Rocky
sudo yum install cmake gcc-c++ zlib-devel xxhash-devel

# conda
conda install cmake cxx-compiler zlib xxhash
```

**Optional:** jemalloc (better memory return to OS; auto-detected, no flag needed).

Verify:

```bash
bash tests/smoke.sh "$PWD/build/fqdup"
# → OK: fqdup smoke test passed
```

> Pass the binary as an absolute path, the test script changes directory internally.

---

## Options

### `fqdup merge`

```bash
fqdup merge --read1 R1.fq.gz --read2 R2.fq.gz --output new_library
```

Supply four-line Phred+33 FASTQ with uppercase `ACGTN` bases and Unix
line endings. Either input can be gzipped. The parent of the new directory
must exist. The merger assumes standard R1 and checks up to 2,048 pairs
for standard or shortened R2.

| Option | Purpose |
|---|---|
| `-1`, `--read1` and `-2`, `--read2` | Synchronized FASTQ files from one library |
| `-o`, `--output`, `--output-dir` | New directory for four uncompressed FASTQs |
| `--adapter2 DNA` | Supply a known R2 adapter in read orientation |
| `--scratch-dir DIR` | Use an existing local directory for temporary storage |
| `--debug` | Add `outcomes.jsonl` and stage timings without changing the FASTQs |

`merged.fq` contains one record per accepted join. `r1.fq` and `r2.fq`
stay synchronized. `orphan.fq` contains surviving single mates.
Run `fqdup merge --version` to record the merger build or
`fqdup merge --help-advanced` for its assumptions. The
[merge guide](wiki/Merge.md) covers adapter sequences, scratch space,
record counts and troubleshooting.

### Preview and split one library

Use `profile` to preview counts and `split` to write the corresponding FASTQ
streams. Choose a new output directory for each command. For example, with
a known double-stranded preparation and merged, deduplicated reads, run

```bash
fqdup profile -i reads.fq.gz --library-type ds --joint-split -o preview
fqdup split   -i reads.fq.gz --library-type ds --joint-split -o separated
```

[Joint split and optional recovery](JOINT_SPLIT.md) require an explicit
`ds` or `ss` preparation. Omit `--joint-split` for standard scoring.
Only use `--witness-fastq` with a separate file from the same library.
Recovered queries have their own stream. Witness reads never become output.
For legacy model files and explicit output destinations use
`profile --help-advanced` or `split --help-advanced`.

### `fqdup profile`

Standalone damage profiler. Run this before the full pipeline to inspect d_max,
library type, and which positions would be masked.

```
fqdup profile -i INPUT [options]
fqdup profile -1 R1.fq.gz -2 R2.fq.gz [options]   # raw paired-end input
fqdup profile -i MERGED -1 R1.fq.gz -2 R2.fq.gz [options]  # combined: see below

  -i FILE                    Single-end / merged input FASTQ (.gz or plain)
  -1 FILE -2 FILE            Raw paired-end reads (R1 → 5' counters, R2 → 3')
  -p N                       Worker threads (default: all cores)
  --library-type auto|ds|ss  Override library-type auto-detection (default: auto)
  --mask-threshold FLOAT     Flag positions where excess P(deamination) > T
                             (default: 0.05, i.e. 5 pp above background).
                             Output lists which positions exceed the threshold —
                             these are the positions that would be masked in a
                             subsequent fqdup derep --damage collapse run.
  --min-length N             Drop reads shorter than N bp before profiling
  --max-length N             Drop reads longer than N bp before profiling (default: off)
  --no-oxog                  Skip the 8-oxoG asymmetry channels
  --subst-in FILE[,FILE...]  Read external bsubst counts. Balanced Ends
                             does not produce this file.
  --length-bins SPEC         Length-stratified damage curves: auto | off | N | e1,e2,...
                             (default: auto)
  --adapter-scan-reads N     Reads sampled for adapter-stub detection (default: 1000000; 0=all)

Outputs:
  --tsv FILE                 Write per-position frequency table as TSV
  --json FILE                Write the damage profile as JSON
  --json-level summary|standard|full  Detail level of --json (default: standard)
  --count-table-json FILE    Write raw per-position count tables as JSONL
                             (one JSON object per line)
  --damage-summary FILE      Write the taph DamageSummary sidecar (.tdmg) for
                             DART --library-profile (v3 carries pi_damaged_point)
  --damage-json-out FILE     Write a scalar damage model for `fqdup split --damage-json`
  --model-bin-out FILE       Write a full split model for `fqdup split --model-bin`
  --html FILE                Write interactive damage report as self-contained HTML
```

Apply the same length limits when comparing profiles. Both mates must pass the
length filter. Files with unequal mate counts fail before export. Adapter
sampling no longer sets the length bins. For a large input, the profiler
can reopen a regular file or temporarily spool a stream. An unavailable
damaged-fraction estimate is reported as null.

Regenerate older FQDM v2 models with `fqdup profile --model-bin-out` before
using this release. FQDM v3 includes the mixture, strand and CpG parameters
used by the read scorer. The separate `.tdmg` format is unchanged.

With both `-i` and `-1`/`-2` given (combined mode), the merged input carries
both termini while the unmerged R1/R2 stream adds independent 5'/3' depth; the
two are profiled and finalized separately, not pooled into one set of
estimates.

When adapter stubs are detected, the report includes a per-stub read fraction
counted over all reads: `adapter stubs: 5'=CTCTTC (1.2% of reads) 3'=TTTCCC (1.6% of reads)`.
The same values appear in `--json` as `adapter_stub5_read_fraction`, `adapter_stub3_read_fraction`,
and `adapter_stub_reads_checked`.

Prints a human-readable report: library type with BIC scores, d_max/lambda per end,
per-position deamination frequencies, and the positions that exceed the mask threshold.
Use the output to decide whether `--damage collapse` is warranted, verify the library-type
call, or supply parameters directly to `fqdup extend` / `fqdup derep`.

`--damage-summary FILE` writes a compact binary DamageSummary sidecar (`.tdmg`) carrying the
finalized per-library damage parameters, for consumption by DART's `--library-profile`. The v3
format adds `pi_damaged_point`, the mixture-based damaged-molecule prevalence used as an
empirical-Bayes prior downstream; it is `-1.0` when the length-stratified joint mixture does not
resolve. This is the same terminal-deamination signal DART would otherwise self-profile, so it is
a prior, not independent evidence.

The `--json` output is libtaph's damage profile, with detail controlled by
`--json-level` (`summary` < `standard` < `full`); `--no-oxog` drops the 8-oxoG
channels from it. The fields themselves (deamination, CpG context, interior
C→T clustering, 8-oxoG asymmetry, depurination, the damage-context summary,
the eight damage-type channels, the ancient-fraction mixture decomposition,
the preservation score, library QC) are libtaph's, not fqdup's — see the
libtaph repository's `docs/fields/` (one page per field) and
`docs/interpretation.md` for what each one means and how to read it. This
README documents only what `fqdup profile` writes and which flags change it.

Library-type classification returns `unknown` when no damage signal is detectable
(BIC cannot distinguish DS from SS on a flat profile). This is the correct conservative
call — downstream `fqdup derep` treats `unknown` as DS for masking purposes.

### `fqdup trim`

Detect and remove 5′/3′ adapter stub remnants from collapsed FASTQ. Run after
`fqdup profile` reports adapter stubs at > ~0.5% of reads, before `fqdup extend`.

```
fqdup trim -i INPUT -o OUTPUT [options]

Required:
  -i FILE          Input FASTQ (.gz or plain)
  -o FILE          Output FASTQ (.gz)

Options:
  -p N             Worker threads (default: all cores)
  --scan-reads N   Reads sampled for stub detection (default: 1000000; 0=all)
  --min-length N   Discard trimmed reads shorter than N bp (default: 15)
  --stub5 SEQ      Force 5' stub hexamer (skip auto-detection)
  --stub3 SEQ      Force 3' stub hexamer (skip auto-detection)
```

Single-pass: the scan window is buffered in memory and replayed directly into
the parallel clip pipeline — no second decompression pass. 5′ stubs are clipped
once (first 6 bp); 3′ stubs are clipped iteratively until no match remains.
Reports the fraction of reads clipped at each end.

**DS libraries only.** SS libraries (CircLigase-based prep) have no P5 adapter
at the 5′ end of reads; `fqdup trim` is a no-op on such data.

#### Raw single-end mode (`--single-end`)

Preprocesses raw single-end FASTQ, where there is no mate to merge. The mode is
opt-in: without `--single-end`, `fqdup trim` behaves exactly as above.

```
fqdup trim --single-end -i INPUT -o OUTPUT --min-length N [options]

Required:
  --single-end              Select raw single-end mode
  -i FILE                   Raw FASTQ (.gz or plain); must be a regular file
  -o FILE                   Output FASTQ (gzip if the name ends in .gz)
  --min-length N            Discard reads shorter than N bp after clipping

Options:
  --clip5 N / --clip3 N     Remove a fixed number of bases from the 5′ / 3′ end
  --adapter5 DNA            5′ adapter (A/C/G/T only)
  --adapter3 DNA            3′ adapter (A/C/G/T only)
  --adapter-min-overlap K   Shortest adapter match clipped; required with an adapter
  --quality-trim none|ends  Trim low-quality bases from both ends (default: none)
  --min-phred Q             Quality threshold, 0–93; required with --quality-trim ends
  --max-length N            Discard reads longer than N bp (0 = no limit)
  -p N                      Worker threads, 1–64 (default: 1)
  --report FILE             Write the report to FILE as well as stderr
```

Each read is processed in this order:

1. Remove the fixed `--clip5` and `--clip3` bases.
2. Remove the longest end of the 5′ adapter, at least K bases long, that
   exactly matches the start of the read.
3. Cut the read at the first position where the rest of the read matches the
   start of the 3′ adapter over at least K bases. This catches a whole adapter
   inside the read and a partial adapter at its 3′ end.
4. With `--quality-trim ends`, remove bases below `--min-phred` from both ends.
5. Drop reads that are empty, shorter than `--min-length` or longer than
   `--max-length`.

Matching is exact, and an `N` or other ambiguity code in a read never matches
an adapter base. Reads are written in input order, and the output and report
are the same at any thread count.

The report is tab-separated. Its first line is `raw_single_end_v1`, followed by
the settings used and then the counts. `input`, `retained`, `empty`,
`short_reads` and `long_reads` count reads, and `dropped` is `empty +
short_reads + long_reads`, so `input = retained + dropped`. Each clipping step
reports the reads and bases it removed; one read can be clipped by several
steps. `input_bases` equals `retained_bases` plus `discarded_bases` plus all
bases removed by the clipping steps.

Input must be a regular file, so stdin (`-` or `/dev/stdin`) is not accepted.
The file is first scanned for NUL bytes, which costs one extra read pass, and
the run fails if the file changes while it is being processed. Reads that
already carry fqdup `FQT=` or `FQC=` traces are rejected, as is invalid FASTQ
(illegal bases or quality bytes, or sequence and quality of different lengths).
Input, output and report must be different files. On any error the command
exits non-zero and the output file may be incomplete.

Exact matching can also remove genuine read sequence. If bases were independent
and A, C, G and T equally frequent, one specified K-base comparison would match
by chance with probability 4^-K: 1 in 1,024 for K = 5 and 1 in 16,384 for
K = 7. The per-read chance depends on the adapter, the lengths and positions
tested, and sequence composition. Increasing K reduces chance matches but leaves
adapter remnants shorter than K untrimmed. The mode does not detect adapters or
library type, so supply the adapter sequence and settings yourself.

`ctest -R trim_single_properties` runs the property suite in
`tests/trim_single_properties.cpp`. It checks fixed truth cases, 8,192 fuzzed
reads and 8,192 fuzzed numeric option values, and that the output and report
are the same at 1, 8 and 16 threads. Configuring with
`-DFQDUP_RAW_SE_MUTANT=N` (N = 1–26) builds the suite against a deliberately
broken copy of the trimmer, and each copy must fail its named check.

### `fqdup extend`

```
fqdup extend -i INPUT -o OUTPUT [options]

  -i FILE                Input merged FASTQ (.gz supported)
  -o FILE                Output extended FASTQ

  -k N                   k-mer size (default: 17, max: 31)
  --min-count N          Minimum edge support to include a k-mer (default: 2)
  --max-extend N         Maximum bases added per side (default: 100)
  --threads N            Worker threads (default: all CPU cores)
  --min-qual N           Exclude bases below this Phred quality (default: 20)
  --library-type TYPE    Damage model library type: auto|ds|ss (default: auto)
  --no-damage            Skip damage estimation; no masking
  --mask-5 N             Manually mask N bp at 5' end (skips Pass 0)
  --mask-3 N             Manually mask N bp at 3' end (skips Pass 0)
  --mask-threshold F          Excess damage threshold for terminal masking (default: 0.05)
  --damage-sample N           Estimate damage from first N reads only (default: 1000000; 0=all)
  --bbhash                    Build BBHash MPHF for O(1) k-mer lookup (saves RAM, slower build)
  --no-damage-qc              Disable adapter/hexamer QC report
  --damage-qc-scan-reads N    Reads sampled for adapter-stub detection (default: 1000000; 0=all)
  --damage-clip-pass MODE     off | report (default) | refit
```

Added bases receive quality '#' (Phred 2); original bases keep their original quality scores.

### `fqdup sort`

```
fqdup sort -i INPUT -o OUTPUT --max-memory SIZE [options]

  -i FILE            Input FASTQ (.gz supported)
  -o FILE            Output sorted FASTQ
  --max-memory SIZE  Memory budget (e.g. 64G, 16G)
  -p THREADS         Sort threads (default: all cores)
  -t DIR             Temp directory for chunk files (default: .)
  -N                 Natural sort order (numeric read-ID suffixes)
  --fast             Uncompressed chunk intermediates (3× faster I/O, more disk)
```

### `fqdup derep`

Pick one of three modes for a library sorted by read ID.

```bash
fqdup derep -i sorted.fq.gz -o plain.fq.gz
fqdup derep -i sorted.fq.gz -o auto.fq.gz --extend
fqdup derep -i sorted.fq.gz -o supplied.fq.gz --extended extended.sorted.fq.gz
```

Plain mode works directly on the original reads. The other modes first group
reads by extended sequence, choosing the longest original per group and the
first occurrence on ties. The final pass works on those originals and carries
their group counts into PCR correction. The output contains no extension bases.
The selected representative for each group is subject to the final length filters.

Use `--extend` to build extensions with the built-in graph. Use `-e` or
`--extended FILE` for precomputed extensions in exactly the same order as
the originals. Matching read IDs are required. R2 is not an extension file.
Use regular files and keep them unchanged for the duration of the run.
Extension modes use a private temporary directory under `TMPDIR` or the
system temporary directory. Allow space for the original representatives and,
in automatic mode, the uncompressed extensions. Only plain mode accepts
`--prior-fqcl`.

```
fqdup derep -i INPUT -o OUTPUT [options]

Required:
  -i FILE      Sorted input FASTQ
  -o FILE      Output FASTQ

Optional:
  --min-length N   Minimum read length (default 16, 0 disables)
  --max-length N       Drop reads longer than N bp at ingestion (0 = off; must be >= --min-length)
  -c FILE              Cluster statistics (gzipped TSV)
  --no-revcomp         Disable reverse-complement collapsing (default: enabled)
```

PCR error correction is **on by default**. Damage variant collapsing is **off by
default**, use `--damage collapse` only when downstream tools do not
run damage analysis on the fqdup output.

#### Damage variant collapsing (default: off)

```
  --damage collapse             Enable damage estimation and masking (Pass 0)
  --damage-dmax   FLOAT     d_max for both 5' and 3' ends (manual model)
  --damage-dmax5  FLOAT     d_max for 5' end only
  --damage-dmax3  FLOAT     d_max for 3' end only
  --damage-lambda FLOAT     Decay constant for both ends
  --damage-lambda5 FLOAT    Decay constant for 5' end only
  --damage-lambda3 FLOAT    Decay constant for 3' end only
  --damage-bg     FLOAT     Background deamination rate (default: 0.02)
  --mask-threshold FLOAT    Mask positions where excess P(deamination) > T (default: 0.05)
  --library-type TYPE       auto (default) | ds | ss | unknown
  --damage-scan N           Reads sampled for QC + adapter scan (default: 1000000; 0=all)
  --damage-deam-sample N    Reads sampled for d_max/lambda fit (default: 5000000; 0=all)
  --damage-clip-pass MODE   off | report (default) | refit
```

If both `d_max_5` and `d_max_3` are below 0.02 after estimation, damage is
treated as negligible and standard exact hashing is used, no user intervention
required.

#### Damaged/undamaged split output (optional)

Route each deduplicated read to a separate file based on its per-read
damaged/non-damaged LLR score. Useful for contamination estimation, variant calling
on damaged reads only, or downstream library comparisons.

```bash
fqdup derep -i sorted.fq.gz \
    --min-length 30 \
    --out-damaged   ancient.fq.gz \
    --out-undamaged modern.fq.gz \
    --damage collapse           # damage fit required for split scoring
```

`-o` is optional when both `--out-damaged` and `--out-undamaged` are provided.

```
  --out-damaged FILE    Write LLR-classified ancient reads to FILE
  --out-undamaged FILE  Write LLR-classified modern reads to FILE
  --split-threshold F   LLR decision boundary (default: 0.0)
  --split-model MODE    auto (default) | bulk | empirical
                          auto      — per-bin empirical if d_max > 0.01, else bulk
                          bulk      — bulk exponential only, no extra file pass
                          empirical — force per-bin scan regardless of damage level
```

`auto` runs a stripped length-stratified scan after the damage fit, building
empirical per-bin C→T curves via mixture unmixing. Uses precomputed additive
classifier coefficients (no transcendentals in the read loop) and 4 worker
threads. Falls back to the free bulk exponential model on undamaged samples.
See [wiki/Derep](wiki/Derep.md#damagedundamaged-split) for the LLR formula and
per-mode performance numbers.

#### PCR error correction: Phase 3 (default: on)

```
  --cluster-format FILE        Write a .fqcl cluster genealogy file (wire format v3)
  --prior-fqcl FILE            Load existing cluster counts for plain derep only

  --no-error-correct           Disable Phase 3
  --error-correct              Explicitly enable (already default)
  --errcor-min-parent    INT   Min count to index as parent (default: 3)
  --errcor-snp-threshold FLOAT SNP veto: sig/parent_count threshold (default: 0.20)
  --errcor-snp-min-count INT   SNP veto: min absolute sig_count (default: 1)
  --errcor-bucket-cap    INT   Max pair-key bucket size (default: 0 = unlimited)
  --errcor-empirical           Empirical posterior-odds model (default: on)
  --errcor-legacy-veto         Revert to pre-T5.8 count-ratio veto
  --errcor-max-h2-count INT    Max child count eligible for H=2 absorption (default: 2)
  --errcor-singleton-qual-min INT  Block absorption when mismatch Phred ≥ N (default: 25)
  --protect-transversions      Protect A↔T / C↔G (Channels H/G) from absorption (default: off)
  --errcor-rescue-indels       Syncmer-indexed indel rescue, ed≤2 (default: off)

  PCR model (for D_eff log estimate only, does not affect absorption):
  --pcr-cycles      INT   Number of PCR cycles
  --pcr-efficiency  FLOAT Amplification efficiency per cycle, 0–1 (default: 1.0)
  --pcr-error-rate  FLOAT Sub/base/doubling, Q5: 5.3e-7 (default),
                          Phusion: 3.9e-6, Taq: 1.5e-4
```

### `fqdup split`

Classify reads as damaged or undamaged **without deduplication**. Runs damage
profile estimation (Pass 0) and an optional length-stratified scan, then streams
the input once. Input does **not** need to be sorted. Useful for splitting
already-deduplicated reads or as a fast pre-filter before `fqdup derep`.

```
fqdup split -i INPUT [options]

Required:
  -i FILE                 Input FASTQ (raw or .gz); does not need to be sorted

Outputs (at least one required):
  --out-damaged  FILE     Write damaged reads here
  --out-undamaged FILE    Write undamaged reads here

Options:
  --library-type STR      ds | ss | auto (default: auto)
  --split-model STR       auto (default) | bulk | empirical
                            auto      — fitted classifier without an extra bin scan
                            bulk      — bulk exponential model only
                            empirical — always run length-stratified LSD scan
  --split-threshold F     LLR threshold for damaged call (default: 0.0)
  --min-length N          Drop reads shorter than N bp before classify (default: 16; 0 = off)
  --max-length N          Drop reads longer than N bp before classify (default: off)
  --model-bin FILE        Reuse full split model from `fqdup profile --model-bin-out`
                            (zero estimation: no Pass-0, no LSD scan); digest-validated
  --damage-json FILE      Reuse scalar model from `fqdup profile --damage-json-out`
                            (no bin scan in auto mode); digest-validated
  --allow-model-mismatch  Permit a model whose input digest differs (off by default)
  --damage-deam-sample N  Max reads for Pass 0 damage scan (default: 5000000; 0=all)
  -p N                    Threads (default: all available, capped at 16 for I/O)
```

### `fqdup view`

Inspect `.fqcl` cluster genealogy files produced by `fqdup derep --cluster-format`.

```
fqdup view -i FILE.fqcl [options]

  (no flags)              Print summary header: total clusters, members, edges
  --cluster N             Render ASCII tree for cluster N
  --staircase N           Per-node mismatch grid for cluster N
  --bundle [--end-k K]    Group clusters by start+end k-mer anchor (default K=16)
  --bundle-staircase HEX  Render mismatch staircase across one bundle (hex key)
  --min-bundle-size N     Skip bundles with fewer than N clusters (default: 2)
  --top-members N         List top N clusters by member count
  --top-edges N           List top N clusters by edge count
  --dump-members          Emit TSV: cluster_id<TAB>member_id for all clusters
  --member-of FASTQ       Emit TSV: read_name<TAB>cluster_id for every read in FASTQ
  --json                  Emit structured JSON (schema fqdup.view.v1)
  --html PATH             Write self-contained HTML visualisation (top 50 clusters)
```

### `fqdup gen`

Synthetic FASTQ generator for testing: emits IID reads at a configurable GC
content, mixing ancient (damaged) and modern reads at `--f-damaged`. Models
5'/3' deamination, 8-oxoG G→T transversions, and pos-0 purine enrichment from
depurination, plus a constant background substitution rate on all reads.

```
fqdup gen -o OUTPUT [options]

  -o FILE                          Output FASTQ
  -n, --reads N                    Number of reads (default: 1000000)
  --seed N                         PRNG seed (default: 1)
  --read-len N                     Fixed read length (default: 60)
  --gc FLOAT                       GC content fraction (default: 0.45)
  --f-damaged FLOAT                Fraction of ancient reads (default: 0.70)
  --lib-type ds|ss                 Library type (default: ds)
  --dmg5-max / --dmg5-lambda F     5' C→T amplitude / decay rate (default: 0.18 / 0.35)
  --dmg3-ga-max / --dmg3-ga-lambda F  3' G→A amplitude / decay rate (default: same as 5')
  --dmg3-ct-max / --dmg3-ct-lambda F  3' C→T amplitude / decay rate, SS only
  --oxog FLOAT                     Per-G G→T probability (default: 0.0)
  --depur FLOAT                    Pos-0 purine enrichment rate in ancient reads (default: 0.0)
  --bg-ct / --bg-ga FLOAT          Background substitution rate, all reads (default: 0.001)
  --q-score N                      Constant Phred quality (default: 40)
```

### `fqdup consensus` — currently disabled

Designed to emit a per-cluster consensus FASTQ from a `.fqcl` cluster
genealogy (lineage-collapsed Bayesian posterior per parent position, with
damage-zone handling and per-cluster QC flags). Not runnable in this build:
`main.cpp` routes `consensus` to a stub that prints "temporarily disabled
(WIP refactor, task #20)" and exits 2.

---

## Output formats

### Cluster statistics (`-c FILE.tsv.gz`)

`derep` writes a 3-column gzipped TSV:

| Column | Description |
|--------|-------------|
| `hash` | 128-bit XXH3 canonical hash (32 hex chars) |
| `seq_len` | Sequence length of the representative |
| `count` | Number of reads in the cluster |

### `.fqcl` cluster genealogy format (wire format v3)

`fqdup derep --cluster-format` with PCR correction enabled can emit a binary
`.fqcl` file recording the full cluster genealogy. Each cluster stores:

- **nodes** — the root (parent) and all absorbed reads in BFS order
- **edges** — one entry per absorption with `{from, to, pos, ref, alt, n_reads,
  damage_like, score, score_evaluated}`, where `score` is the log-odds LR from the
  empirical model (NaN when not evaluated)

View a `.fqcl` file with:

```bash
fqdup view -i clusters.fqcl               # terminal summary
fqdup view -i clusters.fqcl --html out.html  # self-contained HTML visualiser
```

### Counts in the extension workflow

`derep --extend` and `derep --extended FILE` carry the number of reads in
each extension group into the final pass. Distinct groups that choose identical
original sequences contribute their respective counts. The final FASTQ contains
original representatives. To inspect the final genealogy, use
`--cluster-format clusters.fqcl` with PCR correction enabled.

---

## Performance

See the [merge benchmarks](wiki/Merge-benchmarks.md) for all 21 profiles,
per-library results and three-run timing ranges. Those measurements use
the frozen merger (`57aaa2e94653c07d`) and a separate control. The public
package (`13a0b3cd9bd70204`) removes build-machine paths from the same helpers.

<details>
<summary>Earlier development panel F · 20 profiles · previous fqdup build</summary>

This historical table uses different simulated reads and an older merger.
Of 400,000 pairs, 361,351 had a merge target. Seconds sum four per-library
medians, including startup. Peak MiB is the largest observed RSS.
Compare rows within this table only.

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

[Development workflow](benchmarks/merge/README.md) · [Full development tables](benchmarks/merge/LEADERBOARD.md)

</details>

### fqdup extend

Extension works outward from both ends of each merged read using the
built-in de Bruijn graph; the fraction of reads extended, the average
per-side extension, wall time, and peak RSS all scale with input size,
library complexity, and thread count.

### fqdup derep

With either extension option, grouping is the first structural pass. The
additional PCR error correction (Phase 3) typically absorbs further reads
beyond what extension grouping alone collapses, at added wall-clock cost. See
Algorithm summary below for the stage breakdown.

**Memory:**

| Component | Formula | Example |
|-----------|---------|---------|
| Extension grouping | Group index plus 4 bytes per representative for counts | 5 M representatives → 20 MB for counts alone |
| `derep` index | ~40 bytes × N_unique clusters | 3.5 M clusters → ~140 MB |
| `derep` SeqArena (2-bit packed) | ~0.25 × L_avg bytes × N_unique | 3.5 M × 91 bp → ~80 MB |

The SeqArena uses 2-bit encoding (A/C/G/T → 2 bits), ~4× more compact than
ASCII. Sequences containing N are stored but skipped during Phase 3.

---

## Algorithm summary

```
fqdup extend:      [Pass 0] damage estimation (samples 1M reads by default, --damage-sample)
                   [Pass 1] build oriented k-mer graph (masks damaged terminals)
                   [Pass 2] multi-threaded anchor scan + unitig walk → write extended reads
fqdup sort:        chunk ingestion → parallel sort → k-way merge
optional grouping: [Pass 1] index extensions and select original representatives
                   [Pass 2] write original representatives and retain their counts
fqdup derep:       [Pass 0] stride-sample → fit damage model (--damage collapse)
                   [Pass 1] stream → build index with damage masking
                   [Phase 3] 3-way pigeonhole PCR error correction
                   [Pass 2] stream → write unique representatives
```

**Canonical hash:** `min(XXH3_128(seq), XXH3_128(revcomp(seq)))`: collapses
forward and reverse-complement reads into the same cluster. Collision probability
~1.5×10⁻²³ at 100 M reads.

**Damage masking:** empirical per-position mask derived from observed T/(T+C)
and A/(A+G) frequencies; symmetric masking preserves
`hash(seq) == hash(revcomp(seq))` after masking.

**Phase 3 protection:** G↔T and C↔A (8-oxoG, Channel F) are always protected.
C↔T and G↔A (deamination) are additionally protected when damage mode is active.
A↔T (Channel H) and C↔G (Channel G) transversions are eligible for absorption
by default; pass `--protect-transversions` to protect them too — recommended
for high-oxidative-damage libraries where these substitutions are genuine
ancient damage rather than PCR errors.

See the [wiki](../../wiki) for detailed algorithm descriptions and benchmarks.

---

## Citation

If you use `fqdup`, please cite:

> [citation placeholder]

## References

- Briggs et al. (2007) Patterns of damage in genomic DNA sequences from a Neandertal. *PNAS*. doi:10.1073/pnas.0704665104
- Jónsson et al. (2013) mapDamage2.0: fast approximate Bayesian estimates of ancient DNA damage parameters. *Bioinformatics*. doi:10.1093/bioinformatics/btt193
- Fernandez-Guerra et al. (2025) DART: damage-aware reference-based taxonomic profiling. *bioRxiv*.
- Potapov & Ong (2017) Examining sources of error in PCR by single-molecule sequencing. *PLOS ONE*. doi:10.1371/journal.pone.0169774
- Rochette NC et al. (2023) On the causes, consequences, and avoidance of PCR duplicates. *Mol Ecol Resour* 23:1299–1318. doi:10.1111/1755-0998.13800

## Experimental DS event probability

    fqdup ds-event -i INPUT --fraction F --dmax D --decay-length L --gc G > events.tsv

Use the manual form only with independently calibrated parameters for a matching double-stranded library. Manual scoring assumes the supplied model. If a library is unresolved, keep it unresolved. The command does not read a split model or route reads. It writes one-based record numbers and probabilities in input order. Non-uppercase-ACGT sequences receive NA. Check the exit status before using streamed output.

The fraction in [0,1] is the prior probability of exposure. For exposed reads, a C at distance j from the 5' end converts to T with probability DMAX exp(-j / DECAY_LENGTH). G converts to A from the 3' end. Distance starts at zero, DMAX is in [0,1), and the decay length is positive in bases. GC is the pre-damage GC fraction in (0,1). Sites are independent given exposure with equal C/G and equal A/T frequencies. The output is the posterior probability of at least one conversion, including uncertainty in exposure.

The model ignores base quality, context, contamination, compositional heterogeneity and other error mechanisms. It has only been benchmarked on synthetic sequences. A transferred calibration gave a mean probability of 0.285 on a zero-event control. Do not interpret 0.5 as a validated threshold, use these scores for authentication, or extrapolate to single-stranded libraries.

### Estimating DS parameters from one library

    fqdup ds-event -i INPUT --auto > events.tsv

Use a regular, unchanged FASTQ or compressed FASTQ file from one double-stranded library. Auto reads it twice and reports the fit status to stderr. Keep the output only on successful exit. An unresolved fit returns NA on every row. Shorter than 30 bases or containing any symbol outside uppercase ACGT also gives NA. Manual parameters retain the earlier behavior.

The estimator uses at least 10,000 eligible records. It jointly fits pre-damage GC and exponential depletion across susceptible distances. Interior factorial moments estimate GC heterogeneity. Where supported, the estimator marginalizes over two GC values and corrects the damage second moment for variation in composition. It assumes GC and damage are independent and screens for strong departures. The two values do not identify two organisms. The fraction and amplitude are effective mixture parameters. Their product is often better determined than either parameter alone. A fraction of one can reflect projection of a noisy second moment onto its admissible range.

The checks screen for strand imbalance, poor exponential fit, weak evidence, incompatible terminal patterns and asymmetric ends. These are heuristic tolerances. An unresolved fit can contain genuine damage. A resolved fit cannot establish authenticity or rule out an artifact that mimics conversion. Closely related or duplicate reads reduce effective sample size. Longer decay can bias the interior background. The same records inform the library fit and receive probabilities. Do not mix libraries or treat this as independent per-read validation. Auto does not change split decisions or override other evidence of an unresolved library.

### Reference-free heterogeneous DS research scorer

    OPENBLAS_NUM_THREADS=1 python scripts/ds_latent.py reads.fq.gz > events.tsv

This prototype requires Python, NumPy and SciPy. It accepts a seekable four-line plain or gzip FASTQ file that remains unchanged during both passes. It uses only uppercase ACGT reads 30 to 300 bases long. It ignores headers for inference and does not model base quality. Output is one-based record number and probability of at least one conversion, or NA for ineligible reads and abstentions. Discard output on a nonzero exit. The script has separate behavior from the compiled ds-event command. No split decisions are changed.

It fits a probability distribution over GC fraction, terminal amplitude and decay length. The number of organisms and their identities are unknown. No reference, genomic coordinate, mapping or taxonomic assignment enters the model. The same organism may contribute to several patterns and unrelated organisms may share one. Fitted components are numerical approximations to a distribution. Their count cannot estimate species richness. The model averages the conversion probability over the read's posterior on all patterns.

The fit uses up to 40000 randomly sampled eligible records, a discrete grid, and likelihood maximization over nonnegative weights summing to one. The reported gap bounds average log likelihood improvement on that finite grid. It does not measure biological accuracy. At least 10000 eligible reads and compatible signals at both ends are required. Fits can fail numerically and low-information libraries may abstain. A library-wide signal does not authenticate every read.

The model assumes conditionally independent sites and strand-symmetric composition. It can absorb variation between organisms or within a genome only to the extent that it is reflected in observed sequence. It cannot locate a molecule in a specific region. Distinct sources with indistinguishable sequences remain ambiguous. Shared sequence, repeats, sequencing errors, motif effects, duplicate reads, selection on length, and correlations between sites can bias the inferred distribution. Validation is synthetic. Use for research comparisons, without thresholding as ground truth.

### Local overlap evidence for small research panels

    OPENBLAS_NUM_THREADS=1 python scripts/ds_overlap.py reads.fq.gz > ranking.tsv

This opt-in experiment accepts 10000 to 100000 eligible reads, all uppercase ACGT and 30 to 300 bases. Memory and runtime can grow rapidly for repetitive inputs. The four columns are one-based record number, overlap ranking score, latent score and number of supported sites. An unresolved fit emits NA for both scores. Do not average overlap scores to estimate prevalence. They are uncalibrated. They can improve ranking while worsening prevalence bias.

A query uses an exact internal anchor of 15 bases after the first six bases in either orientation. Evidence comes from a different read whose interior covers the target end, with extra agreement past the anchor. Reads sharing a relative start supply at most one vote. Conflicting votes at the same offset are discarded. For a terminal product base the score reweights the latent model by a heuristic factor of 10 for one supporting offset and 40 for several agreeing offsets, or the reciprocal for evidence against conversion. No organism identifier, coordinate, reference, alignment database, or number of sources is supplied. Relative offsets do not prove molecule independence. Repeats, errors, polymorphisms and uneven coverage remain important. Without usable overlaps the read retains its latent score. This prototype is separate from the C++ command and has no production-scale qualification.

### Native DS ranking after dereplication

    fqdup ds-rank -i sample.dedup.fq.gz -p 8 > sample.rank.tsv

This experimental, reference-free command takes a single stream of complete double-stranded fragments after merging and dereplication. It does not merge mates or remove duplicates. Do not feed interleaved pairs, raw mates, or single-stranded libraries. Keep the existing pre- and post-dereplication profiles. Supply exactly the same FASTQ as the post-dereplication profile, preserving its order and digest. Keep only output from a successful exit.

The four tab-separated columns give one-based FASTQ record number, overlap ranking score, latent sequence-only score and number of terminal sites with usable evidence. The two scores are for ranking. Neither establishes molecular identity or estimates prevalence reliably. Without overlap evidence the ranking is the latent score. An unresolved library, or a read outside 30–300 bases or containing symbols outside uppercase ACGT, gets NA for both scores. Fewer than 10000 eligible reads always abstain. A fit failure is an error.

The native DS scorer learns short-range sequence dependence from read interiors, excluding eight bases at both ends. It compares adjacent pairs with pairs six positions apart in the same reads. The repeat component permits a base to copy its predecessor when estimated persistence lies between 0.01 and 0.25. For strong residual dinucleotide preferences, the scorer pools reverse-complement pairs and balances their transition frequencies to each mixture component’s GC composition. If the residual signal is weak, it keeps the repeat model, which reduces to independent bases when persistence is outside the accepted range. Both estimates describe the pooled library and can include sequencing artifacts. The method has no source genome labels and does not resolve source-specific sequence preferences.

A forward calculation sums the unchanged and converted ancestral possibilities at each site during mixture fitting and scoring. Overlap evidence, when available, reweights converted paths. Reads without a supporting overlap still receive a sequence-only score if the library resolves. A low rate of true overlaps limits the gain at shallow depth. Estimated repeat rates reflect the observed library and can also reflect sequencing artifacts. The score remains unsuitable for declaring individual molecules authentic or estimating absolute prevalence.

The native solver fits a mixture over the Python prototype's finite grid on a seeded reservoir of at most 40000 eligible reads. Its support search, optimizer and random generator differ from Python. It retains the whole library in packed memory for overlap queries. A 15-base internal seed beginning after the first six bases is checked in both orientations. It must contain all four letters. The query's first six bases do not enter the agreement check. For supporting reads extending at least five bases before the query, require 21 exact aligned bases or at least 24 with at most one mismatch. Supporting reads of 30 to 45 bases may also extend one to four bases before the query. These closer starts require 23 exact bases or at least 26 with at most one mismatch. A matching T near a supporting fragment end may itself reflect conversion. The native scorer estimates background T/C disagreement from complementary A/G observations outside the expected direction of damage, using one mismatch per 100 pseudo-observations in each direction. This combines sequence variation, base errors and overlap ambiguity. It assumes strand symmetry. It estimates the probability of conversion at the farthest agreeing offset from the fitted mixture. Each site receives one likelihood ratio comparing the observed supporting base under converted and unchanged target states. Multiple reads do not multiply this evidence. The log reports both control counts and smoothed disagreement rates. Co-starting reads never count as supporting reads. A supporting read may span both ends. Conflicts exclude a site. Multiple copies at the same relative start count once. Extremely repetitive seeds and saturated index buckets are skipped. The conditional model is approximate. Closely related genomes may supply matching sequence at the same relative position. Homologs can still yield misleading votes.

Peak memory grows with the number and length of reads. For 500 million eligible 60-base reads the main arrays are projected at approximately 19.2 GiB with about 1.6 indexed ends per read. Allow additional memory for allocation overhead, wider directory blocks, co-running tools and input variation. Scores stream in input order. For very large runs use shell pipefail with compression and provision separate output space. Do not divide a single library into independent chunks for ranking, since cross-chunk overlaps would be lost. Rank separate libraries separately.
