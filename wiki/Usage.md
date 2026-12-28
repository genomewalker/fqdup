# Usage

## Command index

**Core pipeline**

| Command | Purpose | Docs |
|---------|---------|------|
| `fqdup merge` | Join overlapping mates, clip adapters and trim unmerged reads | [[Merge]] |
| `fqdup extend` | Extend merged reads via de Bruijn graph assembly | [[Extend]] |
| `fqdup sort` | External merge sort by read ID | [[Sort]] |
| `fqdup derep` | Damage-aware hashing + PCR error correction | [[Derep]] |

**Utilities**

| Command | Purpose | Docs |
|---------|---------|------|
| `fqdup profile` | Standalone damage/library-type diagnostic | [[Damage]] |
| `fqdup trim` | Remove 5'/3' adapter stub remnants | [[Trim]] |
| `fqdup split` | Classify reads as damaged/undamaged, no dedup | [[Split]] |
| `fqdup view` | Inspect `.fqcl` cluster genealogy files | [[View]], [[cluster-format]] |

**Internal / dev**

| Command | Purpose | Docs |
|---------|---------|------|
| `fqdup gen` | Synthetic FASTQ generator with configurable damage, for testing | [[Gen]] |
| `fqdup consensus` | Per-cluster consensus FASTQ from `.fqcl` — currently disabled (WIP refactor) | [[Consensus]] |

## Prerequisites

### Paired-end input

Run [merge](Merge.md) once per library. Keep the four FASTQ files.
The remaining examples use `merged.fq`. The paired `r1.fq` and `r2.fq`
and the singleton file `orphan.fq` preserve unmerged reads. Add
`--debug` to save `outcomes.jsonl`, with one entry per
input pair.

```bash
fqdup merge -1 library_R1.fastq.gz -2 library_R2.fastq.gz -o new_library
```

If you already have merged reads, skip this command and substitute your
FASTQ path for `new_library/merged.fq` below.

### Merge and keep mate support

If you plan to deduplicate merged fragments with their original base support,
use this pair of commands instead of the standard merge and sort steps.

```bash
fqdup merge -1 R1.fq.gz -2 R2.fq.gz -o paired --derep-evidence
fqdup derep -i paired/merged.fq -o dedup.fq.gz --evidence paired/evidence.bin
```

Pass the two outputs directly to [derep](Derep.md#protecting-rare-changes-with-the-original-reads).
Sorting, trimming, extending or subsetting the reads invalidates the pairing.

### Sort and extension options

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
## After merging

For the usual workflow, continue with sorting and deduplication. Use
`fqdup profile` to investigate suspected residual adapter stubs first.

### Step 0 (optional): trim adapter stubs

```bash
fqdup profile -i new_library/merged.fq
# Only if the profile warrants stub removal in a double-stranded library
fqdup trim -i new_library/merged.fq -o merged.trimmed.fq.gz
```

`fqdup profile` reports whether enriched terminal hexamers were detected and
what fraction of reads carry them. If stubs are found, run `fqdup trim` to
remove them before extension. `fqdup trim` handles the adapter stubs that end up
at the start of ultra-short collapsed reads that have read into the ligation
junction. If you run this step, sort `merged.trimmed.fq.gz` in the next command.

**DS libraries only.** Single-stranded (SS) libraries built with the CircLigase
protocol (Gansauge & Meyer) ligate only a 3′ adapter; the 5′ end of each
molecule is native ancient DNA with no P5 ligation junction. No `CTCTTC` stub
can form and `fqdup profile` will not detect 5′ stubs in SS data. Skip this
step for SS libraries.

### Sort and deduplicate

```bash
fqdup sort -i new_library/merged.fq -o sorted.fq.gz --max-memory 8G
fqdup derep -i sorted.fq.gz -o dedup.fq.gz --extend
```

Omit `--extend` for direct deduplication. To reuse extensions, replace it with
`--extended extended.sorted.fq.gz`. The two files must describe the same reads
in the same order. Supply merged originals and their extensions, never R1 and R2.

Set `--min-length` to override the 16-base minimum.

PCR error correction is **on by default**. Damage-aware hashing is **off by
default**, if you run DART or mapDamage on the fqdup output, enabling it would
distort per-position damage frequencies (only the most-damaged representative is
retained per cluster). Enable with `--damage collapse` only when accurate
unique-molecule counting matters more than downstream damage estimation.

When `--damage collapse` is given, Pass 0 scans all reads and logs the estimated
damage parameters before deduplication starts:

```
Pass 0: damage estimation, 5582073 reads processed (5582073 total)
  5'-end: d_max=0.099 lambda=0.246 bg=0.487
  3'-end: d_max=0.020 lambda=0.069 bg=0.509
  Masked positions: 1 (1 bp each end)
  Expected mismatches (L=91): 1.44, 99th-pct tolerance: 5
```

Reads that differ only at masked terminal positions then hash identically and
collapse into the same cluster, recovering pairs split by post-mortem
deamination.

Phase 3 (PCR error correction) runs after Pass 1: any cluster with count ≤ 5
that differs from a high-count cluster (≥ 50× its count) by exactly one
substitution outside the damage zone is absorbed as a PCR copying error.
C↔T and G↔A mismatches are never absorbed.

On the 5.6 M-read input with `--damage collapse` enabled, the full run completes
in about 33 seconds and reduces to roughly 3.5 M unique clusters.

---

## Common invocations

### Standard deduplication (non-aDNA)

For modern DNA, disable damage estimation and error correction explicitly:

```bash
fqdup sort -i reads.fq.gz -o reads.sorted.fq.gz --max-memory 32G
fqdup derep -i reads.sorted.fq.gz -o reads.deduped.fq.gz --min-length 30 --damage off
```

### Reuse existing extensions

```bash
fqdup derep -i sorted.fq.gz -e extended.sorted.fq.gz -o dedup.fq.gz
```
### Manual damage parameters

If damage parameters are already known from a mapDamage2 or DART run, supply
them directly and skip Pass 0:

```bash
fqdup derep \
  -i sorted.fq.gz -o dedup.fq.gz \
  --min-length 30 --damage collapse \
  --damage-dmax5 0.35 --damage-lambda5 0.40 \
  --damage-dmax3 0.15 --damage-lambda3 0.30 \
  --mask-threshold 0.05
```

### Strand-specific deduplication

By default, a read and its reverse complement hash to the same cluster
(appropriate for single-stranded libraries). Disable this for protocols where
strand matters:

```bash
fqdup derep -i sorted.fq.gz -o dedup.fq.gz --extend --no-revcomp
```

---

## All options

### `fqdup extend`

| Flag | Description | Default |
|------|-------------|---------|
| `-i FILE` | Input merged FASTQ (.gz or plain) | required |
| `-o FILE` | Output extended FASTQ | required |
| `-k N` | k-mer size, odd 5–31 | 17 |
| `--min-count N` | Minimum edge support to include a k-mer | 2 |
| `--max-extend N` | Maximum bases added per side | 100 |
| `--threads N` | Worker threads | all cores |
| `--min-qual N` | Exclude bases below this Phred quality | 20 |
| `--library-type auto\|ds\|ss` | Damage model library type | auto |
| `--no-damage` | Skip damage estimation; no masking | off |
| `--mask-5 N` | Manually mask N bp at 5' end (skips Pass 0) | - |
| `--mask-3 N` | Manually mask N bp at 3' end (skips Pass 0) | - |
| `--mask-threshold FLOAT` | Excess damage threshold for terminal masking | 0.05 |
| `--damage-sample N` | Reads sampled for damage estimation (0=all) | 1000000 |
| `--bbhash` | Build BBHash MPHF for O(1) lookup (saves RAM, slower) | off |
| `--no-damage-qc` | Disable adapter/hexamer QC report | off |
| `--damage-qc-scan-reads N` | Reads sampled for adapter-stub detection (0=all) | 1000000 |
| `--damage-clip-pass MODE` | `off` \| `report` \| `refit` | report |

Added bases receive quality `#` (Phred 2). Reads with no clean interior k-mers
are written unchanged.

### `fqdup sort`

| Flag | Description | Default |
|------|-------------|---------|
| `-i FILE` | Input FASTQ (.gz or plain) | required |
| `-o FILE` | Output FASTQ | required |
| `--max-memory SIZE` | Memory budget (e.g. `64G`, `16G`) | required |
| `-p N` | Sort threads | all cores |
| `-t DIR` | Temp directory for chunk files | `.` |
| `-N` | Natural sort (numeric read-ID suffixes) | off |
| `--fast` | Uncompressed chunk intermediates | off |

### `fqdup profile`

Accepts single-end/merged input (`-i`) or raw paired-end reads (`-1`/`-2`).

| Flag | Description | Default |
|------|-------------|---------|
| `-i FILE` | Single-end / merged input FASTQ (.gz or plain) | — |
| `-1 FILE -2 FILE` | Paired-end raw reads (R1 → 5' counters, R2 → 3' counters) | — |
| `-p N` | Worker threads | all cores |
| `--library-type auto\|ds\|ss` | Override library-type detection | auto |
| `--mask-threshold FLOAT` | Mask positions where excess P(deam) > T | 0.05 |
| `--tsv FILE` | Write per-position frequency table as TSV | - |
| `--json FILE` | Write full damage profile as JSON | - |
| `--html FILE` | Write interactive damage report as self-contained HTML | - |
| `--length-bins SPEC` | Length-stratified damage: `auto`, `N`, or `e1,e2,...` | off |
| `--adapter-scan-reads N` | Reads sampled for adapter-stub detection (0=all) | 1000000 |

See [[Damage]] for full output description and typical workflow.

### `fqdup split`

Classify reads as damaged or undamaged **without deduplication**. Runs damage
profile estimation (Pass 0), builds the LLR split model, then streams the
input once. The input does **not** need to be sorted. Useful for splitting
already-deduplicated reads or for a quick pre-filter before `fqdup derep`.

| Flag | Description | Default |
|------|-------------|---------|
| `-i FILE` | Input FASTQ (raw or .gz); does not need to be sorted | required |
| `--out-damaged FILE` | Write damaged reads here | - |
| `--out-undamaged FILE` | Write undamaged reads here | - |
| `--library-type ds\|ss\|auto` | Override library-type detection | auto |
| `--split-model auto\|bulk\|empirical` | Split model: auto uses empirical when d_max5>0.01, else bulk | auto |
| `--split-threshold FLOAT` | LLR threshold for damaged call | 0.0 |
| `--damage-deam-sample N` | Max reads scanned for Pass 0 damage estimation | 5000000 |
| `-t N` | Threads (I/O capped at 16) | all cores |

At least one of `--out-damaged` / `--out-undamaged` is required.

### `fqdup derep`

`-o` is optional when `--out-damaged`/`--out-undamaged` are given. Use `--help-advanced` for the full errcor/damage/PCR knob list.

| Flag | Description | Default |
|------|-------------|---------|
| `-i FILE` | Sorted input FASTQ | required |
| `-o FILE` | Output deduplicated FASTQ | - |
| `--extend` | Build and group by extensions | off |
| `-e, --extended FILE` | Group by supplied extensions in the same order | off |
| `--min-length N` | Drop shorter reads during the final pass | 16 |
| `--max-length N` | Drop reads longer than N bp at ingestion | 0 (off; ≥ `--min-length`) |
| `-c FILE` | Cluster statistics (gzipped TSV) | off |
| `--out-damaged FILE` | Write LLR-classified damaged reads | - |
| `--out-undamaged FILE` | Write LLR-classified undamaged reads | - |
| `--split-threshold FLOAT` | LLR threshold for damaged/undamaged split | 0.0 |
| `--split-model auto\|bulk\|empirical` | Split model selection | auto |
| `--cluster-format FILE` | Write `.fqcl` cluster genealogy | off |
| `--prior-fqcl FILE` | Load existing cluster counts for plain derep only | - |
| `--no-revcomp` | Disable reverse-complement collapsing | off |
| `--damage off\|report\|collapse` | Damage mode (`collapse` = use in clustering; distorts per-pos rates) | report |
| `--library-type auto\|ds\|ss\|unknown` | Library type for damage model | auto |
| `--damage-dmax N[,N]` | Manual d_max override e.g. `0.21,0.13` for 5',3' (skips fit) | - |
| `--damage-dmax5 FLOAT` | Manual d_max 5' end | - |
| `--damage-dmax3 FLOAT` | Manual d_max 3' end | - |
| `--damage-lambda FLOAT` | Manual decay constant both ends | - |
| `--damage-lambda5 FLOAT` | Manual decay constant 5' end | - |
| `--damage-lambda3 FLOAT` | Manual decay constant 3' end | - |
| `--damage-bg FLOAT` | Background substitution rate | 0.02 |
| `--mask-threshold FLOAT` | Mask when excess P(deam) > T | 0.05 |
| `--damage-scan N` | Reads sampled for QC + adapter scan (0=all) | 1000000 |
| `--damage-deam-sample N` | Reads sampled for d_max/lambda fit (0=all) | 5000000 |
| `--damage-clip-pass MODE` | `off` \| `report` \| `refit` | report |
| `--no-error-correct` | Disable Phase 3 PCR error correction | off |
| `--errcor-rescue-indels` | Syncmer-indexed indel rescue (ed≤2) | off |
| `--pcr-cycles INT` | PCR cycles for D_eff estimate | 0 (auto) |
| `--pcr-efficiency FLOAT` | Efficiency per cycle, 0–1 | 1.0 |
| `--pcr-error-rate FLOAT` | Substitution rate per base per doubling | 5.3e-7 |
| `--errcor-min-parent INT` | Min count to index as parent | 3 |
| `--errcor-max-h2-count INT` | Max child count eligible for H=2 absorption | 2 |
| `--errcor-snp-threshold FLOAT` | SNP veto: sig/parent_count threshold | 0.20 |
| `--errcor-snp-min-count INT` | SNP veto: min absolute sig_count | 1 |
| `--errcor-bucket-cap INT` | Pair-key bucket size cap | 0 (unlimited) |
| `--errcor-empirical` | Empirical posterior-odds model | **on** |
| `--errcor-legacy-veto` | Revert to pre-T5.8 count-ratio veto | off |
| `--errcor-singleton-qual-min INT` | Block absorption when mismatch Phred ≥ N (non-damage) | 25 |

### `fqdup view`

Inspect cluster genealogy files from `fqdup derep --cluster-format`.

| Flag | Description | Default |
|------|-------------|---------|
| `FILE` | Input `.fqcl` file | required |
| *(no flags)* | Print summary header (total clusters, members, edges) | — |
| `--cluster N` | Render ASCII tree for cluster N | — |
| `--staircase N` | Per-node mismatch grid for cluster N | — |
| `--bundle [--end-k K]` | Group clusters by start+end k-mer; K controls anchor length | K=16 |
| `--bundle-staircase HEX` | Render mismatch staircase across one bundle (hex bundle key) | — |
| `--min-bundle-size N` | Skip bundles with fewer than N clusters | 2 |
| `--top-members N` | List top N clusters by member count | — |
| `--top-edges N` | List top N clusters by edge count | — |
| `--dump-members` | Emit TSV: `cluster_id\tmember_id` for all clusters | — |
| `--member-of FASTQ` | Emit TSV: `read_name\tcluster_id` for every read in FASTQ | — |
| `--json` | Emit structured JSON (schema `fqdup.view.v1`) | — |
| `--html PATH` | Write self-contained HTML visualisation (top 50 clusters) | — |
