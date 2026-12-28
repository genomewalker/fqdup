# Command guide

For a complete run with example data, follow the
[shotgun and capture tutorial](Shotgun-and-capture.md). Use `fqdup COMMAND --help`
to check the options available in your installation.

## Command index

| Command | When to use it |
|---|---|
| [merge](Merge.md) | Join overlapping mates, clip adapters and trim unmerged reads. |
| [profile](Damage.md) | Check the library preparation, terminal damage and adapter remnants. |
| [sort](Sort.md) | Order merged reads by ID for standard deduplication. |
| [derep](Derep.md) | Choose a representative for each retained sequence family. |
| [view](View.md) | Inspect counts and membership in a [cluster file](cluster-format.md). |
| [trim](Trim.md) | Remove residual adapter stubs identified in the profile. |
| [split](Split.md) | Separate reads by their damage score. |
| [extend](Extend.md) | Build longer sequence contexts for grouping fragments with shifted ends. |
| [gen](Gen.md) | Generate synthetic FASTQ for testing. |

## Before deduplication

**With mate evidence**, give `derep` the original `merged.fq` and the
`evidence.bin` from the same run. Sorting or trimming the FASTQ breaks
the link to the original observations.

**With merged reads alone**, finish any trimming first. Sort the resulting
FASTQ by read ID. For automatic extension, pass `--extend` to `derep`.
For [extensions you already have](#reuse-existing-extensions), the original
and extended records must have matching IDs in the same order.

If you have full inserts and both original mates, see the
[three-file workflow](Derep.md#protecting-rare-changes-with-the-original-reads).

## Common invocations

### Standard deduplication (non-aDNA)

Use `--damage off` to skip the damage fit. PCR correction stays on unless
you add `--no-error-correct`.

```bash
fqdup sort -i reads.fq.gz -o reads.sorted.fq.gz --max-memory 32G
fqdup derep -i reads.sorted.fq.gz -o reads.deduped.fq.gz --min-length 30 --damage off
```

### Reuse existing extensions

```bash
fqdup derep -i sorted.fq.gz -e extended.sorted.fq.gz -o dedup.fq.gz
```

### Manual damage parameters

For `--damage collapse`, supply library-specific parameters to set the
terminal mask directly. The example values below are illustrative.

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

## Option reference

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

See [Damage](Damage.md) for full output description and typical workflow.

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

`-o` is optional when `--out-damaged`/`--out-undamaged` are given. Use `--help-advanced` for the full set of correction and damage options.

| Flag | Description | Default |
|------|-------------|---------|
| `-i FILE` | Input FASTQ in the [required order](Derep.md#choose-an-input) | required |
| `--evidence FILE` | Mate support from the same merge in original record order | off |
| `--mate1 FILE --mate2 FILE` | Both raw mates sorted by ID, as an alternative to `--evidence` | off |
| `--family-model MODE` | [Family grouping rules](Derep.md#other-family-models) | guarded with mate evidence, otherwise standard |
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
