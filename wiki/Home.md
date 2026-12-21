# fqdup

Merge, profile and deduplicate ancient DNA reads. Start with [[Merge]]
for paired FASTQ or [[Usage]] for previously merged reads.

---

## Background

Standard deduplication identifies duplicate reads by exact sequence match. Two
reads are duplicates if and only if they are identical. This works for modern
DNA, but ancient DNA has two properties that break this assumption.

**Post-mortem deamination.** Cytosine residues in ancient DNA spontaneously
deaminate to uracil over time, producing C→T substitutions at the 5' end and
G→A substitutions at the 3' end (the complement on the reverse strand). The
rate is highest at the terminal positions and decays exponentially toward the
interior. Two reads from different original ancient molecules at the same genomic locus
may therefore differ at position 1 — one molecule was deaminated at that site,
the other was not — and an exact-match deduplicator counts them as distinct.
The true unique molecule count is inflated.

**PCR errors.** Library amplification introduces substitution errors at a low
but nonzero rate (~10⁻⁷ per base per doubling for high-fidelity polymerases).
A molecule amplified 30 cycles has ~10⁹ copies (2³⁰); a single early copying
error propagates into a cluster of slightly-wrong copies. These clusters tend
to have low read counts relative to the correct sequence, but they survive
exact-match deduplication as apparent unique molecules.

Both effects push in the same direction: more apparent unique sequences than
there are true unique molecules. For ancient DNA studies that count unique
molecules to estimate coverage or population size, this matters.

---

## How fqdup addresses this

`fqdup` adds two steps on top of standard deduplication, each targeting one
source of false positives.

**Damage-aware hashing.** Before hashing, positions where the empirically
observed deamination rate exceeds a threshold are replaced with a neutral byte.
Two reads that differ only at a masked terminal position then produce the same
hash and collapse into the same cluster. The mask is derived from the data
itself (Pass 0) by [libtaph](https://github.com/genomewalker/libtaph), which
runs the same exponential decay model as DART and mapDamage2 together with a
7-model BIC library-type classifier. fqdup consumes libtaph's finalized
`SampleDamageProfile` and computes its own `mask_pos[]` from the finalized
per-position frequencies and `--mask-threshold`; it does not re-implement the
core terminal damage estimation or the library-type classifier. Length-stratified
estimation and the context-aware C→T fit are available through libtaph and are
exposed by the standalone `fqdup profile` subcommand, but the Pass 0 path used
by `fqdup derep` and `fqdup extend` runs a single global fit. See
[[Damage-Aware-Deduplication]].

**PCR error correction.** After the deduplication index is built (Pass 1),
Phase 3 identifies clusters with low read count that differ from a high-count
cluster by exactly one substitution in the interior (outside the damage zone).
These are almost certainly PCR copying errors. The count ratio threshold
(default 50×) ensures only unambiguous cases are absorbed. See
[[PCR-Error-Correction]].

The two steps are complementary: damage masking handles terminal variation from
deamination; error correction handles interior variation from PCR. Neither
alone is sufficient.

---

## Pipeline overview

Start with [paired reads](Merge.md) or an existing file of merged
fragments. For paired input, check [how fqdup decides whether to join
a pair](Merge-algorithm.md) and [how the methods compare](Merge-benchmarks.md).
Keep unmerged reads for analyses that include longer molecules.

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
## Wiki pages

**Core pipeline**

| Page | Contents |
|------|----------|
| [[Merge]] | Merge overlapping mates, trim surviving reads and audit per-pair decisions |
| [Merge algorithm](Merge-algorithm.md) | Overlap likelihood, consensus and quality trimming |
| [Merge benchmarks](Merge-benchmarks.md) | 21 profiles from 11 programs, plus speed and memory on real libraries |
| [[Extend]] | fqdup extend: de Bruijn graph extension algorithm, CLI, benchmarks |
| [[Sort]] | fqdup sort: external merge sort by read ID |
| [[Derep]] | fqdup derep: damage-aware hashing and PCR error correction |

**Utilities**

| Page | Contents |
|------|----------|
| [[Damage]] | fqdup profile: standalone damage profiler, inspect d_max, library type, mask positions |
| [[Trim]] | fqdup trim: remove 5'/3' adapter stub remnants |
| [[Split]] | fqdup split: classify reads as damaged/undamaged, no deduplication |
| [[View]] | fqdup view: inspect .fqcl cluster genealogy files |

**Internal / dev**

| Page | Contents |
|------|----------|
| [[Gen]] | fqdup gen: synthetic FASTQ generator with configurable damage patterns, for testing |
| [[Consensus]] | fqdup consensus: per-cluster consensus FASTQ from .fqcl — currently disabled (WIP refactor) |

**Reference**

| Page | Contents |
|------|----------|
| [[Installation]] | Build from source, dependencies |
| [[Usage]] | Tutorials and options for all subcommands |
| [[Algorithm]] | Sorting, extension grouping and deduplication |
| [[Damage-Aware-Deduplication]] | The deamination model, empirical masking, and symmetry |
| [[PCR-Error-Correction]] | Phase 3: 4-way pigeonhole H≤2 Hamming search |
| [[cluster-format]] | .fqcl binary format: cluster genealogy, edges, reconstruction |
| [[Performance]] | Benchmarks and memory usage |

---

## Quick reference

### Full ancient DNA pipeline

```bash
fqdup merge -1 library_R1.fastq.gz -2 library_R2.fastq.gz -o new_library
fqdup sort -i new_library/merged.fq -o sorted.fq.gz --max-memory 8G
fqdup derep -i sorted.fq.gz -o dedup.fq.gz --extend
```

Omit `--extend` for direct deduplication. To reuse extensions, replace it with
`--extended extended.sorted.fq.gz`. The two files must describe the same reads
in the same order. Supply merged originals and their extensions, never R1 and R2.
### Standard (no ancient DNA)

```bash
fqdup sort -i reads.fq.gz -o reads.sorted.fq.gz --max-memory 64G
fqdup derep -i reads.sorted.fq.gz -o reads.deduped.fq.gz --min-length 30 --no-error-correct
```
