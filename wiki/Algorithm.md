# Algorithm

## fqdup merge

The [merge algorithm](Merge-algorithm.md) explains how fqdup places
overlapping reads, checks short matches against alternative placements,
calls consensus bases and selects the 3′ ends of surviving mates.
The [merge benchmarks](Merge-benchmarks.md) measure both fragment
recovery and per-base errors across all output files.

## fqdup extend

`fqdup extend` builds a self-referential de Bruijn k-mer graph from the merged
reads and extends each read outward from both ends. It runs three passes:

**Pass 0: damage estimation.** Samples the first 500k reads (configurable via
`--damage-sample`) to fit an exponential decay model to C→T and G→A frequencies.
Identifies terminal positions where excess damage exceeds `--mask-threshold`
(default 0.05). These positions are masked in Pass 1 to exclude damaged k-mers
from the graph. Pass 0 is skipped when `--no-damage` or `--mask-5`/`--mask-3` are
given.

**Pass 1: k-mer graph construction.** Streams all reads and inserts every
interior k-mer (excluding masked terminal positions) into an oriented k-mer
store. Oriented storage: for each canonical k-mer K, both K and RC(K) are
inserted so that left-extension is equivalent to a right-walk on the reverse
complement. This avoids separate forward/reverse traversal logic.

Key properties of the graph:
- **Exact 2-bit k-mer keys** (no hashing, no collision risk). k≤31 fits in a
  single `uint64_t`. Two separate stores are NOT kept, one canonical store
  covers all orientations.
- **Low-complexity filter**: k-mers with fewer than 3 distinct 2-mers (e.g.
  homopolymers) are discarded. This prevents spurious extensions in repetitive
  regions.
- **Minimum count filter**: k-mers with edge support below `--min-count`
  (default 2) are discarded after counting.
- **KMC3-in-RAM approach**: k-mer observations are accumulated in sharded
  append buffers, then sorted and reduced in place. Sorting uses an LSB
  radix sort (8-bit digits, ceil((2k+7)/8) passes) — 3–5× faster than
  `std::sort` for large uint64_t arrays where memory bandwidth dominates.
  On DS4 (198 M reads): 6.7 B observations × 8 bytes demand-paged during
  accumulation; after finalize: 1.644 B distinct k-mers × 16 bytes = 26 GB.
  Peak RSS 41 GB.
- **Per-shard prefix index**: 2^12 bucket directory reduces binary search
  depth from 19 to 7 during Pass 2 lookups (default). BBHash MPHF lookup
  is available via `--bbhash` but is slower for typical dataset sizes due
  to cache-miss overhead; use it only when RAM is critically constrained.

**Pass 2: extension and output.** Extends each read via a 3-stage pipeline:
reader → work queue → N worker threads → done queue → writer with reorder
buffer (to preserve input order).

Each worker applies the following algorithm to one read:
1. Find the rightmost clean (unmasked) k-mer as the right anchor; find the
   leftmost clean k-mer as the left anchor.
2. Walk right from the right anchor along the k-mer graph. A step is taken only
   when the transition is **reciprocally unique**: K→K' is unique AND the
   back-edge K'→K is also unique (unitig walk). Walk stops at `--max-extend`
   bases added.
3. Repeat in the reverse direction for left extension (implemented as a
   right-walk on the reverse complement).
4. n_skip logic: anchoring at position p re-derives L−(p+k) in-read bases
   before producing new sequence, anchoring never extends past the read end.
5. Reads with no clean interior k-mer are written unchanged.

Added bases receive quality `#` (Phred 2). Original base qualities are
preserved.

---

## fqdup sort

The sort is a standard external merge sort. The input is streamed and
accumulated into memory-limited chunks; each chunk is sorted in-place using
parallel `std::sort` and written to disk. Once all chunks are flushed, a
priority-queue k-way merge produces the single sorted output stream.

Chunks are gzip-compressed on disk by default. With `--fast`, chunks stay
uncompressed, roughly 3× faster I/O at the cost of 3× more temporary disk
space. For a 25 M-read library on NFS, the sort completes in about 20 seconds
with `--fast`; without it, closer to 60 seconds.

Reads are sorted lexicographically by read ID (the portion of the `@` header
line before the first space). Natural-numeric sort (`-N`) is also supported for
IDs with numeric suffixes.

---

## Extension grouping inside fqdup derep

With `--extend` the built-in extension graph first creates an ordered FASTQ.
With `--extended FILE` that FASTQ comes from the caller. The grouping pass
checks paired IDs and record counts, then indexes the canonical 128-bit
extension hash and length. It stores a count, original length and row index
per group. A strictly longer original replaces the representative.

The second pass emits the chosen original records in input order to a private
file. Each row has a 32-bit weight. Carrying these weights by row avoids
overwriting group counts when different extensions choose identical originals.
Both serial and parallel indexing sum the weights of surviving representatives.
The extension index is released before biological deduplication.
## fqdup derep

`derep` takes a single sorted FASTQ (either directly from `fqdup sort` or
the merged-read output of extension grouping) and runs up to four phases depending
on which options are active.

**Pass 0** (with `--damage collapse`) scans all reads to estimate the ancient DNA
damage model. It measures the T/(T+C) frequency at each of the first 15 5'-end
positions and the A/(A+G) frequency at the corresponding 3'-end positions.
Background rates come from the middle third of each read. A coverage-weighted
OLS fit in log-space (positions 1–9) gives the exponential decay parameters
`d_max` and `lambda` for each end. Position 0 is excluded because in sorted
files the most abundant reads appear first, which can skew terminal composition.
Lambda is clamped to [0.05, 0.5].

After fitting, positions where the observed damage excess exceeds
`--mask-threshold` are stored in a boolean array. All subsequent hashing uses
this precomputed array, no exponential evaluation at hash time.

**Pass 1** streams the input and builds the index. For each read, the sequence
is optionally masked (neutral bytes at C/T in masked 5' positions, G/A in
masked 3' positions), then hashed to a canonical fingerprint. New fingerprints
get a new index entry; existing fingerprints increment the count. Each unique
cluster's sequence is also stored in a 2-bit packed arena for Phase 3 (since
error correction is on by default).

**Phase 3** applies [PCR error correction](PCR-Error-Correction.md) to the
indexed families. The standard model evaluates nearby sequences using their
abundance and recurrence. With [mate support](Derep.md#protecting-rare-changes-with-the-original-reads),
the guarded model also checks the bases observed by the original reads.

**Pass 2** streams the input again and writes each read whose record position
is the representative of a non-absorbed cluster.

---

## Canonical hashing

All three subcommands use the same canonical hash:

```
canonical_hash(seq) = min(XXH3_128(seq), XXH3_128(revcomp(seq)))
```

Taking the minimum of the two 128-bit hashes means that a molecule sequenced
from either strand maps to the same fingerprint, forward and reverse-complement
reads collapse into the same cluster. The fingerprint key also includes the
sequence length to reduce false collisions between reads of different lengths
that happen to share a hash value. Using the full 128-bit hash reduces the
collision probability to ~1.5×10⁻²³ at 100 M reads.

[XXH3](https://github.com/Cyan4973/xxHash) exceeds 20 GB/s on modern
hardware with excellent distribution. The hash map is `ska::flat_hash_map`
(open-addressing, robin-hood probing), giving cache-friendly O(1) average-case
lookup and insert.

---

## Memory model

The index grows with unique clusters, not total reads. For libraries with high
duplication rates this makes a substantial difference.

| Component | Size | Example (5.6 M reads, 37% dup) |
|-----------|------|-------------------------------|
| `derep` index | ~40 bytes × N_unique | ~140 MB (3.5 M unique) |
| SeqArena (default on) | ~0.25 × L_avg bytes × N_unique | ~80 MB (3.5 M × 91 bp) |

The SeqArena uses 2-bit packed encoding (A=00, C=01, G=10, T=11), storing
each base in 2 bits rather than 8, approximately 4× more compact than ASCII.
Sequences containing ambiguous bases (N) are stored but flagged ineligible;
they participate in deduplication but are skipped during Phase 3 error correction.
Use `--no-error-correct` to skip Phase 3 and avoid allocating the arena entirely.

For extension grouping, the index similarly grows with unique pairs, not total pairs.
