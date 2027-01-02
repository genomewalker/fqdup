# Balanced Ends maintenance

[Command](../../wiki/Merge.md) · [Algorithm](../../wiki/Merge-algorithm.md) · [Benchmark](../../wiki/Merge-benchmarks.md)

CMake packages the pinned `0dcc24c3782147a0` runtime. Editing these
source snapshots alone does not change the installed merger.

| Decision | Source |
|---|---|
| Placement and competing alignments | `native/alignment.cpp` and `native/tail.inc` |
| Second placement check for disputed long inserts | [`native/expert.cpp`](native/expert.cpp) |
| Final copy vote and reversible calls | `guard.cpp`, `launch` and `../balanced_scratch.sh` |
| Consensus across related reads | `native/helpers/hot.inc` |
| Short-overlap odds and spanning reads | `trim/short_join.hpp`, `trim/crossing.inc` and `trim/junction.inc` |
| Mott interval and recovery | `trim/trim.cpp` and `trim/recovery.inc` |
| Marginal costs, budget and fallback | `trim/envelope.inc` and `trim/impl.inc` |

The installed command is `fqdup merge -1 R1.fq.gz -2 R2.fq.gz -o new_library`.
Its only runtime lives next to the executable. The version and runtime
checks are available through `fqdup merge --version` and `fqdup merge --check`.

Copy `launch` to the packaged `fqdup`. Remove any
absolute environment paths added by the compiler from the guard's runtime
search path. Keep `$ORIGIN/../runtime`. Recompute both entries in
`SHA256SUMS`, the hash of that manifest in `CONTENTS.sha256` and the archive
pin in `cmake/BalancedEnds.cmake`. Run `fqdup merge --check` on the packaged
build before comparing outputs.

## Where bytes change


1. The native stage records merged offsets before late insertions.
2. During the support pass, trim saves both mate offsets and lengths only
   for proposed late joins. Once support is final, it reads those records,
   decides each join once in input order and closes the insertion journal.
   The launcher starts the guard after that signal and consensus completion.
   Trim uses the same decisions during end recovery and mate output. These
   steps and outcomes processing may overlap the guard. Both processes must
   succeed before publication.
3. The guard checks the journal, reads the original merged stream in stripes
   and builds the correction index from those same bytes. It writes the
   insertions in stable order. Each stripe delays any write that might cross
   unread bytes. After the worker join it flushes boundary data. More than
   16 MiB of insertions selects a separate private destination to bound the
   delayed data. Budget scratch space for one additional merged file.
4. Insertions retain their original evidence class. Sparse exceptions and late
   agreement edits use translated offsets. Outcomes use a separate edit journal.
5. With `--derep-evidence`, the helper splits the final consensus and both
   original mate streams at the native anchor marks. It translates each
   merged offset using the insertion journal. Each worker joins by R1
   header and looks ahead to the next range's first header to reject
   ambiguous assignments across boundaries. The coordinator computes
   the chained checksum and writes support bytes in input order. In-flight
   blocks hold at most 96 MiB of merged fields and 48 MiB of support,
   plus input buffers. Oversize ranges stream serially. Both input paths
   use the same encoder in `derep_detail/mate_evidence.hpp`.

## Reproducing the helper update

The runtime archive in `vendor/` is pinned by `cmake/BalancedEnds.cmake`.
The runtime supplies compiled helpers. The native source snapshot needs the separate alignment libraries, headers and model objects from the release build.
This directory contains the sources for the guard, trim, native and launcher changes.
Use the release compiler on x86-64 Linux. From this directory run

```sh
tmp=$(mktemp -d)
c++ -std=c++20 -O3 -mavx2 -mpopcnt -pthread -I. native/helpers/cached.cpp -o "$tmp/cached"
c++ -std=c++17 -O3 -mavx2 -mpopcnt -pthread -I. -DXXH_INLINE_ALL evidence.cpp -o "$tmp/evidence"
c++ -std=c++20 -O3 -mavx2 -mpopcnt -pthread -ffp-contract=off -I. guard.cpp -o "$tmp/guard" -Wl,-rpath,'$ORIGIN/../runtime'
c++ -std=c++17 -O3 -mavx2 -mpopcnt -pthread -Wall -Wextra -Werror -Itrim -I. trim/trim.cpp -o "$tmp/trim"
```

The second placement check calls `merge_native_range` and the router
declared in `../merge_r8qkeep/`. The release object for `native/expert.cpp`
has SHA-256 `4623694655fbe90384d513613cafce07864e721e5bd8a41384e099d0715dcc1a`.
This identifies the object before linking. Its bytes depend on the compiler
and headers.

For the standalone layout test compile `tests/balanced_fused.cpp` from the
repository with C++20, AVX2, POPCNT and pthread support. Run the test in
a fresh temporary directory. It creates private fixtures. The
poly-G and complexity tests use an uninstalled reference executable.

Changing a runtime requires updating the vendor archive, both internal
manifests, the CMake digest, the component name and the CLI identity check.
Verify the installed package against frozen FASTQ and outcomes before use.

## Final copy vote

`native` leaves concordant mate calls for `guard.cpp`. The guard collects
all proposals against the unchanged inputs. For labelled pairs, `Membership`
adds each assignment bound once, rounded up to millionths, and requires
a total below 10,000 millionths. For unlabelled pairs, `Donors` compares
the raw measurements outside the disputed site and bounds the score
for any two donors. `Bucket` counts the indexed rows, including singletons
removed by the screen, and accumulates the squared key counts. Its depth
histogram counts rows in repeated keys. The last bin pools groups of
129 copies or more. `select_unlabelled` tracks the smallest remaining
allowance across the length and donor thresholds. It accepts a whole
depth at a time and stops before the first group that would exceed the
allowance. This takes a fixed 127 steps or fewer per insert length.
The default and both overrides use the same proposals.
`alleles.tsv` records the chosen action and both qualities.
See [the edit rule](../../wiki/Merge-algorithm.md#when-both-mates-support-the-original-base).

## Guard storage

Each stripe owns its input blocks. When a pending output range refers to
a block, the reader keeps the block immutable and takes another from the
stripe's free list. The last reference can return a block to that list.
Insertions own separate, exact-size storage and never enter the free list.
The 256-byte carry still covers every indexable sequence across a boundary.
All stripes finish reading before writes across stripe boundaries resume.

The length index allocates one page per observed length per worker and
flushes at 256 slots (8 KiB) or end of input. The on-disk slot layout,
per-length grouping and sequence checks are unchanged.

## Compressed input ownership

The native helper uses one decoder and one FASTQ reader per compressed
mate. The decoder owns the gzip stream, including member boundaries and
checksum checks. It fills at most three 256 KiB blocks ahead of the reader.
The reader copies only available bytes, finds the original 2,048-record
boundaries and writes the compact donor records in order before publishing
each batch. No separate packing worker is needed. A slot stays occupied
until the reader consumes its last byte. The decoder stops and joins before
its storage goes out of scope. Plain mates still use direct reads.

The balanced CLI test compares all five files in debug mode across plain and multi-member
gzip input, then rejects a late truncated trailer without publishing output.
