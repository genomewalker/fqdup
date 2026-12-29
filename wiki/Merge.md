# fqdup merge

[How merging works](Merge-algorithm.md) · [Compare 11 programs](Merge-benchmarks.md) · [Installation](Installation.md)

Run `fqdup merge` once per library. It reconstructs fragments from
overlapping mates, clips read-through adapters and trims reads that
remain separate. Other copies of a fragment can help resolve an uncertain
base, and the library influences where trimming stops. If you split a
library across jobs, concatenating the results can give different
sequences or trim boundaries.

The examples use Balanced Ends `fdffacffdcebf36f`. Record the merger
version and the adapter message on standard error for each library.

## Run one library

Check the installation and version first.

```bash
fqdup merge --check
fqdup merge --version
```

Decide before merging whether you will need the original mates to assess
rare changes during deduplication. To save their support alongside the
merged reads, run

```bash
fqdup merge -1 library_R1.fastq.gz -2 library_R2.fastq.gz -o new_library \
  --derep-evidence
```

Omit `--derep-evidence` to skip the extra pass if you only need FASTQ
output. Choose a new output directory for each run. Its parent must
already exist and be writable.

| Option | What to supply |
|---|---|
| `-1`, `--read1` | First mates, in input order |
| `-2`, `--read2` | Second mates, in the same order |
| `-o`, `--output` | New output directory. `--output-dir` is an alias |
| `--adapter2` | Optional R2 adapter sequence as read, at least 12 A/C/G/T bases |
| `--derep-evidence` | Save support from the original mates in `evidence.bin` for guarded deduplication |
| `--scratch-dir` | Existing writable directory for temporary files |
| `--debug` | Save one decision per pair and print stage timings |
| `--check`, `--version` | Verify the installation or print the merger version |
| `-h`, `--help`, `--help-advanced` | Show usage or the adapter and trimming assumptions |

Use named options for every path. Each input must be a nonempty four-line
FASTQ file, either plain or gzipped. Use uppercase `ACGTN`, one Phred+33
quality character per base and Unix line endings, including a final newline.
The first whitespace-delimited identifier in each header must match its
mate. A trailing `/1` on R1 and `/2` on R2 is allowed. Keep pairs synchronized
when filtering upstream.

## Choose adapters

With the standard R1 adapter `AGATCGGAAGAGCACACGTCTGAACTCCAG`, fqdup
can distinguish two R2 adapters. It samples up to the first 2,048 pairs.
Starting at base 12 of each R1, it looks for an exact match to the first
12 adapter bases. A single match in that region marks a possible end of
the insert. At the same offset in R2, fqdup compares the next 12 bases
with the start of each sequence below.

| R2 form | Sequence |
|---|---|
| Standard | `AGATCGGAAGAGCGTCGTGTAGGGAAAGAG` |
| Shortened | `GGAAGAGCGTCGTGTAGGGAAAGAGTGTA` |

If neither R2 start matches anywhere in the sample, fqdup reports that
it will use standard R2. This can happen when few reads extend beyond
the insert. If different pairs support both starts, automatic detection
stops. Check for mixed preparations and process each library separately.

When the preparation record identifies the R2 adapter, you can bypass
detection. For example, use the shortened adapter with

```bash
fqdup merge --read1 library_R1.fastq.gz --read2 library_R2.fastq.gz \
  --adapter2 GGAAGAGCGTCGTGTAGGGAAAGAGTGTA --output short_r2
```

The detector assumes standard R1. Supplying `--adapter2` changes only R2.
Adapter choice alone cannot establish library preparation or UDG treatment.
Use the preparation record when interpreting terminal damage.

## What happens to a pair?

1. **Place the reads.** fqdup reverse-complements R2 and checks the
   overlap before trimming by quality. It can recognize adapter sequence
   beyond a short insert. A very short overlap requires extra evidence.
2. **Build a consensus.** An accepted pair yields one sequence in R1
   orientation. Other copies in the library can resolve uncertain bases.
   Duplicate records remain separate until deduplication.
3. **Trim surviving mates.** A Mott score with threshold 0.01 selects
   the initial high-quality interval. The paired-end model can keep more
   sequence at some 3′ ends and less at others. A pair can yield two
   mates, one surviving mate or no output.

See the [decision rules and worked examples](Merge-algorithm.md) for
the difference between clipping an adapter, rejecting an overlap and
removing a low-quality tail. The separate [trim command](Trim.md) can
remove residual adapter stubs from already merged reads.

## Read the output

After a successful run the output directory contains four uncompressed
FASTQ files. Any of them can be empty. For example, if all pairs merge,
only `merged.fq` contains reads.

| File in `new_library/` | Unit | How to use it |
|---|---|---|
| `merged.fq` | One record per merged pair | Keep the original order with `evidence.bin`. Otherwise sort by ID before deduplication |
| `r1.fq` and `r2.fq` | Two records per surviving unmerged pair, one in each file | Keep these files paired and in matching order |
| `orphan.fq` | One record per pair with a single surviving mate | Process as single-end reads |
| `evidence.bin` | Only with `--derep-evidence`. One support byte per merged base and 16 bytes of framing | Guarded deduplication of `merged.fq` |
| `outcomes.jsonl` | Only with `--debug`. One JSON object per input pair, in input order | Audit decisions, including pairs with no surviving read |

For a pair count, use just one of `r1.fq` and `r2.fq`. A pair with one
surviving read contributes one record to `orphan.fq` and none to either
mate file.

To include pairs with no surviving read, add `--debug` to your chosen
merge command. The flag leaves FASTQ contents unchanged. This example
keeps both the decision log and mate evidence. Run it in place of the
first merge command.

```bash
fqdup merge -1 library_R1.fastq.gz -2 library_R2.fastq.gz -o new_library \
  --derep-evidence --debug
```

From the output directory’s parent, subtract each surviving category
from the number of logged decisions. The remainder counts pairs with
no output.

```bash
(
  set -eu
  cd new_library
  records() {
    awk 'END {
      if (NR % 4) exit 1
      print NR / 4
    }' "$1"
  }
  pairs=$(wc -l < outcomes.jsonl)
  merged=$(records merged.fq)
  paired=$(records r1.fq)
  test "$paired" -eq "$(records r2.fq)"
  single=$(records orphan.fq)
  absent=$((pairs - merged - paired - single))
  test "$absent" -ge 0
  printf 'input=%d merged=%d paired=%d singleton=%d no_output=%d\n' \
    "$pairs" "$merged" "$paired" "$single" "$absent"
)
```

Check that `input` matches the original pair count. Two runs can yield
the same number of merged reads while retaining different terminal bases.
Before changing a pipeline, compare fragment lengths, terminal base
retention and damage profiles on representative libraries.

## Continue with merged fragments

Inspect the [merged fraction](Shotgun-and-capture.md#check-the-profile)
before deduplication. If you saved `evidence.bin`, pass it to
[guarded deduplication](Derep.md#protecting-rare-changes-with-the-original-reads)
with `merged.fq` in its original order. Sorting or filtering first breaks
the correspondence between reads and support scores.

```bash
fqdup derep -i new_library/merged.fq -o dedup.fq.gz --evidence new_library/evidence.bin
```

If you kept only the merged FASTQ, sort by ID before running `derep`.

```bash
fqdup sort -i new_library/merged.fq -o sorted.fq.gz --max-memory 1G
fqdup derep -i sorted.fq.gz -o dedup.fq.gz
```

### What the evidence file contains

With `--derep-evidence`, fqdup reads the finished consensus and original
mates in parallel before publishing the directory. For gzip inputs it
reuses the decompressed files. Repeated R1 headers can make it impossible
to assign a merged read to its original pair. If the assignment is
ambiguous, the evidence writer stops.

The binary file uses one byte per merged base plus 16 bytes per file.
It stores the support score at each position. A base corrected to a call
absent from both mates receives zero support. A checksum binds the scores
to the headers, bases, qualities and order of `merged.fq`. Keep the two
files together and run `derep` before filtering or reordering the FASTQ.

## Plan scratch space

By default, fqdup writes temporary files beside the destination.
If the results belong on network storage, you can keep the intermediate
files on local disk. Set `TMPDIR` to an existing writable directory
on that disk before running this example.

```bash
fqdup merge -1 library_R1.fastq.gz -2 library_R2.fastq.gz \
  -o local_work_result --scratch-dir "${TMPDIR:?Set TMPDIR to local scratch}"
```

Allow room for decompressed inputs, intermediate data and results in scratch.
The output parent also needs space for all requested outputs during publication.
RAM-backed scratch (tmpfs) counts against the job's memory budget. Peak
process RSS alone will underestimate that budget.

## If a run fails

| Symptom | Action |
|---|---|
| Runtime check fails or the helper cannot launch | Keep the entire installed `bin/` directory together. Check the [installation requirements](Installation.md) and rerun `fqdup merge --check`. |
| Output already exists | Choose a new directory. Existing results are protected against overwrite. |
| Mate ID or pair count mismatch | Verify lane, file order, header suffixes and paired filtering. Sorting each mate independently can break pairing. |
| Ambiguous repeated R1 header with `--derep-evidence` | Check for repeated headers in the original inputs. If you disambiguate names, update both mates consistently before merging again. |
| Invalid or truncated record | Check gzip integrity, final newline, sequence alphabet and quality length. |
| Scratch or publication fails | Check both filesystems for free space and write permissions. Verify the process exit status before using results. |

For other builds, check `fqdup merge --help` on the installed binary.

[How overlap decisions work](Merge-algorithm.md) · [Compare programs](Merge-benchmarks.md)
