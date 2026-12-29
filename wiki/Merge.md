# fqdup merge

[How merging works](Merge-algorithm.md) · [Compare 11 programs](Merge-benchmarks.md) · [Installation](Installation.md)

`fqdup merge` reconstructs fragments from overlapping mates. It clips
read-through adapters and trims the mates that remain separate. Use one
invocation per library. Other reads in that library can affect uncertain
calls and trim boundaries, so merging independent chunks and concatenating
the results can change the output.

This guide covers Balanced Ends `fdffacffdcebf36f`. Check the installed
version before reproducing a result.

## Run one library

```bash
fqdup merge --check
fqdup merge --version
fqdup merge -1 library_R1.fastq.gz -2 library_R2.fastq.gz -o new_library
```

The first two commands check the runtime and identify the merger. Record the
version and the adapter message printed on standard error. Use a fresh output
path for each run. Its parent directory must already exist and be writable.

| Option | What to supply |
|---|---|
| `-1`, `--read1` | First mates, in input order |
| `-2`, `--read2` | Second mates, in the same order |
| `-o`, `--output` | New output directory. `--output-dir` is an alias |
| `--adapter2` | Optional R2 adapter sequence as read, at least 12 A/C/G/T bases |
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

The standard R1 adapter is `AGATCGGAAGAGCACACGTCTGAACTCCAG`. In the first
2,048 pairs (or all pairs in a smaller input), fqdup looks for the first
12 bases of that adapter after at least 11 bases of R1. A unique hit in
that search region gives a boundary. At the same offset in R2, fqdup
checks the first 12 bases of these sequences.

| R2 form | Sequence |
|---|---|
| Standard | `AGATCGGAAGAGCGTCGTGTAGGGAAAGAG` |
| Shortened | `GGAAGAGCGTCGTGTAGGGAAAGAGTGTA` |

If neither start matches, the command reports the fallback to standard R2.
This can happen when few fragments read through into adapter. If both starts
match, processing stops. Separate mixed preparations before merging. When the
adapter is known, supply the sequence explicitly. For example, for the
shortened R2 adapter use

```bash
fqdup merge --read1 library_R1.fastq.gz --read2 library_R2.fastq.gz \
  --adapter2 GGAAGAGCGTCGTGTAGGGAAAGAGTGTA --output short_r2
```

Adapter detection does not identify library preparation or UDG treatment.
Check the preparation record before interpreting damage. For a nonstandard
R1 adapter, check compatibility before using this workflow.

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

The command publishes four uncompressed FASTQs together after processing
succeeds. FASTQ streams can be empty.

| File in `new_library/` | Unit | How to use it |
|---|---|---|
| `merged.fq` | One record per merged pair | Sort and deduplicate reconstructed fragments |
| `r1.fq` and `r2.fq` | Two records per surviving unmerged pair, one in each file | Keep these files paired and in matching order |
| `orphan.fq` | One record per pair with a single surviving mate | Process as single-end reads |
| `evidence.bin` | Only with `--derep-evidence`. One support byte per merged base and 16 bytes of framing | Guarded deduplication of `merged.fq` |
| `outcomes.jsonl` | Only with `--debug`. One JSON object per input pair, in input order | Audit decisions, including pairs with no surviving read |

To count pairs, count the records in **one** of the two unmerged mate files.
For a full accounting check, run the following **instead of** the first
example. The debug flag leaves FASTQ contents unchanged.

```bash
fqdup merge -1 library_R1.fastq.gz -2 library_R2.fastq.gz -o new_library --debug
```

In the parent directory, count each pair once.

```bash
(
  set -eu
  cd new_library
  records() { awk 'END { if (NR % 4) exit 1; print NR / 4 }' "$1"; }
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

Compare `input` with the original number of pairs. Counts describe yield.
They cannot establish whether a merge is correct. Before changing an
established pipeline, compare length distributions, terminal base retention
and damage profiles on representative libraries.

## Continue with merged fragments

Choose one path. The [tutorial](Shotgun-and-capture.md#check-the-profile) shows
how to inspect the merged fraction before deduplication.

**If you requested `--derep-evidence`**, keep the original file order for
[guarded deduplication](Derep.md#protecting-rare-changes-with-the-original-reads).

```bash
fqdup derep -i new_library/merged.fq -o dedup.fq.gz --evidence new_library/evidence.bin
```

**If you have only the merged FASTQ**, sort by ID first.

```bash
fqdup sort -i new_library/merged.fq -o sorted.fq.gz --max-memory 1G
fqdup derep -i sorted.fq.gz -o dedup.fq.gz
```

### What the evidence file contains

With `--derep-evidence`, fqdup reads the completed consensus and original mates in parallel
ranges before publishing the directory. It reuses the decompressed backing
files for gzip inputs. Ordinary runs skip this step.

The binary file uses one byte per merged base plus 16 bytes per file.
It stores the support score at each position. A base corrected to a call
absent from both mates receives zero support. A checksum binds the scores
to the headers, bases, qualities and order of `merged.fq`. Keep the two
files together and run `derep` before filtering or reordering the FASTQ.

## Plan scratch space

By default, working files live beside the destination. For a network
destination, use local disk for scratch. In this example `TMPDIR` must point
to an existing writable directory with enough space.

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
| Invalid or truncated record | Check gzip integrity, final newline, sequence alphabet and quality length. |
| Scratch or publication fails | Check both filesystems for free space and write permissions. Verify the process exit status before using results. |

For other builds, check `fqdup merge --help` on the installed binary.

[How overlap decisions work](Merge-algorithm.md) · [Compare programs](Merge-benchmarks.md)
