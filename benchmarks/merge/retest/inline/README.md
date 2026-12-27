# Inline mate support

The experiment compares complete merge commands on two real libraries
of 10 million pairs each. Within each row the same 16 physical cores run all three arms
in rotation. Each arm gets one warm-up followed by three measurements.
The input digests and adapter sequences match the [December retest](../README.md).

- Default runs package 4e54a35f8fc4757f without evidence.
- Replay runs fdffacffdcebf36f (local commit 43222ef) with --derep-evidence.
- Inline runs 4e54a35f8fc4757f with --derep-evidence.

Wall and CPU times are medians. The paired columns give replay / inline.
PSS and scratch report the largest sampled values across the three timed
runs. PSS covers the process tree. Scratch includes staged outputs and
temporary files. With tmpfs the job also needs memory for scratch.

The driver checks the warm-up outputs across arms and input encodings.
The published FASTQ checksums are in ../real-fastq.sha256 and the evidence
checksums in ../writer/support.sha256. This test measures I/O and timing.
The merger and its decision rules are unchanged.

Use the parent directory's input layout and dependencies. Point FQDUP at
the installed candidate and PARENT at the previous installation. Keep
each runtime directory next to its executable. On a shared node with
16 allocated physical cores and RAM-backed scratch, run

    bash compare.sh "$REAL" "$OUT" /dev/shm
    ruby report.rb "$OUT"

Use a fresh output directory. To reproduce the table from the saved runs

    sha256sum --quiet -c SHA256SUMS
    ruby report.rb | diff -u RESULTS.md -

## Decision and run provenance

Keep the parallel replay writer. Computing support during assembly
avoids a second read of both mates. Corrections can change consensus
calls and some pairs join late, so the inline writer saves a private
journal and reads it alongside the final merged FASTQ. That check
keeps the original FQME v1 checksum and clears support for calls absent
from both mates. The journal adds more RAM-backed scratch than the
reduction in process memory. Inline took less CPU time but did not
reduce elapsed time in any of the four comparisons.

The experimental implementation is on the local perf/inline-mate-support
local branch at 4e70586a2513cada6bb319670bbf4b0a40101836. Replay is 43222ef.
The installed CLI hashes are in tools.sha256. Default and inline use
the same CLI. The generated evidence still occupies one byte per
merged base plus 16 bytes per file.

All measurements were made on dandycmpn21fl on 27 December 2026.
Job 25654267 supplied the first three input conditions. Its starting
one-minute load average was 122.11. A prototype benchmark ran on
disjoint cores for part of that allocation. The sampler lost a process
during /proc directory enumeration in the last condition. We discarded
the incomplete SS gzip block, handled that process-exit race and
repeated the whole block in job 25654290 on a second set of 16 cores
on the same node (load 111.86 at start, 109.53 at end). Compare arms
within rows. Three timed repeats on a shared node cannot resolve small
differences reliably.

All four warm-up FASTQ hashes per arm and condition matched the
archived real-data hashes. Both evidence-enabled arms also matched
the archived evidence hashes for both input encodings. For another
run, compare logs/<library>.<format>.<arm>.0.sha256 and the .0.support
digests with the respective files above. Hashing is outside timing.
