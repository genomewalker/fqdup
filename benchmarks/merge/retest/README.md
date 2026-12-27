# Merge retest, 27 December 2026

These tables record historical runs. The current package is `fdffacffdcebf36f`.
The [writer comparison](writer/README.md) measures the change from the serial
writer. The earlier binaries are not bundled with this release.

[Results](RESULTS.md) · [Wiki](../../../wiki/Merge-benchmarks.md) · [Profile settings](../profiles.tsv)

The candidate is Balanced Ends `8becc7d63974b7e5`.
The previous package is `13a0b3cd9bd70204`. The earlier
[holdout M](../holdout-m/protocol/protocol.md) remains closed. This retest
uses the reusable development libraries F and two real libraries. The
older F control `d4a7c0195e08f13e` in the historical profile list is replaced
by the candidate. The other 19 profiles use the original binaries and arguments.

## Check the tables

From this directory, with Ruby and CSV installed, run

```bash
sha256sum --quiet -c SHA256SUMS
ruby report.rb | diff -u RESULTS.md -
```

The report checks the 80 library scores, 240 F timings, 64 real runs
including warm-ups, competitor hashes and agreement with the previous
package's F scores. Per-library scores include correct-only, wrong-only,
conflicting and omitted positions, retained adapter bases and exclusions.
A wrong-only position has coverage but no correct call in any output.
An omitted position has no surviving call. Tool-specific trimming affects
both counts. Compare trimming policies before interpreting either measure.

## Repeat the simulated comparison

Use the four original [F libraries and truth files](../reference/truth.sha256).
See the [environment and input layout](../README.md) for executable paths.
Set `FQDUP` and `PARENT` to the two absolute binary paths, each with its
packaged helpers. Set `AR3`, `MERGER_BIN`, `MERGER_LIB`, `LEEHOM` and
`LEEHOM_OLD` as in the original protocol. Set `LEE_LIB` to the GCC 13
runtime library directory for leeHom 1.3.1. Use fresh output directories.

```bash
bash panel.sh "$PANEL" "$OUT" "$SCRATCH"
bash compare.sh "$PANEL" "$OUT" "$SCRATCH" > paired.sha256
diff -u fq-fastq.sha256 paired.sha256
```

`panel.sh` updates the package pin in a temporary copy of the historical
driver. It checks all competitor binary hashes before calling the original
scorer. `compare.sh` regenerates the previous package's four FASTQ channels
per library and compares them byte for byte with the candidate's scored files.

The F benchmark used CPUs 80–95 on a shared node, local NVMe scratch
and a starting one-minute load average of 86 on 96 logical CPUs. The driver
rotated profile order across libraries and repetitions.
Repetition one supplied the predictions. Every run includes startup and
file output. The host was shared and busy. The programs use their published
thread settings, which differ. These times describe small jobs. The initial
leeHom 1.3.1 launches failed at the dynamic loader (missing GLIBCXX_3.4.32).
Only its 12 cases ran separately with GCC 13.2 libstdc++ and the same executable
and settings. No failed attempt contributes a timing. See [times](times.tsv)
and [executable hashes](binaries.tsv).

[Prediction hashes](predictions.sha256) cover the first successful output
set used for scoring. Compressed streams and program metadata can differ
between runs. Compare decoded counts. All 76 competitor library rows except
the four from leeHom 1.2.15 matched [the archived F scores](../reference/scores.tsv).
That profile has no fixed seed in the original protocol. It reconstructed
345,740 fragments exactly this time, 11 fewer than before. The seeded
leeHom 1.3.1 reproduced all four rows. The new fqdup scores match the
[previous package](../holdout-m/dev/paired.tsv) on all four F libraries.

## Repeat the large-input timing

Use the first 10 million pairs from each Ellesmere library, with filenames
as in [real.sha256](real.sha256). This is the Task 27 extraction. Supply 16 distinct physical cores and at
least 48 GiB of RAM for the programs and RAM-backed working files.

```bash
bash throughput.sh "$REAL" "$LARGE_OUT" /dev/shm
cp "$LARGE_OUT/times.tsv" "$OUT/real.tsv"
ruby report.rb "$OUT"
```

The driver checks the plain inputs, generates gzip level 1 with pigz,
and writes uncompressed FASTQ. R2 is standard on DS and shortened on SS
for both tools. AR3 3.0.2 uses Mott 0.01, minimum overlap and merge
threshold 11, mismatch rate 0.08 and no poly-X trimming. The fqdup evidence
arm adds only `--derep-evidence`. Every warm-up checks the four FASTQ
outputs against default fqdup for both fqdup alternatives. Plain and gzip
outputs must also agree. Timing includes writing the extra evidence file.

An initial timing attempt on the shared development host passed the standard
R2 adapter to SS. We stopped it and excluded that entire attempt. All reported
large-input timings come from a single new allocation on dandycmpn01fl with
the correct adapter per library. Each arm rotates through the run order.
The memory sampler measures the process tree during timing. Its peaks can
miss short allocations. Files held in tmpfs also consume memory beyond PSS.
The earlier three-tool experiment used the complete SS gzip streams.
Real reads have no known truth in this experiment.

The 16 physical cores were 22, 23 and 28–41. The starting one-minute
load average was 17.01. The [input checksums](inputs.sha256) include the
gzip encodings. [Executable checksums](real-tools.sha256) cover the
launchers used in the large runs. The [FASTQ checksums](real-fastq.sha256)
cover all four channels per library. Each warm-up produced 529,197,256
evidence bytes on DS and 415,999,009 on SS when enabled.
