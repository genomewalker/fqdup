# Reproduce the merge comparisons

## Current merger

See the [December retest](retest/README.md) for Balanced Ends `8becc7d63974b7e5`,
all 19 competitor profiles and the cost of saving mate evidence.

## Independent holdout M

See the [21-profile comparison](../../wiki/Merge-benchmarks.md) for
Balanced Ends `57aaa2e94653c07d` (packaged as `13a0b3cd9bd70204` after removing local build paths). Rebuild the [holdout M tables](holdout-m/RESULTS.md)
from archived counts and timings with Ruby and CSV. From the repository root, run

```bash
(cd benchmarks/merge/holdout-m && ruby tables.rb | diff -u RESULTS.md -)
```

The frozen report calls the tested merger **candidate** (`fqdup56`) and
the earlier build **staged** (`fqdup`). The [protocol](holdout-m/protocol/protocol.md)
predates promotion to the default. This check needs no FASTQ inputs.
Regenerating predictions requires the original simulation inputs and tool versions.

## Historical development leaderboard

The rest of this guide describes the older F panel and the original
three-tool timing run. The reads, builds and timing design differ from
holdout M. Use this section only to reproduce those earlier results.

[Leaderboard](LEADERBOARD.md) · [Study design and limits](../../wiki/Merge-benchmarks.md)

## Rebuild the tables

From the repository root, use Ruby 3 with CSV, JSON and zlib. This step
reads only the checked-in tables. It needs no sequencing data or merger
binaries.

```bash
cd benchmarks/merge
sha256sum -c SHA256SUMS
ruby leaderboard.rb | diff -u LEADERBOARD.md -
ruby full.rb --summary
ruby check.rb
```

An empty diff means the published tables match the measurements. The full
panel supplies 240 timings and 80 quality rows. The large real-data
comparison supplies [18 timings](reference/runs.tsv) and [six yield rows](reference/yield.tsv).
Each ranking uses its own metric. There is no weighted overall score.

## Full comparison on the F panel

The [leaderboard](LEADERBOARD.md) covers 20 configurations of 11 programs,
counting AdapterRemoval 2 and 3 separately. Both leeHom releases are shown.
The [profile list](profiles.tsv) gives each quality-trimming policy. The
[driver](all-tools.sh) specifies the complete commands. No parameters were
chosen from panel F.

### Requirements

Use a Linux allocation with 16 logical CPUs. The reference run requested
24 GiB. Keep about 4 GiB free in the output directory for logs and the
first round of native predictions. The F panel layout is described below.
Install the following executables in advance.

| On PATH | Version or configuration |
|---|---|
| `fqdup`, `adapterremoval3`, `leeHom` | As in the three-tool run below. Set `LEEHOM` and `LEEHOM_OLD` to different executable paths for 1.3.1 and 1.2.15. |
| `fastp`, `vsearch` | 1.1.0 and 2.29.1 |
| `AdapterRemoval`, `bbmerge.sh`, `java` | 2.3.4 and BBMap 39.26 with Java and an 8 GiB heap |
| `NGmerge`, `pear`, `flash2`, `SeqPrep` | 0.3, 0.9.6, 2.2.00 and 1.3.2 |

For a separate environment containing AdapterRemoval 2, the older
leeHom, BBMap, Java, NGmerge, PEAR, FLASH2 and SeqPrep, set `MERGER_BIN`
to its bin directory and `MERGER_LIB` to its shared-library search path.
Keep the first two rows on PATH or use the overrides below. The driver
requires the staged fqdup build. Check the executable hashes in
[reference/binaries.tsv](reference/binaries.tsv). A shell script hash
does not identify the entire Java runtime.

### Commands

From `benchmarks/merge`, set the paths and run

```bash
set -euo pipefail
export LEEHOM=/path/to/1.3.1/bin/leeHom
export LEEHOM_OLD=/path/to/1.2.15/bin/leeHom
PANEL=/path/to/F
SCRATCH=/path/to/local/scratch
bash all-tools.sh --inputs "$PANEL" --scratch "$SCRATCH" --output full
diff -u reference/binaries.tsv full/binaries.tsv
bash score-all.sh --inputs "$PANEL" --predictions full
diff -u reference/scores.tsv full/scores.tsv
ruby full.rb --run full > full.md
```

The driver verifies the panel hashes, stages each pair of input files
on local storage, and runs each tool once per round for three rounds.
Starting positions rotate between rounds and libraries. It preserves
round one for scoring. Scoring runs separately and never contributes
to wall time. The 240 timings in [times.tsv](reference/times.tsv) include
startup and file creation. Rank uses the sum of four median wall times,
one median per library. Short runs include a large fraction of setup time.
Some tools are serial. AdapterRemoval 2 uses one worker with seed 1729.
The two leeHom versions differ in compression settings. Version 1.3.1
uses gzip level zero, while 1.2.15 uses its own default.

The scorer reads native output channels. It joins both AdapterRemoval 2
collapsed files, reverse-complements PEAR's unassembled reverse mate and
checks for unexpected fastp singletons. For fastp correction and BBMerge
ECCT, trimming is off and the retained mate starts at offset zero. The
scorer keeps any substitutions. The two leeHom rows exclude failed reads.
Older tables sometimes included failures as a diagnostic view of the same
run. That view is not a separate method.

[Per-library counts](reference/scores.tsv) record eligible pairs, missed
merges and retained adapter bases as well as coordinate errors. Each
library must account for 100,000 inputs per tool. The reporting script
checks the existing three-tool controls when regenerating the reference.

## Three-tool comparison on large real libraries

The separate real FASTQ comparison covers fqdup, AR3 Mott 0.01 and
leeHom 1.3.1. The F-panel times above should not be extrapolated to
10 million pairs.

Run from `benchmarks/merge` on Linux with Bash, Ruby 3, gzip, GNU coreutils,
awk, taskset and readable `/proc` memory counters. The reference allocation
had 16 logical CPUs. The commands below run the tools sequentially inside
an existing allocation. Use a new result directory for each run.

The repository contains aggregate counts and checksums. Repeating the
original runs requires separate access to the Ellesmere FASTQs, the F
panel and the listed binaries.

| Program | Version | Executable on PATH | Optional override |
|---|---|---|---|
| fqdup | Balanced Ends `d4a7c0195e08f13e` | `fqdup` | `FQDUP` |
| AdapterRemoval | 3.0.2, build `e2c88ad` | `adapterremoval3` | `AR3` |
| leeHom | 1.3.1 | `leeHom` | `LEEHOM` |

Keep the fqdup helper directory beside the binary. The driver checks
the installed package and records the merger version. Set `LEE_LIB`
if leeHom needs a custom `LD_LIBRARY_PATH`. Each result records its host,
CPU affinity, versions, hashes, argument lists and logs. A different
Balanced Ends build gives a new comparison. Check the version as well as
the hash of the launcher.

### Real FASTQ timing

Provide a directory containing `ds/in1.fq.gz`, `ds/in2.fq.gz`,
`ss/in1.fq.gz` and `ss/in2.fq.gz`. The reference double-stranded files
contain the first 40,000,000 FASTQ lines of each mate, recompressed using
`pigz -n -1 -p6`. The single-stranded files are the complete original
gzip streams. For the reference run, stage the inputs and scratch on tmpfs
and allow room for both inputs and intermediate files. The original job
requested 48 GiB. Keep the output directory outside temporary storage.

```bash
REAL=/path/to/real
SCRATCH=/path/to/local/scratch
bash run.sh --mode time --inputs "$REAL" --scratch "$SCRATCH" --output timing
diff -u reference/real.sha256 timing/inputs.sha256
diff -u reference/tools.sha256 timing/tools.sha256
ruby leaderboard.rb --time timing
```

For your own data, skip the input hash comparison and check the adapter
settings in [run.sh](run.sh). It uses standard R1, standard R2 for `ds`
and shortened R2 for `ss`. Use both library directories. Do not mix the
new measurements into the reference tables.

Each tool runs three times, once in each position. The order is AR3,
fqdup, leeHom in round one, leeHom, AR3, fqdup in round two, and fqdup,
leeHom, AR3 in round three. Only the first round contributes yield.
The driver checks four-line FASTQ structure, quality lengths, mate totals,
fqdup decision counts and leeHom failed reads. It removes temporary read
files after counting them.

[time.rb](time.rb) uses a monotonic wall clock and samples process-tree
RSS, proportional memory and allocated working files about every 30 ms.
This portable reader replaces the cluster timing helpers used for the
published measurements. Sampling intervals, host load, storage and
processor topology affect timings and peaks. A run with a missing peak
cannot be ranked. Compare the output counts first.

### Simulated accuracy

The F development panel contains four libraries, each with 100,000 pairs.
Use `L1` through `L4`, each with `inputs/in1.fq`, `inputs/in2.fq` and
`truth/truth.jsonl`. Library seeds were 2026121881 through 2026121884,
with artificial sequence seed 2026121880. The input hashes identify the
panel. Seeds alone cannot reconstruct these files.

```bash
PANEL=/path/to/F
SCRATCH=/path/to/local/scratch
bash run.sh --mode truth --inputs "$PANEL" --scratch "$SCRATCH" --output accuracy
diff -u reference/truth.sha256 accuracy/inputs.sha256
diff -u reference/tools.sha256 accuracy/tools.sha256
diff -u <(LC_ALL=C sort reference/quality.tsv) <(LC_ALL=C sort accuracy/quality.tsv)
ruby leaderboard.rb --truth accuracy > accuracy.md
# After both runs
ruby leaderboard.rb --truth accuracy --time timing > my-results.md
```

[score.rb](score.rb) reads one JSON object per input pair. Each object has
a unique `id`, a `merged_target` sequence or null if the pair should stay
separate, and two `reads`. Each read contains its raw `sequence` and a
per-base `origins` array. Molecular bases carry `kind="molecule"`, a
zero-based fragment `coordinate` and a `truth_base` in the mate's orientation.
Non-molecular bases have a different `kind`. Read identifiers link the truth
to the passing outputs. The scorer excludes leeHom's QC failure streams.

For an unmerged read the scorer uses the fqdup `FQT` span when present.
Otherwise it requires a unique substring placement in the raw mate.
Ambiguity excludes the pair from coordinate counts only. Unplaceable reads,
unknown identifiers and conflicting outputs stop scoring. The
[metric definitions](../../wiki/Merge-benchmarks.md) explain the two
denominators.

## Verification

Run `ruby check.rb` to test native file handling, scoring, missing timing
rows and the [historical table in the wiki](../../wiki/Merge-benchmarks.md#historical-comparison-on-development-panel-f).
The checks use synthetic records and archived counts. No merger binaries are required.

The full run recorded 240 timed calls on one node. The scorer produced
80 quality rows and reproduced all 12 original per-library rows for
fqdup, AR3 Mott 0.01 and leeHom 1.3.1. The large real-data timings come
from the original three-tool comparison. The portable timing driver
was checked separately on two 100,000-pair subsets.
