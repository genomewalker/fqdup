# fqdup

**fqdup v2.3.0** · [Install on Linux](Installation.md) · [Commands](Usage.md) · [Release notes](https://github.com/genomewalker/fqdup/releases/tag/v2.3.0)

fqdup processes ancient DNA from shotgun and capture libraries directly in FASTQ format. It merges overlapping mates, measures terminal damage and groups likely PCR duplicates without a reference genome.

[Choose files for DART, de novo assembly or alignment](Shotgun-and-capture.md#choose-files-for-your-analysis).

## Start with your files

| What you have | Where to start |
|---|---|
| R1 and R2 from one library | [Merge the pairs and save mate evidence](Shotgun-and-capture.md#merge-the-pairs) |
| `merged.fq` and `evidence.bin` | [Keep the original order and group copies](Shotgun-and-capture.md#deduplicate-with-mate-support) |
| A merged FASTQ alone | [Check the ends, sort by ID and group copies](Shotgun-and-capture.md#start-from-merged-reads-alone) |
| Single-end reads | [Clip adapters and trim low-quality ends](Trim.md#raw-single-end-reads) |
| A cluster file from an earlier run | [Inspect a family](View.md) or [reuse its counts](cluster-format.md) |

## Work through a library

The [shotgun and capture tutorial](Shotgun-and-capture.md#choose-an-example) uses two public libraries. Choose the mammoth to follow a shotgun run or the horse to see how enrichment affects the interpretation of duplicate counts.

In the horse example, 131,618 merged fragments yield 124,240 representatives. Of the 7,378 records removed, **4,986 were too short**. Grouping explains the other 2,392. [Check the counts](Shotgun-and-capture.md#check-your-counts) before using a change in file size to infer duplication.

## Understand a result

- **A pair stayed separate.** [Trace a perfect 10-base match that fails](Merge-algorithm.md#a-perfect-match-that-fails) because another fragment length also fits.
- **T is common at the 5′ end.** [Read the terminal curve](Damage.md#reading-a-terminal-curve), then decide whether to [mask differences during grouping](Damage-Aware-Deduplication.md).
- **A rare sequence disappeared.** [Follow the search for a parent](PCR-Error-Correction.md#finding-parents-without-losing-eligible-matches) and check [what the original mates can establish](Family-models.md#what-the-original-mates-can-establish).
- **Two mergers gave different results.** Compare [exact fragments](Merge-benchmarks.md#fragment-recovery), [omitted positions and errors](Merge-benchmarks.md#base-retention-and-error) and [time on compressed reads](Merge-benchmarks.md#real-libraries-10-million-pairs-each).

[Methods overview](Algorithm.md) · [Memory and runtime](Performance.md) · [Source code](https://github.com/genomewalker/fqdup)
