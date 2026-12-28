# fqdup

fqdup merges paired reads, profiles ancient DNA damage and groups duplicate
sequences before alignment. Use it on one shotgun or capture library at a time.

[Install fqdup](Installation.md) → [Work through a shotgun or capture example](Shotgun-and-capture.md)

## Where to start

| I have | Next step |
|---|---|
| Paired FASTQ files | [Merge the pairs](Shotgun-and-capture.md#merge-the-pairs) |
| Merged reads and `evidence.bin` | [Check the profile](Shotgun-and-capture.md#check-the-profile), then [deduplicate with mate support](Shotgun-and-capture.md#deduplicate-with-mate-support) |
| Merged reads alone | [Sort by read ID and deduplicate](Shotgun-and-capture.md#start-from-merged-reads-alone) |
| A cluster file | [Inspect family counts and membership](View.md) |

## How fqdup makes decisions

- [Merging](Merge-algorithm.md) explains how fqdup chooses an overlap, resolves
  disagreements between mates and trims reads that remain separate.
- [Damage profiling](Damage.md) explains the terminal substitution patterns used
  to infer library preparation and estimate damage.
- [Deduplication](Derep.md) explains when similar reads form a family and how
  evidence from both mates can preserve a rare sequence. The
  [PCR model](PCR-Error-Correction.md) gives the decision rules.

[Command guide](Usage.md) · [Merge benchmarks](Merge-benchmarks.md) · [Memory and runtime](Performance.md)
