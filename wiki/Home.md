# fqdup

Merge paired reads, check DNA damage and remove likely PCR duplicates before alignment, assembly or translation. You only need the FASTQ files.

[Install fqdup](Installation.md) · [Shotgun tutorial](Shotgun-and-capture.md) · [Command reference](Usage.md)

## Start with your files

| Input | Command | How it works |
|---|---|---|
| R1 and R2 | [merge](Merge.md) | [Overlap and clipping](Merge-algorithm.md) · [Mate consensus](Consensus.md) |
| Single or merged reads | [trim](Trim.md) | [Adapter stubs](Trim.md#stub-selection-and-clipping) · [Single-end reads](Trim.md#raw-single-end-reads) |
| One library | [profile](Damage.md) | [Damage curves](Damage.md#reading-a-terminal-curve) · [Library type](Damage.md#library-type-detection) |
| Reads and a damage model | [split](Split.md) | [Double-stranded](Split.md#double-stranded-libraries) · [Single-stranded](Split.md#single-stranded-libraries) · [Joint](Split.md#joint-evidence) |
| Merged reads with or without mate evidence | [derep](Derep.md) | [Grouping](Derep.md#algorithm) · [Family models](Family-models.md) · [PCR correction](PCR-Error-Correction.md) |
| Unsorted FASTQ | [sort](Sort.md) | [External sort](Sort.md#external-merge-sort) |
| Reads with different endpoints | [extend](Extend.md) | [Sequence extension](Extend.md#algorithm) |
| Family file (`.fqcl`) | [view](View.md) | [Family tree](View.md#read-the-tree) · [File format](cluster-format.md) |
| Template sequence | [gen](Gen.md) | [Read simulation](Gen.md#generating-a-read) |

## Methods

[Algorithm overview](Algorithm.md) · [Merge algorithm](Merge-algorithm.md) · [Damage masking](Damage-Aware-Deduplication.md) · [Choosing a family representative](Consensus.md#which-sequence-represents-the-family)

## Performance

[Memory and runtime](Performance.md) · [Merge benchmarks](Merge-benchmarks.md)
