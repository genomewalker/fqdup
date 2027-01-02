# fqdup

Use fqdup to merge paired reads, check DNA damage and remove likely PCR duplicates before alignment, assembly or translation. You only need the FASTQ files.

[Install fqdup](Installation.md) · [Shotgun tutorial](Shotgun-and-capture.md) · [Commands](Usage.md)

## Start with your files

| Input | Task |
|---|---|
| R1 and R2 | [Merge paired reads](Merge.md) |
| Single reads with adapters | [Trim the adapters](Trim.md) |
| Reads from one library | [Estimate damage](Damage.md) or [split the reads](Split.md) |
| Merged FASTQ with `evidence.bin` | [Deduplicate with mate support](Shotgun-and-capture.md#deduplicate-with-mate-support) |
| Merged FASTQ alone | [Sort and deduplicate](Shotgun-and-capture.md#start-from-merged-reads-alone) |
| A `.fqcl` file | [Inspect families](View.md) or [read the file format](cluster-format.md) |

## Methods

[Algorithms](Algorithm.md) · [Overlap and clipping](Merge-algorithm.md) · [Consensus](Consensus.md) · [PCR errors](PCR-Error-Correction.md) · [Family models](Family-models.md)

## Performance

[Memory and runtime](Performance.md) · [Merge benchmarks](Merge-benchmarks.md)
