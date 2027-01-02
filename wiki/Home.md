# fqdup

How many different fragments have we sequenced? We can start by counting pairs of reads. If the fragment is short enough, the two reads overlap and we can reconstruct its sequence. Now we have another problem. We may have sequenced several copies of the same fragment.

With fqdup we can do both analyses directly on the FASTQ files, before mapping to a reference or assembling the reads. We can also use the ends of the fragments to study DNA damage.

## Work through a library

In the [tutorial](Shotgun-and-capture.md) we use a shotgun library from the Yuka mammoth and a capture library from horse SD67. Have a look at the largest family in the mammoth. We have **105 reads** and the representative is only **21 bp** long. How confident are we that they all came from the same molecule?

[Install fqdup](Installation.md) · [Download the reads](Shotgun-and-capture.md#choose-an-example) · [Inspect the families](View.md)

## Start with your files

| I have | What can I do? |
|---|---|
| Two FASTQ files, R1 and R2 | [Merge the mates](Merge.md) and save the evidence for each base. |
| A merged FASTQ and its `evidence.bin` | [Group reads in their original order](Shotgun-and-capture.md#deduplicate-with-mate-support). |
| Just the merged FASTQ | [Sort the records and group copies](Shotgun-and-capture.md#start-from-merged-reads-alone). |
| Single reads with adapters | [Find where the insert ends](Trim.md). |
| Reads from one library, before grouping | [Examine the ends](Damage.md) and [check whether we can separate reads by damage](Split.md). |
| A `.fqcl` file | [Look up a family](View.md) or [read its membership and counts](cluster-format.md). |

## Understand a result

* [How much overlap do we need?](Merge-algorithm.md) Try placing the same two reads at different distances.
* [Which base do we keep when the mates disagree?](Consensus.md) Compare the two quality scores.
* [Could this difference be a PCR error?](PCR-Error-Correction.md) Count how often we see it, where it occurs and which observations support it.
* [What changes after capture?](Family-models.md) Consider two independent fragments from the same target.

[All commands](Usage.md) · [Algorithms](Algorithm.md) · [Memory and runtime](Performance.md) · [Merge benchmarks](Merge-benchmarks.md)
