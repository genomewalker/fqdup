# Shotgun and capture tutorial

Start with one library and finish with one FASTQ record per retained sequence
family. The examples use a mammoth shotgun library and a horse capture library.
Both follow the same steps.

| Your input | Start here |
|---|---|
| Two synchronized FASTQ files | [Merge the pairs](#merge-the-pairs) |
| `merged.fq` and its matching `evidence.bin` | [Check the profile](#check-the-profile) |
| A merged FASTQ without mate evidence | [Start from merged reads alone](#start-from-merged-reads-alone) |

Process each library preparation separately, even for the same specimen.
If one library spans several lanes, combine the lanes in the same order
for R1 and R2. The commands below use three threads for profiling, sorting
and deduplication. Adjust `-p 3` to suit your machine.

## Choose an example

[Install fqdup](Installation.md) and open an empty directory for each run.
If you have your own data, substitute your filenames for `R1.fq.gz` and
`R2.fq.gz`. For an example, download both files from one row of the table
and save them under the filenames shown.

| Library | Run | Save as `R1.fq.gz` | Save as `R2.fq.gz` |
|---|---|---|---|
| Shotgun · Yuka mammoth | [SRR18349585](https://www.ebi.ac.uk/ena/browser/view/SRR18349585) | [Read 1](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR183/085/SRR18349585/SRR18349585_1.fastq.gz) | [Read 2](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR183/085/SRR18349585/SRR18349585_2.fastq.gz) |
| Capture · horse SD67 | [SRR17184560](https://www.ebi.ac.uk/ena/browser/view/SRR17184560) | [Read 1](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR171/060/SRR17184560/SRR17184560_1.fastq.gz) | [Read 2](https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR171/060/SRR17184560/SRR17184560_2.fastq.gz) |

## Merge the pairs

`paired` must be a new directory. The first command checks that fqdup can
find the files it needs for merging.

```bash
fqdup merge --check
fqdup merge -1 R1.fq.gz -2 R2.fq.gz \
    -o paired --derep-evidence
```

Open `paired/merged.fq` to inspect fragments reconstructed from overlapping
mates. Keep `paired/evidence.bin` beside it. This file records how strongly
the original reads support each consensus base.

The rest of the tutorial uses only the merged fragments. Save `paired/r1.fq`,
`paired/r2.fq` and `paired/orphan.fq` if your analysis also uses unmerged reads.
The [merge guide](Merge.md#read-the-output) explains how to account for every input pair.

## Check the profile

If you merged the reads earlier, replace `paired` with the directory
containing `merged.fq` and `evidence.bin`.

```bash
fqdup profile -i paired/merged.fq -p 3 \
    --json profile.json \
    --tsv profile.tsv
```

Check the number of reads used in the fit and compare the inferred library
preparation with the lab record. In the horse example, 131,618 pairs merged.
The profile used 120,432 fragments and skipped 11,186 shorter than 30 bases.
Those short fragments remain in `merged.fq`.

The [profile](Damage.md) suggests a double-stranded preparation for the mammoth
and a single-stranded preparation for the horse. These labels describe how
the library was made. Capture describes how fragments were selected.
Either preparation can undergo capture.

## Deduplicate with mate support

Run `derep` on the original merge output. Sorting, trimming, filtering or changing
the headers can break the match between the FASTQ and the evidence file.

```bash
fqdup derep -i paired/merged.fq -p 3 \
    -o dedup.fq.gz \
    --evidence paired/evidence.bin
```

Suppose a rare sequence differs from an abundant one at a single base.
If both mates cover the position and agree on the rare base, the
[guarded model](Derep.md#protecting-rare-changes-with-the-original-reads) can
keep the sequences separate. Both mates read the same fragment, so they
can also agree on a PCR error that arose before sequencing.

## Check your counts

For the four-line FASTQ records written by fqdup, these commands print the
number of merged fragments followed by the number of retained representatives.

```bash
awk 'END {print NR/4}' paired/merged.fq
gzip -dc dedup.fq.gz | awk 'END {print NR/4}'
```

| Run with fqdup v2.3.0 | Input pairs | Merged fragments | Representatives |
|---|---:|---:|---:|
| Mammoth · shotgun | 571,955 | 567,391 | 566,166 |
| Horse · capture | 336,135 | 131,618 | 124,240 |

The difference between the last two columns includes the default 16-base
length filter. In the horse library, `derep` excluded 4,986 short fragments.
It grouped the remaining 126,632 into 124,240 families. Grouping accounts for the other
2,392 records. In the mammoth
library, 105 fragments fell below the cutoff.

Use `dedup.fq.gz` for downstream work on the merged fraction. Keep the original pairs if you need to revisit a base
call. The [merge algorithm](Merge-algorithm.md#when-other-copies-can-change-a-base) can revise a call supported by
both mates when it compares copies of a short fragment.

---

## Start from merged reads alone

If you have already made `dedup.fq.gz`, skip this section. Otherwise,\nreplace `merged.fq` below with your filename. Start with the original merged reads, before deduplication.
If you still have both raw mates and full, ungapped inserts, first check
whether the [three-file input](Derep.md#choose-an-input) fits your data.

```bash
fqdup sort -i merged.fq \
    -o sorted.fq.gz -p 3 \
    --max-memory 1G
fqdup derep -i sorted.fq.gz -p 3 \
    -o standard.fq.gz
```

[Sort](Sort.md) orders the reads by ID. The standard model uses abundance and
recurrence to decide which nearby sequences to group. On the same two merged
files it retained 565,457 mammoth records and 124,413 horse records. Mate
support can change which sequences group together in either direction.

## Interpreting capture libraries

Enrichment concentrates reads at selected loci. Independent fragments can
share a sequence, and several copies can carry one early PCR error. The
number of representatives alone cannot tell you how many molecules entered
the library or whether a rare allele is genuine.

Use the same workflow for shotgun and capture. If you need to compare
grouping assumptions, [the experimental family models](Derep.md#other-family-models)
describe which variants each model protects and when a singleton can be lost.

[Inspect family membership](View.md) · [PCR error correction](PCR-Error-Correction.md) · [Merge benchmarks](Merge-benchmarks.md)
