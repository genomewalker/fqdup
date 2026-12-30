# Shotgun and capture tutorial

Start with paired FASTQ files from one shotgun or capture library. The examples follow overlapping pairs through merging, damage profiling and deduplication. Keep the unmerged reads alongside the reconstructed fragments. [Choose files for DART, assembly or alignment](#choose-files-for-your-analysis).

**First run?** [Download one example library](#choose-an-example) and follow the steps in order. With your own data, start at the row that matches your files.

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

Choose a new directory name for `paired` and allow space beside it for the decompressed inputs. The first command checks the installed merger and processor support.

```bash
fqdup merge --check
fqdup merge -1 R1.fq.gz -2 R2.fq.gz \
    -o paired --derep-evidence
```

Inspect `paired/merged.fq` for fragments reconstructed from overlapping mates. Keep `paired/evidence.bin` alongside it. When two fragments differ at one position, `derep` can use this file to check whether the original mates agreed there. Keep the two files together and in their original order.

The rest of the tutorial uses only the merged fragments. Save `paired/r1.fq`,
`paired/r2.fq` and `paired/orphan.fq` if your analysis also uses unmerged reads.
The [merge guide](Merge.md#read-the-output) explains how to account for every input pair.

## Check the profile

If you merged the reads earlier, replace `paired` with the directory
containing `merged.fq` and `evidence.bin`.

```bash
fqdup profile -i paired/merged.fq -p 3 -o preview
```

Open `preview/profile.html`. Check how many fragments contributed to the fit before interpreting the damage estimate. Of the 131,618 merged horse fragments, 120,432 contributed and 11,186 fell below the default 30-base cutoff. Those shorter fragments remain available to `derep`.

Compare the inferred preparation with the lab record. The mammoth profile suggests a double-stranded preparation and the horse profile a single-stranded one. Either preparation can undergo capture. If the call is unexpected, [check how well the two models separate](Damage.md#library-type-detection) before choosing a [damage mask](Damage-Aware-Deduplication.md).

For [DART](#damage-aware-read-translation-with-dart), also save a binary profile of these merged fragments before deduplication.

```bash
fqdup profile -i paired/merged.fq --damage-summary library.tdmg
```

## Deduplicate with mate support

Run `derep` on the original merge output. Sorting, trimming, filtering or changing
the headers can break the match between the FASTQ and the evidence file.

```bash
fqdup derep -i paired/merged.fq -p 3 \
    -o dedup.fq.gz \
    --cluster-format clusters.fqcl \
    --evidence paired/evidence.bin
```

Suppose a rare sequence differs from an abundant one at a single base. If both mates cover that position and agree on the rare base, the [guarded model](Derep.md#protecting-rare-changes-with-the-original-reads) can keep the sequences separate. Both mates read the same fragment, so they can also agree on a PCR error that arose before sequencing.

Save `clusters.fqcl` with the representative FASTQ. To [inspect a family](View.md), start with `fqdup view -i clusters.fqcl --top-members 10`.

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

### How many records did grouping remove?

First subtract the fragments shorter than the default 16-base minimum for `derep`. Then subtract the representatives from the number that passed the filter.

| Library | Below 16 bases | Passed length filter | Removed by grouping |
|---|---:|---:|---:|
| Mammoth | 105 | 567,286 | 1,120 |
| Horse | 4,986 | 126,632 | 2,392 |

In the horse library, the count fell by 7,378, but grouping accounts for only 2,392 of those records. The 30-base cutoff used to fit the damage profile has no effect on these counts.

## Choose files for your analysis

`dedup.fq.gz` contains representatives of the merged fraction. The `derep` command above leaves the unmerged pairs and singletons untouched.

### Damage-aware read translation with DART

Use `library.tdmg` from [the profiling step](#check-the-profile) with reads from the same library. To predict coding sequences in the representatives, run

```bash
dart predict -i dedup.fq.gz -o predictions.gff \
    --fasta-aa proteins.faa \
    --damage-index predictions.agd \
    --library-profile library.tdmg
```

The profile describes the library before grouping. The predictions refer to the reads passed to `dart predict`. See the [DART workflow](https://github.com/genomewalker/dart) for protein search and assignment.

### De novo assembly

For an assembler that accepts paired and unpaired inputs, supply `paired/r1.fq` and `paired/r2.fq` together in their original order. Supply the reconstructed fragments and `paired/orphan.fq` as unpaired reads.

Choose one source of reconstructed fragments. Use `paired/merged.fq` to retain observed copy counts or `dedup.fq.gz` to contribute one representative per retained family. Deduplication changes the abundance of sequence words used by the assembler. Supplying both files counts representatives twice.

### Reference alignment

Map the reconstructed fragments as single reads. Map `paired/r1.fq` and `paired/r2.fq` as mates and `paired/orphan.fq` as single reads. Mapping only reconstructed fragments favors molecules short enough to overlap.

Keep the raw pairs if you need to inspect a disputed base. The [merger](Merge-algorithm.md#when-other-copies-can-change-a-base) can revise a call supported by both mates of a short fragment.

---

## Start from merged reads alone

Use this route if you have the original merged reads without `evidence.bin`. Replace `merged.fq` with your filename. If you followed the paired workflow above, skip to [interpreting capture libraries](#interpreting-capture-libraries).

If you still have both raw mates and full, ungapped inserts, check whether the [three-file input](Derep.md#choose-an-input) fits your data before sorting.

With only a merged FASTQ, you can [inspect the terminal profile](Damage.md) before sorting. If you identify residual adapter sequence, [trim the stubs](Trim.md#residual-stubs-in-merged-reads) and substitute the cleaned file for `merged.fq` below. The example counts use the original merged reads without additional trimming.

```bash
fqdup sort -i merged.fq \
    -o sorted.fq.gz -p 3 \
    --max-memory 1G
fqdup derep -i sorted.fq.gz -p 3 \
    -o standard.fq.gz
```

[Sort](Sort.md) puts records in read ID order for the merged-only workflow. The `1G` budget controls the size of each sorting chunk. Allow extra memory for decompression, queues and output.

The standard model uses abundance and recurrence to decide which nearby sequences to group. On the same merged files it retained 565,457 mammoth records and 124,413 horse records. Compared with the guarded workflow, that is 709 fewer mammoth records and 173 more horse records. The two models can change the count in either direction.

## Interpreting capture libraries

Enrichment concentrates reads at selected loci. Independent fragments can
share a sequence, and several copies can carry one early PCR error. The
number of representatives alone cannot tell you how many molecules entered
the library or whether a rare allele is genuine.

Use the same workflow for shotgun and capture. If you need to compare
grouping assumptions, [the experimental family models](Derep.md#other-family-models)
describe which variants each model protects and when a singleton can be lost.

[Inspect family membership](View.md) · [PCR error correction](PCR-Error-Correction.md) · [Merge benchmarks](Merge-benchmarks.md)
