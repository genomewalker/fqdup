# How many different fragments do we have?

We will start with 336,135 pairs of reads from a horse capture library. We can merge 131,618 of them. After deduplication we have 124,240 sequences. Did we remove 7,378 PCR duplicates?

Let's go through the files. If you are interested in shotgun data, you can follow the same exercise with the mammoth. We will compare the two libraries as we go along.

## Choose an example

We need [fqdup](Installation.md), `curl`, `gzip` and `awk`. Use a separate directory for each library. Here we download the reads for horse SD67 from [ENA](https://www.ebi.ac.uk/ena/browser/view/SRR17184560).

```bash
mkdir horse
cd horse
url=https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR171/060/SRR17184560
curl -fL "$url/SRR17184560_1.fastq.gz" -o R1.fq.gz
curl -fL "$url/SRR17184560_2.fastq.gz" -o R2.fq.gz
```

For the Yuka mammoth [shotgun library](https://www.ebi.ac.uk/ena/browser/view/SRR18349585), run this block instead.

```bash
mkdir mammoth
cd mammoth
url=https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR183/085/SRR18349585
curl -fL "$url/SRR18349585_1.fastq.gz" -o R1.fq.gz
curl -fL "$url/SRR18349585_2.fastq.gz" -o R2.fq.gz
```

Count the records. These files have four lines per read.

```bash
for f in R1.fq.gz R2.fq.gz
do
    gzip -dc "$f" | awk -v file="$f" 'END {print file, NR/4}'
done
```

For the horse we should get 336135 twice. For the mammoth we should get 571955 twice. The mates also have to be in the same order. If a library was sequenced in several lanes, keep the same lane order in R1 and R2. Process independent library preparations separately.

## Merge the pairs

```bash
fqdup merge -1 R1.fq.gz -2 R2.fq.gz -o paired --derep-evidence
head -n 4 paired/merged.fq
```

The first merged horse read is `SRR17184560.3`. Where are the first two pairs? We have only looked at one of the files.

```bash
for f in paired/merged.fq paired/r1.fq paired/r2.fq paired/orphan.fq
do
    awk 'END {print FILENAME, NR/4}' "$f"
done
```

| Outcome | Horse | Mammoth |
|---|---:|---:|
| One merged read | 131,618 | 567,391 |
| Two separate mates | 184,344 | 3,841 |
| One surviving mate | 885 | 8 |
| Neither mate retained | 19,288 | 715 |
| Input pairs | 336,135 | 571,955 |

Try `head -n 8 paired/r1.fq` and `head -n 8 paired/r2.fq`. We find `SRR17184560.1` and `SRR17184560.2` in both files. Count `r1.fq` **once** for the second row. Every record has its mate in `r2.fq`. We get the fourth row by subtraction. See [how the merger places the mates](Merge-algorithm.md) for what happens when two placements fit equally well.

Keep `paired/evidence.bin` with `paired/merged.fq`. Once we have replaced two observations by a consensus we cannot tell from the sequence alone whether both mates covered a particular base. We will use that information when we group copies. Leave the order, headers, sequences and qualities intact.

## Check the profile

```bash
fqdup profile -i paired/merged.fq -p 3 -o preview
```

Open `preview/profile.html`. Compare the composition at each end with the interior of the reads. In `preview/profile.json` look for `library_artifact_reasons`. Both examples have warnings, including a possible adapter remnant at the 3′ end. Inspect the [terminal sequence counts](Trim.md) before attributing an excess to damage.

| | Horse | Mammoth |
|---|---:|---:|
| Merged reads | 131,618 | 567,391 |
| Shorter than 30 bp | 11,186 | 114,705 |
| Used for the profile | 120,432 | 452,686 |
| Inferred model | Single-stranded | Double-stranded |

The capture protocol tells us which sequences we enriched. The library preparation tells us which ends to compare. Either preparation can be used for capture. Check the [inferred model](Damage.md) against the laboratory record.

Open `preview/report.json` for the horse. The model says `ss`, but `split_status` is `fraction_unresolved`. All 131,618 reads remain unresolved. We can describe a library even when we cannot reliably [separate the reads](Split.md) by damage.

## Deduplicate with mate support

```bash
fqdup derep -i paired/merged.fq -p 3 -o dedup.fq.gz \
    --evidence paired/evidence.bin --cluster-format clusters.fqcl
fqdup view -i clusters.fqcl --top-members 10
```

Here are the first two families in the horse output.

```text
cluster_id  n_members  n_edges  parent_len
850         10         0        16
3983        9          0        20
```

Family 850 contains ten reads. Why does it have zero edges? The [cluster file](cluster-format.md) records membership separately from the links between sequence groups. Ten identical observations can belong to a family without requiring a single error-correction link. See [view](View.md) to examine individual members.

Repeat the exercise with the mammoth. The largest family has 105 members and a 21 bp representative. Compare its sequence with those of the longer families before using family size to estimate amplification.

## Check your counts

```bash
awk 'NR%4 == 2 && length($0) < 16 {n++} END {print n+0}' paired/merged.fq
gzip -dc dedup.fq.gz | awk 'END {print NR/4}'
```

| | Horse | Mammoth |
|---|---:|---:|
| Merged reads | 131,618 | 567,391 |
| Shorter than 16 bp | 4,986 | 105 |
| Entering grouping | 126,632 | 567,286 |
| Representatives | 124,240 | 566,171 |
| Other members of the families | 2,392 | 1,115 |

We used fqdup 3.0.0 and libtaph `151c056` for these counts. Check your versions with `fqdup --version` and `fqdup merge --version`.

### How many records did grouping remove?

Let $M$ be the number of merged reads, $S$ the number below the length limit and $R$ the number of representatives. If the size of family $j$ is $n_j$, we keep one of its members. The number of additional members is

$$
\sum_{j=1}^{R}(n_j-1)=(M-S)-R.
$$

For the horse we get $131618-4986-124240=2392$. Of the 7,378 missing records, about two thirds were too short. Among the reads we actually compared, $2392/126632=1.89\%$ were grouped with another read. Using 30 bp here would give us fewer input reads than representatives. That is the length cutoff for the profile.

## Choose files for your analysis

So far we have deduplicated **only the merged reads**. In the horse library more than half of the original pairs still have two separate mates. What would we lose if we used only `dedup.fq.gz`?

### Damage-aware read translation with DART

Estimate the profile before grouping. We can then supply the library profile when translating the representatives with [DART](https://github.com/genomewalker/dart).

```bash
fqdup profile -i paired/merged.fq --damage-summary library.tdmg
dart predict -i dedup.fq.gz -o predictions.gff --fasta-aa proteins.faa \
    --damage-index predictions.agd --library-profile library.tdmg
```

Use a profile from the same library. If we translate just the representatives, we have no predictions for the separate mates or orphans.

### De novo assembly

Supply `paired/r1.fq` and `paired/r2.fq` as a pair. Supply `paired/orphan.fq` and **one** of `paired/merged.fq` or `dedup.fq.gz` as single reads. Including both versions counts the representatives twice. If the assembler uses depth, check how grouping affects coverage of the enriched regions.

### Reference alignment

Align the surviving pairs as pairs and the merged reads and orphans as single reads. Retain the library identifier. To measure how grouping affects a variant, compare separate alignments of all merged reads and the representatives at that site. Go back to R1 and R2 for the original base calls.

## Start from merged reads alone

What happens if we no longer have the two observations? We can try this on our own data. Sort a copy of the merged reads by identifier and run standard deduplication.

```bash
fqdup sort -i paired/merged.fq -o sorted.fq.gz -p 3 --max-memory 1G
fqdup derep -i sorted.fq.gz -p 3 -o standard.fq.gz
gzip -dc standard.fq.gz | awk 'END {print NR/4}'
```

We obtain 124,413 representatives for the horse and 565,460 for the mammoth. The difference changes sign. These are [different grouping rules](Family-models.md). Counting the representatives tells us how much the result changed. To decide which families are correct we need an independent way to identify the original molecules.

## Interpreting capture libraries

Enrichment concentrates sequencing on a small part of the genome. Two molecules can cover the same target and have the same endpoints. If both carry the same sequence, even perfect base calls may leave us unable to distinguish them. Conversely, a variant seen in just one fragment may be real. Inspect the [mate evidence](Derep.md) and the [PCR error model](PCR-Error-Correction.md) before treating a low count as evidence for an error.

[Command guide](Usage.md) · [Algorithms](Algorithm.md) · [Merge benchmarks](Merge-benchmarks.md)
