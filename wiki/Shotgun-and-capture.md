# From shotgun reads to sequence families

The Yuka mammoth library [SRR18349585](https://www.ebi.ac.uk/ena/browser/view/SRR18349585) has 571,955 pairs. [fqdup 3.0.0](Installation.md) merges 567,391 of them.

## Download the reads

```bash
mkdir mammoth
cd mammoth
url=https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR183/085/SRR18349585
curl -fL "$url/SRR18349585_1.fastq.gz" -o R1.fq.gz
curl -fL "$url/SRR18349585_2.fastq.gz" -o R2.fq.gz
for f in R1.fq.gz R2.fq.gz; do
    gzip -dc "$f" | awk -v file="$f" 'END {print file, NR/4}'
done
```

Both files should have 571,955 records. Keep them in the same order.

## Merge the pairs

```bash
fqdup merge -1 R1.fq.gz -2 R2.fq.gz -o paired --derep-evidence
for f in paired/merged.fq paired/r1.fq paired/r2.fq paired/orphan.fq; do
    awk 'END {print FILENAME, NR/4}' "$f"
done
```

```text
paired/merged.fq 567391
paired/r1.fq 3841
paired/r2.fq 3841
paired/orphan.fq 8
```

Count the 3,841 unmerged pairs once. Eight pairs kept only one mate. The remaining 715 yielded no reads.

`--derep-evidence` saves the mate observations in `paired/evidence.bin`. Keep this file with the merged FASTQ. Sorting or filtering the FASTQ breaks the correspondence.

## Check the profile

```bash
fqdup profile -i paired/merged.fq -p 3 -o preview
```

Open `preview/profile.html`. The fit uses 452,686 reads. Another 114,705 are shorter than 30 bp. They're still in the FASTQ. Check the [profile diagnostics](Damage.md) before interpreting the last few bases. This library has a flag for possible 3′ adapter remnants.

## Deduplicate with mate support

```bash
fqdup derep -i paired/merged.fq -p 3 -o dedup.fq.gz \
    --evidence paired/evidence.bin --cluster-format clusters.fqcl
fqdup view -i clusters.fqcl --top-members 10
```

The [report](View.md) lists the largest families first.

| cluster_id | n_members | n_edges | parent_len |
|---:|---:|---:|---:|
| 5168 | 105 | 1 | 21 |
| 3791 | 14 | 0 | 28 |

An edge links two sequence groups. Family 3791 has no edges because all 14 reads were already in one group. Family 5168 has 105 reads, but its 21 bp sequence could occur in several independent molecules.

## Check your counts

```bash
awk 'NR%4 == 2 && length($0) < 16 {n++} END {print n+0}' paired/merged.fq
gzip -dc dedup.fq.gz | awk 'END {print NR/4}'
```

| Step | Reads remaining | Reads removed |
|---|---:|---:|
| Merged | 567,391 | |
| Minimum length of 16 bp | 567,286 | 105 |
| One representative per family | 566,171 | 1,115 |

Of the 1,220 reads missing from the final FASTQ, 105 failed the length filter. Grouping removed 1,115 reads, or 0.197% of those that passed.

## Choose files for your analysis

`dedup.fq.gz` contains only representatives of merged reads. The 3,841 pairs and eight orphans are still in `paired/`.

### Damage-aware read translation with DART

Estimate damage before grouping and use the same library's profile with [DART](https://github.com/genomewalker/dart).

```bash
fqdup profile -i paired/merged.fq --damage-summary library.tdmg
dart predict -i dedup.fq.gz -o predictions.gff --fasta-aa proteins.faa \
    --damage-index predictions.agd --library-profile library.tdmg
```

### De novo assembly

Supply `paired/r1.fq` and `paired/r2.fq` as a pair. Add `paired/orphan.fq` and **either** `paired/merged.fq` **or** `dedup.fq.gz` as single reads. Using both counts the representatives twice.

### Reference alignment

Align surviving pairs together. Align merged reads and orphans as single reads. Keep the library identifier.

## Start from merged reads alone

Without mate evidence, sort the merged reads by identifier and run standard deduplication.

```bash
fqdup sort -i paired/merged.fq -o sorted.fq.gz -p 3 --max-memory 1G
fqdup derep -i sorted.fq.gz -p 3 -o standard.fq.gz
gzip -dc standard.fq.gz | awk 'END {print NR/4}'
```

This gives 565,460 representatives, 711 fewer than with mate evidence. The two [grouping rules](Family-models.md) differ. These counts alone can't tell us which families are correct.

## Interpreting capture libraries

Enrichment can give independent fragments the same endpoints. See [capture and recurrent variants](Family-models.md#capture-and-recurrent-variants) before interpreting rare differences.
