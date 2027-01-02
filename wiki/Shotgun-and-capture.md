# From shotgun reads to sequence families

We'll use a shotgun library from the Yuka mammoth ([SRR18349585](https://www.ebi.ac.uk/ena/browser/view/SRR18349585)). With [fqdup 3.0.0](Installation.md) we get 567,391 merged reads and 566,171 representatives. Where did the other 1,220 reads go?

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

Have a look at the first record in `r1.fq` and `r2.fq`. Both belong to `SRR18349585.196`. We count those 3,841 pairs once. Eight more pairs have a single surviving mate and 715 lost both.

Keep `paired/evidence.bin` with `paired/merged.fq`. We'll use the original mate calls when grouping reads, so leave the merged FASTQ in its original order.

## Check the profile

```bash
fqdup profile -i paired/merged.fq -p 3 -o preview
```

Open `preview/profile.html`. The [damage fit](Damage.md) used only 452,686 reads. The other 114,705 are shorter than 30 bp, but they're still in the FASTQ. In `preview/profile.json`, `adapter_remnant_3prime` flags possible adapter sequence at the 3′ end.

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

Family 3791 has 14 reads and no edges. All 14 were already in one group. An edge joins two groups. The 105 reads in family 5168 share a 21 bp representative. At that length, independent molecules can easily have the same sequence.

## Check your counts

By default `derep` skips reads shorter than 16 bp. Count them before subtracting the number of representatives.

```bash
awk 'NR%4 == 2 && length($0) < 16 {n++} END {print n+0}' paired/merged.fq
gzip -dc dedup.fq.gz | awk 'END {print NR/4}'
```

| Step | Reads remaining | Reads removed |
|---|---:|---:|
| Merged | 567,391 | |
| Minimum length of 16 bp | 567,286 | 105 |
| One representative per family | 566,171 | 1,115 |

So we lost 105 reads to the length filter and 1,115 to grouping (0.197% of the reads that passed).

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

We get 565,460 representatives, 711 fewer than before. To see how much of that difference comes from the mate calls, compare [`guarded` and `oriented`](Family-models.md) on the same reads.

## Interpreting capture libraries

Enrichment can give independent fragments the same endpoints. See [capture and recurrent variants](Family-models.md#capture-and-recurrent-variants) before interpreting rare differences.
