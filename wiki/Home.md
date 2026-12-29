# fqdup

**fqdup** prepares ancient DNA reads for alignment. It reconstructs fragments from overlapping mates, estimates terminal damage and groups likely copies of each fragment. Work with one physical library at a time so that each damage estimate describes the reads you plan to group.

[Install fqdup](Installation.md)　·　[Shotgun and capture tutorial](Shotgun-and-capture.md)　·　[Command reference](Usage.md)

## From read pairs to representatives

Start with synchronized mates. Choose a new directory for `paired` and leave room for decompressed reads.
```bash
fqdup merge -1 R1.fq.gz -2 R2.fq.gz \
    -o paired --derep-evidence
fqdup profile -i paired/merged.fq \
    -o preview
fqdup derep -i paired/merged.fq \
    --evidence paired/evidence.bin \
    --cluster-format clusters.fqcl \
    -o dedup.fq.gz
```

Open `preview/profile.html` and compare the inferred library preparation with your lab record. The profile reads the merged fragments without changing their order. Keep `paired/merged.fq` unchanged so that `derep` can match each fragment to the support recorded from both mates.

Use `dedup.fq.gz` for alignment of the merged fraction. Keep `clusters.fqcl` if you want to inspect a family later. The [merge output](Merge.md#read-the-output) also includes surviving unmerged reads.

**Already have merged reads?** [Start with an existing FASTQ](Shotgun-and-capture.md#start-from-merged-reads-alone). You can group reads without the evidence file.

## How to interpret the results

| Question | Guide |
|---|---|
| Why did two reads merge? | [Overlap, base calls and trimming](Merge-algorithm.md) |
| Could damage explain a difference? | [Terminal frequencies](Damage.md) and [masking](Damage-Aware-Deduplication.md) |
| Why was a rare sequence kept? | [Candidate search and family decisions](Family-models.md) |
| Where did the other reads go? | [Check the counts](Shotgun-and-capture.md#check-your-counts) and [inspect a family](View.md) |
| How does fqdup compare? | [Accuracy, retained bases and runtime](Merge-benchmarks.md) |

[Source code](https://github.com/genomewalker/fqdup) · [Release notes](https://github.com/genomewalker/fqdup/releases/tag/v2.3.0)
