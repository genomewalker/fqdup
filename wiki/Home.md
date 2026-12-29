# fqdup

**fqdup** prepares ancient DNA reads for alignment. It reconstructs fragments from paired reads, measures terminal damage and identifies likely copies of the same molecule. Process one physical library at a time.

[Install fqdup](Installation.md)　·　[Shotgun and capture tutorial](Shotgun-and-capture.md)　·　[Command reference](Usage.md)

## From read pairs to representatives

```bash
fqdup merge -1 R1.fq.gz -2 R2.fq.gz \
    -o paired --derep-evidence
fqdup profile -i paired/merged.fq \
    -o preview
fqdup derep -i paired/merged.fq \
    --evidence paired/evidence.bin \
    -o dedup.fq.gz
```

Open `preview/profile.html` to check the library. The last command uses the original mates to assess rare differences. Keep `paired/merged.fq` in its original order so each read stays paired with its evidence. Unmerged reads remain separate.

**Already have merged reads?** [Start with an existing FASTQ](Shotgun-and-capture.md#start-from-merged-reads-alone). You can group reads without the evidence file.

## How to interpret the results

| Question | Guide |
|---|---|
| Why did two reads merge? | [Overlap, base calls and trimming](Merge-algorithm.md) |
| Could damage explain a difference? | [Terminal frequencies](Damage.md) and [masking](Damage-Aware-Deduplication.md) |
| Why was a rare sequence kept? | [Candidate search and family decisions](Family-models.md) |
| Where did the other reads go? | [Account for every read](Shotgun-and-capture.md#check-your-counts) and [inspect a family](View.md) |
| How does fqdup compare? | [Accuracy, retained bases and runtime](Merge-benchmarks.md) |

[Source code](https://github.com/genomewalker/fqdup) · [Release notes](https://github.com/genomewalker/fqdup/releases/tag/v2.3.0)
