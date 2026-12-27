# fqdup

fqdup processes ancient DNA reads from shotgun and capture libraries before
alignment. Work with one library at a time so that damage estimates and
duplicate counts describe the same material.

[Install fqdup](Installation.md) · [Command guide](Usage.md) · [Merge benchmarks](Merge-benchmarks.md)

## From paired reads to deduplicated fragments

Use synchronized mates and a new output directory. This example keeps the
support for each merged base so that `derep` can check it against the original
observations.

```bash
fqdup merge --check
fqdup merge -1 R1.fq.gz -2 R2.fq.gz -o paired --derep-evidence
fqdup derep -i paired/merged.fq -o dedup.fq.gz --evidence paired/evidence.bin
```

Keep `merged.fq` and `evidence.bin` together and in their original order.
The example deduplicates only overlapping fragments. Keep `r1.fq`, `r2.fq`
and `orphan.fq` if you also need fragments that did not merge.

## Starting with merged reads

If you already have merged reads without a support file, [sort](Sort.md)
them by ID before [deduplication](Derep.md).

```bash
fqdup sort -i merged.fq -o sorted.fq.gz
fqdup derep -i sorted.fq.gz -o dedup.fq.gz
```

A representative read stands for a sequence cluster. Without molecular tags,
two distinct molecules with identical sequence can end up in the same cluster.

## Methods and interpretation

- [Merging](Merge.md) covers adapter settings, trimming and output files.
  The [merge algorithm](Merge-algorithm.md) explains overlap selection and consensus.
- [Damage profiling](Damage.md) estimates terminal substitution frequencies.
  [Damage-aware deduplication](Damage-Aware-Deduplication.md) explains when terminal differences affect grouping.
- [PCR error correction](PCR-Error-Correction.md) explains how nearby sequences are grouped.
  [Cluster files](cluster-format.md) preserve counts for inspection with [view](View.md).
