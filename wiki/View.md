# fqdup view

Use `fqdup view` to inspect the cluster history saved by [derep](Derep.md). You need the `.fqcl` file. The representative FASTQ alone does not contain the family tree.

```bash
fqdup view -i clusters.fqcl
fqdup view -i clusters.fqcl --top-members 10
fqdup view -i clusters.fqcl -o clusters.html
```

Start with the header and metadata. Choose a cluster ID from the ranked output before opening its tree. The HTML report defaults to the 50 largest clusters by member count.

## Read the tree

```bash
fqdup view -i clusters.fqcl --cluster 0
fqdup view -i clusters.fqcl --staircase 0
```

The root is the retained sequence. An edge records the position and base change linking a child to its parent. The staircase aligns those changes by position. If the root has ten reads in its subtree and a child has three, those three are already part of the ten. Summing subtree counts double-counts descendants.

| Question | Option |
|---|---|
| Which clusters have the most members? | `--top-members N` |
| Which have the most edges? | `--top-edges N` |
| Which records belong to each cluster? | `--dump-members` |
| Which cluster contains an exact sequence? | `--member-of reads.fq.gz` |
| Which clusters share an end signature? | `--bundle` with optional `--end-k K` and `--min-bundle-size N` |
| How do the clusters in a bundle differ? | `--bundle-staircase HEX` |

## Why a lookup can return −1

The membership lookup compares canonical sequence fingerprints against reconstructed nodes in either orientation. A read grouped by a damage mask can differ from every stored sequence. A result of `-1` means the exact lookup found no match. Use the membership export to investigate how records were grouped.

Add `--json` for structured output. Most queries use the `fqdup.view.v1` envelope. The member dump with `--json` emits a stream of JSON objects, one per cluster.

[Cluster file format](cluster-format.md) · [Family decisions](Family-models.md)
