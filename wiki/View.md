# fqdup view

To inspect a family later, add `--cluster-format clusters.fqcl` when you run [derep](Derep.md). For example, with the original merged reads and their mate evidence, run

```bash
fqdup derep -i paired/merged.fq --evidence paired/evidence.bin \
    --cluster-format clusters.fqcl -o dedup.fq.gz
```

If you already saved `clusters.fqcl`, start below. The representative FASTQ alone cannot recover the tree.

```bash
fqdup view -i clusters.fqcl
fqdup view -i clusters.fqcl --top-members 10
fqdup view -i clusters.fqcl -o clusters.html
```

The first command prints the header and metadata. The second ranks families by member count. Substitute a cluster ID from that list for `0` below. By default the HTML report shows the 50 largest families.

## Read the tree

```bash
fqdup view -i clusters.fqcl --cluster 0
fqdup view -i clusters.fqcl --staircase 0
```

The root shows the packed sequence used for grouping. Its orientation or masked positions can differ from the representative in the FASTQ. Each edge records one substitution from parent to child. The staircase lines up changes at the same position.

If the root has ten reads and its only child has three in its subtree, seven belong directly to the root. The total is still ten. A path with several substitutions can include [intermediate nodes](cluster-format.md#reading-a-cluster) that represent no observed group.

| Question | Option |
|---|---|
| Which clusters have the most members? | `--top-members N` |
| Which have the most edges? | `--top-edges N` |
| Which representative fingerprints and group identifiers were saved? | `--dump-members` |
| Which cluster has a node matching this sequence? | `--member-of reads.fq.gz` |
| Which clusters share an end signature? | `--bundle` with optional `--end-k K` and `--min-bundle-size N` |
| How do the clusters in a bundle differ? | `--bundle-staircase HEX` |

## Why a lookup can return −1

`--member-of` compares canonical fingerprints of query sequences with all reconstructed nodes in either orientation. A read grouped by a damage mask can differ from every stored sequence. In that case the output contains the read ID and `-1`.

A match can also come from a synthetic intermediate node. If several clusters contain the same canonical sequence, the first indexed cluster wins. Use this lookup to find candidate trees. It cannot establish which input read contributed to a family.

`--dump-members` lists the representative fingerprint and stored group identifiers, without original read names. With `--json` it emits one JSON object per cluster. Most other queries use the `fqdup.view.v1` JSON envelope. `--member-of` always prints tab-separated read IDs and cluster IDs.

[Cluster file format](cluster-format.md) · [Family decisions](Family-models.md)
