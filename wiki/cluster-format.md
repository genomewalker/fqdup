# `.fqcl` — fqdup cluster genealogy format

Add `--cluster-format run.fqcl` to a [derep](Derep.md) command to save family weights and substitution paths. Keep the representative FASTQ from the same run. You need both files to reuse the weights. The tree records how fqdup grouped sequences. It cannot establish the biological origin of a difference.

## Count replay and genealogy

Current `derep` writes version 3. Cluster IDs are zero-based footer ordinals.
The first member string `fqdup:rep:v1:<hex>` identifies the selected FASTQ
record by XXH3-128 of header, newline, sequence, newline and quality. Newline
bytes are LF. The digest is written as 16 hex digits for the high word followed
by 16 for the low word. The packed parent sequence alone cannot distinguish
ambiguous bases or identify a selected original after damage masking.

The root is node 0. Each subsequent real group has member string
`groupID@terminalNode`. Apply the substitutions in order from the parent to
that terminal node. Positions and bases are expressed in the root orientation.
Synthetic intermediate nodes represent additional substitutions between two observed groups.
Their weights describe the same descendant reads, so summing edge weights
would count reads repeatedly. The score is attached to the first substitution.
Masked terminal differences do not form substitution edges.

`n_members` is the surviving weight, including any imported counts.
`n_after_damage` counts groups before PCR correction in this run.
Writing a tree requires substitution-only PCR correction. The option conflicts with `--no-error-correct` and both optional indel modes because the tree has no representation for gaps.

For example, if `dedup.fq.gz` contains the representatives saved with `run.fqcl`, import their weights into a new plain deduplication run.

```sh
fqdup derep -i dedup.fq.gz --prior-fqcl run.fqcl \
    -o replay.fq.gz
```

Every representative must match exactly once. Changing a header or quality string can prevent a match even when the sequence is identical. Replay imports counts only. Keep the earlier file to inspect its trees.

The v2.3.0 reader accepts only version 3. A version 3 file without representative fingerprints can be viewed but cannot supply prior weights.

## Reading a cluster

```sh
fqdup view -i run.fqcl
fqdup view -i run.fqcl --cluster 0 --json
fqdup view -i run.fqcl --dump-members
```

To reconstruct the recorded substitutions for a group such as `17@3`,
start at node 3. Follow incoming edges to node 0, reverse that list,
then apply the edits to the packed root sequence in order. Check that
each reference base matches the current sequence before replacing it.
The string position in `member_ids` is not the terminal node number.

For example, a two-substitution child can occupy nodes 1 and 2. If a
second child is attached directly to the root by a single substitution,
its terminal node is 3. Only nodes 0, 2 and 3 denote observed groups.
To compute a group's own support, subtract its immediate outgoing subtree
weights from its incoming weight. Use `n_members` for the root's incoming
weight. Never subtract the same descendants at two depths.

The reconstruction retains the root orientation. Two-bit packing, masked
terminal differences and absent per-read qualities prevent recovery of
the original FASTQ from the genealogy alone.

## Version 3 wire format

See `include/fqdup/cluster_format.hpp` and `src/cluster_format.cpp`.
Integer widths below are in bits. The writer uses little-endian fields.

| Section | Contents |
|---|---|
| Header | `FQCL` magic, u32 version 3, u64 metadata size, padded JSON metadata |
| Cluster frame | u32 number of following bytes, u8 type, payload |
| Footer | u64 offsets in cluster order, u64 cluster count, u32 CRC of offsets, trailing magic |

Block type 0 stores the full payload. Type 1 stores a singleton with
u64 cluster ID, u16 sequence length, packed bases, u16 member string
length and that string. Type 2 prefixes a zstd-compressed full payload
with the u32 uncompressed size.

The full payload consists of a u64 cluster ID, four u32 fields for flags,
`n_members`, `n_after_damage` and sequence length, then the packed sequence
(four bases per byte, rounded up). The first base occupies the two most significant bits. A, C, G and T use codes 0, 1, 2 and 3 respectively. The remaining fields follow in this order.

1. u32 quality length and that many bytes.
2. u32 edge count and the edges. Each 20-byte edge holds u32 source and
   target nodes, u16 zero-based position, u8 reference and alternate base
   codes, u32 subtree weight and a float32 score. A missing score is NaN.
3. Two eight-byte terminal damage tracks. The current derep writer leaves
   both tracks zeroed.
4. u32 member string count, then each string prefixed by its u32 byte length.

The footer CRC checks the offset array only. The representative fingerprint
links records during replay. Keep independent file checksums for archival
integrity.

[Inspect a cluster](View.md) · [Family decisions](Family-models.md)
