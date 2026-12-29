# Command guide

[Install](Installation.md) · [Worked examples](Shotgun-and-capture.md) · [Methods](Algorithm.md)

Choose a workflow by the files you have. If `merge` saved mate evidence, preserve the order of the merged reads. If you have only a merged FASTQ, start with [sorting](#from-merged-reads-alone).

## Command index

| Task | Command | Result |
|---|---|---|
| Join overlapping mates | [merge](Merge.md) | Merged reads, surviving mates and optional evidence |
| Remove adapter stubs or trim raw single reads | [trim](Trim.md) | A new FASTQ |
| Measure terminal composition | [profile](Damage.md) | Library report and optional split preview |
| Separate reads by damage evidence | [split](Split.md) | Selected, remainder and unresolved reads |
| Order reads by identifier | [sort](Sort.md) | A sorted FASTQ |
| Infer flanking sequence for grouping | [extend](Extend.md) | A grouping file matched by ID to the original FASTQ |
| Group likely copies | [derep](Derep.md) | Original representatives and optional cluster history |
| Inspect membership | [view](View.md) | Summary, tree or HTML report |
| Simulate terminal substitutions | [gen](Gen.md) | Synthetic single reads |

## Before deduplication

### From pairs with mate support

```bash
fqdup merge -1 R1.fq.gz -2 R2.fq.gz \
    -o paired --derep-evidence
fqdup derep -i paired/merged.fq \
    --evidence paired/evidence.bin \
    --cluster-format clusters.fqcl \
    -o dedup.fq.gz
```

Each entry in `evidence.bin` describes one merged record. Sorting or trimming can break that correspondence. You can run [profile](Damage.md) on `paired/merged.fq` before deduplication because it leaves the file unchanged. Use [view](View.md) on `clusters.fqcl` to inspect the resulting families. Surviving unmerged mates stay in separate files.

### From merged reads alone

```bash
fqdup sort -i merged.fq.gz \
    -o sorted.fq.gz --max-memory 8G
fqdup derep -i sorted.fq.gz -o dedup.fq.gz
```

If a profile suggests residual adapter stubs, [trim](Trim.md) **before** sorting. For reads with variable clipping boundaries consider [extension grouping](Extend.md).

### Reuse existing extensions

```bash
fqdup derep -i sorted.fq.gz \
    --extended extended.sorted.fq.gz \
    -o dedup.fq.gz
```

Both files must contain the same IDs in the same order. Supply the original reads with `-i`. The extended file provides the grouping keys and can contain masked bases. For a single run, `--extend` builds those keys internally.

## Choose a model

| Question | Where to look |
|---|---|
| How do I avoid grouping reverse complements? | [Standard deduplication](Derep.md#standard-deduplication), `--no-revcomp` |
| Should I mask terminal changes? | [Damage masking](Damage-Aware-Deduplication.md) |
| Could a rare variant disappear? | [Family models](Family-models.md) and [mate evidence](Derep.md#protecting-rare-changes-with-the-original-reads) |
| How can I group only identical sequences on the same strand? | Use plain [derep](Derep.md) with `--no-error-correct --damage off --no-revcomp`. Omit `--no-revcomp` to group reverse complements too. |

## Option reference

Use `fqdup --version` to record the build and the pinned libtaph revision.
Run `fqdup derep --help` for the installed defaults. Use `fqdup profile --help-advanced` or `fqdup split --help-advanced` to choose individual output files or work with saved models. Run `fqdup --help-advanced` for research commands. The separate [consensus command](Consensus.md) is disabled in v2.3.0.
