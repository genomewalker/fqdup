# Command guide

[Install](Installation.md) · [Worked examples](Shotgun-and-capture.md) · [Methods](Algorithm.md)

Each command uses named inputs and outputs. Replace the filenames below with your own. Choose **one** route through the table for each library.

## Command index

| Task | Command | Result |
|---|---|---|
| Join overlapping mates | [merge](Merge.md) | Merged reads, surviving mates and optional evidence |
| Remove adapter stubs or trim raw single reads | [trim](Trim.md) | A new FASTQ |
| Measure terminal composition | [profile](Damage.md) | Library report and optional split preview |
| Separate reads by damage evidence | [split](Split.md) | Selected, remainder and unresolved reads |
| Order reads by identifier | [sort](Sort.md) | A sorted FASTQ |
| Infer flanking sequence for grouping | [extend](Extend.md) | An extended FASTQ paired by ID with the originals |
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
    -o dedup.fq.gz
```

Keep the FASTQ unchanged. The evidence describes a specific sequence of records. Sorting or trimming between these commands breaks that contract. The surviving unmerged mates stay in separate files.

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

The two files must contain the same IDs in the same order. For automatic extension use `--extend` instead of `--extended FILE`.

## Choose a model

| Question | Where to look |
|---|---|
| How do I avoid grouping reverse complements? | [Standard deduplication](Derep.md#standard-deduplication), `--no-revcomp` |
| Should I mask terminal changes? | [Damage masking](Damage-Aware-Deduplication.md) |
| Could a rare variant disappear? | [Family models](Family-models.md) and [mate evidence](Derep.md#protecting-rare-changes-with-the-original-reads) |
| How can I keep exact sequence groups? | [Derep](Derep.md) with `--no-error-correct` and `--damage off` in plain mode |

## Option reference

Use `fqdup --version` to record the build and the pinned libtaph revision.
Run `fqdup derep --help` for the installed defaults. The profile and split commands also have `--help-advanced` for explicit destinations and saved models. `fqdup --help-advanced` lists the research commands. The separate [consensus command](Consensus.md) is disabled in v2.3.0.
