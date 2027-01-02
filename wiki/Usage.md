# Commands

Keep R1 and R2 if you need to check disagreements between mates. A merged base alone cannot recover both observations.

## Command index

| Starting material | Command | Keep |
|---|---|---|
| Paired reads | [merge](Merge.md) | Merged reads, separate mates, orphans and optional mate evidence |
| Single reads | [trim](Trim.md) | Trimmed FASTQ |
| One library | [profile](Damage.md) | Fitted profile and diagnostic plots |
| Reads and a damage model | [split](Split.md) | Selected, remainder and unresolved reads |
| Reads in arbitrary order | [sort](Sort.md) | Sorted FASTQ |
| Reads with different endpoints | [extend](Extend.md) | Extended grouping sequences |
| Copies from a library | [derep](Derep.md) | Representatives and optional membership file |
| A family file | [view](View.md) | Family sizes, links or an HTML report |
| A sequence for a simulation | [gen](Gen.md) | Simulated reads |

## Before deduplication

### From pairs with mate support

```bash
fqdup merge -1 R1.fq.gz -2 R2.fq.gz -o paired --derep-evidence
fqdup profile -i paired/merged.fq -o preview
fqdup derep -i paired/merged.fq --evidence paired/evidence.bin \
    --cluster-format clusters.fqcl -o dedup.fq.gz
fqdup view -i clusters.fqcl --top-members 10
```

Check `preview/profile.html` before grouping. Do not trim or sort `paired/merged.fq`. The records must stay in the same order as `paired/evidence.bin`.

Unmerged pairs are in `paired/r1.fq` and `paired/r2.fq`. Check `paired/orphan.fq` for reads whose mate was discarded. See the [worked example](Shotgun-and-capture.md#choose-files-for-your-analysis) before using just the representatives.

### From merged reads alone

If you find residual adapters, [check the ends](Trim.md) first. Use the resulting FASTQ as input to `sort`.

```bash
fqdup sort -i merged.fq.gz -o sorted.fq.gz --max-memory 8G
fqdup derep -i sorted.fq.gz -o dedup.fq.gz
```

### Reuse existing extensions

Use the same original reads to compare grouping with and without [extensions](Extend.md).

```bash
fqdup extend -i sorted.fq.gz -o extended.sorted.fq.gz
fqdup derep -i sorted.fq.gz --extended extended.sorted.fq.gz \
    -o dedup.extended.fq.gz
```

The identifiers must agree in order. Supply the original reads with `-i`. If you only need the representatives, `fqdup derep -i sorted.fq.gz --extend -o dedup.extended.fq.gz` builds the extensions internally.

## Choose a model

To count exact matches in the same orientation, start with the sorted FASTQ and leave extension grouping off.

```bash
fqdup derep -i sorted.fq.gz --no-error-correct --damage off \
    --no-revcomp -o identical.fq.gz
```

Omit `--no-revcomp` to group reverse complements. Keep the same input and length limits when comparing counts.

* [Masking](Damage-Aware-Deduplication.md) changes the key at susceptible positions.
* [PCR correction](PCR-Error-Correction.md) tests whether a sequence could have arisen from a more abundant one.
* [Family models](Family-models.md) use different combinations of sequence, abundance and mate support.

## Option reference

```bash
fqdup --version
fqdup merge --version
fqdup derep --help
fqdup profile --help-advanced
fqdup split --help-advanced
fqdup --help-advanced
```

Record both versions with the commands. The advanced help lists additional outputs and research commands. For the distinction between calling a base and selecting a representative, see [consensus](Consensus.md).
