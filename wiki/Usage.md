# Which files do we need?

If you still have R1 and R2, keep them. Once we merge the reads we may have one T at a position where one mate had a C and the other had a T. From the merged sequence alone we cannot recover the disagreement.

## Command index

| Starting material | Question | Command | Keep |
|---|---|---|---|
| Paired reads | How long is the insert? | [merge](Merge.md) | Merged reads, separate mates, orphans and optional mate evidence |
| Single reads | Where does the adapter start? | [trim](Trim.md) | Trimmed FASTQ |
| One library | Which substitutions accumulate at the ends? | [profile](Damage.md) | Fitted profile and diagnostic plots |
| Reads and a damage model | Which reads can we classify? | [split](Split.md) | Selected, remainder and unresolved reads |
| Reads in arbitrary order | How do we match identifiers? | [sort](Sort.md) | Sorted FASTQ |
| Reads with different endpoints | Can we infer a common flank? | [extend](Extend.md) | Extended grouping sequences |
| Copies from a library | Which fragments group together? | [derep](Derep.md) | Representatives and optional membership file |
| A family file | What happened to a particular read? | [view](View.md) | Family sizes, links or an HTML report |
| A sequence for a simulation | Where should we introduce substitutions? | [gen](Gen.md) | Simulated reads |

## Before deduplication

### From pairs with mate support

```bash
fqdup merge -1 R1.fq.gz -2 R2.fq.gz -o paired --derep-evidence
fqdup profile -i paired/merged.fq -o preview
fqdup derep -i paired/merged.fq --evidence paired/evidence.bin \
    --cluster-format clusters.fqcl -o dedup.fq.gz
fqdup view -i clusters.fqcl --top-members 10
```

`profile` reads the merged FASTQ without rearranging it. We can examine `preview/profile.html` before we group the reads. Do not trim or sort this FASTQ between `merge` and `derep`. Each entry in `evidence.bin` belongs to one merged record in order.

Where are the unmerged pairs? Look in `paired/r1.fq` and `paired/r2.fq`. Check `paired/orphan.fq` for reads whose mate was discarded. See the [worked example](Shotgun-and-capture.md#choose-files-for-your-analysis) before using just the representatives.

### From merged reads alone

If you find residual adapters, [check the ends](Trim.md) first. Use the resulting FASTQ as input to `sort`.

```bash
fqdup sort -i merged.fq.gz -o sorted.fq.gz --max-memory 8G
fqdup derep -i sorted.fq.gz -o dedup.fq.gz
```

### Reuse existing extensions

Suppose we want to compare grouping with and without [extensions](Extend.md). We can use the same originals for both runs.

```bash
fqdup extend -i sorted.fq.gz -o extended.sorted.fq.gz
fqdup derep -i sorted.fq.gz --extended extended.sorted.fq.gz \
    -o dedup.extended.fq.gz
```

The identifiers must agree in order. Supply the original reads with `-i`. If you only need the representatives, `fqdup derep -i sorted.fq.gz --extend -o dedup.extended.fq.gz` builds the extensions internally.

## Choose a model

How many sequences are identical down to the last base? To get a count for sequences in the same orientation, start with the sorted FASTQ and leave extension grouping off.

```bash
fqdup derep -i sorted.fq.gz --no-error-correct --damage off \
    --no-revcomp -o identical.fq.gz
```

Check the number of reads that passed the length filter. Now omit `--no-revcomp` to group reverse complements as well. If the count changes, we know how much strand orientation matters in this library. Keep the same input and length limit when comparing the following decisions.

* [Masking](Damage-Aware-Deduplication.md) changes the key at susceptible positions.
* [PCR correction](PCR-Error-Correction.md) tests whether a sequence could have arisen from a more abundant one.
* [Family models](Family-models.md) use different combinations of sequence, abundance and mate support. Examine the consequences for rare variants in a capture library.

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
