# Mate consensus and family representatives

In this [three-pair control](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/tests/merge_alleles.sh#L14-L30), both mates of `private` support A at insert position 23. Two other pairs support C. With `--copy-consensus` the A becomes C **during merge**, before `derep` chooses a representative.

## Make the three pairs

Run in an empty directory with Bash. Each mate has 60 insert bases and 20 adapter bases, all Q40 (`I` in Phred+33). Introduce the variant before making R2.

```bash
donor=AGTTCGTACCTAGGATCGTGACCTATTTGTCAGTACCAAGTGCTACTCCTAACGAGACCG
variant=${donor:0:22}A${donor:23}

record() {
    local id=$1 bases=$2
    printf '@%s sample=control\n%s\n+\n%s\n' "$id" "$bases" "${bases//?/I}"
}

for id in private parent1 parent2
do
    fragment=$donor
    if [[ $id == private ]]; then fragment=$variant; fi
    rc=$(printf %s "$fragment" | rev | tr ACGT TGCA)
    record "$id" "${fragment}AGATCGGAAGAGCACACGTG" >>r1.fq
    record "$id" "${rc}AGATCGGAAGAGCGTCGTGT" >>r2.fq
done
```

For a fragment of length $L$, R1 base $p$ faces [R2 base](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_evidence.hpp#L58-L64) $L+1-p$, counting from one. Here $60+1-23=38$. The adapter lies outside the insert.

```bash
paste <(awk 'NR%4==1 {id=$1} NR%4==2 {print id,substr($0,23,1)}' r1.fq) \
      <(awk 'NR%4==2 {print substr($0,38,1)}' r2.fq)
```

```text
@private A    T
@parent1 C    G
@parent2 C    G
```

The T in `private` gives A after complementation. Changing only R1 would test a [disagreement within a pair](Merge-algorithm.md#call-bases-in-a-merged-fragment).

## Find the change in the merged reads

```bash
fqdup merge -1 r1.fq -2 r2.fq -o control --derep-evidence
fqdup merge -1 r1.fq -2 r2.fq -o copies --derep-evidence --copy-consensus

for run in control copies
do
    echo "$run"
    awk 'NR%4==1 {id=$1}
         NR%4==2 {n=length($0); b=substr($0,23,1)}
         NR%4==0 {print id,n,b,substr($0,23,1)}' "$run/merged.fq"
    cut -f2-12 "$run/alleles.tsv"
done
```

Both runs yield three 60-base records. Compare `private` in [`alleles.tsv`](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L783-L798) and `merged.fq`. FASTQ character `5` encodes Q20.

| Run | Position | Observed | Proposed | R1 Q | R2 Q | Donors | Action | Base in merged read |
|---|---:|---|---|---:|---:|---:|---|---|
| `control` | 23 | A | C | 40 | 40 | 2 | `retained` | A |
| `copies` | 23 | A | C | 40 | 40 | 2 | `applied` | C at Q20 |

The [copy score](Merge-algorithm.md#how-much-can-one-copy-change-the-decision) passes. The default retains A for two independent reasons.

* The donors have identical insert bases and qualities. The [cycle check](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L300-L338) requires variation at two cycles outside the disputed calls.
* The sequence counts are one and two. No record has two identical donors, so the [opportunity count](Merge-algorithm.md#counting-opportunities) is $O_2=0$.

`--preserve-alleles` keeps all such calls in the final vote. The [allele table](Merge.md#recover-disputed-calls) covers only proposals that reached this vote against two agreeing mates. For repeated names, locate the base at byte `sequence_offset + position − 1` in uncompressed `merged.fq`.

## What did we pass to derep?

`--derep-evidence` [compares the finished sequence with the raw pair](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/evidence.cpp#L148-L161). For [Phred quality](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phred.hpp#L6-L12) $0\le Q\le93$, the [encoder](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_evidence.hpp#L28-L50) measures support against one specified alternative in bits.

$$
b(Q)=\log_2\left(\frac{3(1-e)}{e}\right),
\qquad e=\min(0.75,10^{-Q/10}).
$$

[Each output base gets one byte](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_evidence.hpp#L61-L73). Two agreeing mates supporting the output give $\lfloor b(Q_1)+b(Q_2)\rfloor$ if both errors are below 0.75. A sole covering mate matching the output gives $128+\lfloor b(Q)\rfloor$. The high bit marks single coverage. All other cases give zero.

At position 23 the two Q40 calls give $\lfloor 2\log_2(29997)\rfloor=29$ for A and zero for C. Skip the eight-byte [header](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_evidence.hpp#L76-L91) and 22 bases of the first record.

```bash
for run in control copies
do
    od -An -tu1 -j 30 -N 1 "$run/evidence.bin"
done
```

Expect 29 then 0. Keep each file with its own `merged.fq`. The checksum covers headers, sequences, qualities, order and support bytes.

## Which sequence represents the family?

[Deduplicate with mate evidence](Derep.md#protecting-rare-changes-with-the-original-reads) in merge order.

```bash
for run in control copies
do
    fqdup derep -i "$run/merged.fq" -o "$run/representatives.fq.gz" \
        --evidence "$run/evidence.bin"
    gzip -dc "$run/representatives.fq.gz" |
        awk 'NR%4==1 {id=$1} NR%4==2 {print id,substr($0,23,1)}'
done
```

Expect `@private A` and `@parent1 C` in `control`, but only `@private C` in `copies`. All three inputs to the second run already carry C. The [representative name](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L643-L656) survives the edit. Keep the raw pairs to check the original allele.
