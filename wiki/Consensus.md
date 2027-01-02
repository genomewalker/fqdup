# Mate consensus and family representatives

We have three pairs from a small control. At position 23 both mates of `private` read A in the orientation of the fragment. The other two pairs read C. If we find only C after deduplication, at which step did we lose the A?

Let's start with the [control used to test the copy vote](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/tests/merge_alleles.sh). We know the sequences we put in. We can follow the same position from the raw reads to the representative.

## Make the three pairs

In an empty directory we can make the two FASTQ files in Bash. We take 60 bases of insert and add 20 bases of adapter to each mate. All the calls are Q40, encoded as `I` in Phred+33. We introduce the A **before** making R2.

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

Count from one in the FASTQ. For a fragment of length $L$, R1 base $p$ faces R2 base $L+1-p$. Here we want R2 base 38. Counting back from the end of the 80-base read would include the adapter and put us 20 bases away.

```bash
paste <(awk 'NR%4==1 {id=$1} NR%4==2 {print id,substr($0,23,1)}' r1.fq) \
      <(awk 'NR%4==2 {print substr($0,38,1)}' r2.fq)
```

```text
@private A    T
@parent1 C    G
@parent2 C    G
```

The T in the first R2 gives us the second A when we reverse-complement it. If we had changed only R1, we would be asking how to resolve a disagreement **within** a pair. That follows a [different rule](Merge-algorithm.md#call-bases-in-a-merged-fragment).

## Find the change in the merged reads

We will keep the original mate support in both runs. We change one option in the second run.

```bash
fqdup merge -1 r1.fq -2 r2.fq -o control --derep-evidence --debug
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

Look at the row for `private`. These are the fields we need from `alleles.tsv`. Qualities in the table are numbers. In the FASTQ the character `5` means Q20 because its character code is 53.

| Run | Position | Observed | Proposed | R1 Q | R2 Q | Donors | Action | Base in merged read |
|---|---:|---|---|---:|---:|---:|---|---|
| `control` | 23 | A | C | 40 | 40 | 2 | `retained` | A |
| `copies` | 23 | A | C | 40 | 40 | 2 | `applied` | C at Q20 |

Both runs give us three merged records of 60 bases. In `copies` the A has already gone before we run `derep`. The two other pairs support the change strongly enough to pass the [copy score](Merge-algorithm.md#how-much-can-one-copy-change-the-decision). Why did we keep A in `control`?

* The two donors have identical bases and qualities outside the disputed position. Different read names contribute no evidence to the cycle check.
* We have one sequence occurring once and another occurring twice. There are zero records with **two other identical copies**. This length class cannot support even one unlabelled change under the [opportunity limits](Merge-algorithm.md#counting-opportunities).

A to C is a transversion. It can pass the default rule in a larger library with variable donor measurements. An unlabelled A to G change opposed by both mates would be protected even there. If we want to retain all such calls in this final vote, we can use `--preserve-alleles`. The two overrides are mutually exclusive.

The [allele table](Merge.md#recover-disputed-calls) covers proposals that reached this decision with both mates supporting the old call. An empty table tells us little about disagreements between mates, calls covered by one mate, or proposals rejected before the vote. When names recur, use `sequence_offset` to locate the first base of the record in the uncompressed file. Add `position` minus one to reach the disputed base.

## What did we pass to derep?

A Q20 C in `copies/merged.fq` tells us the quality assigned after editing. We still need to know whether either original mate read C. With `--derep-evidence`, fqdup goes back to the original pair and compares both calls with the **finished** sequence at its inferred length.

For a called base with Phred quality $Q$ from 0 to 93 we use the [symmetric error model](Merge-algorithm.md#how-much-does-one-matching-base-tell-us). Against one specified alternative, a correct call has likelihood $1-e$ and the same observation under that alternative has likelihood $e/3$. Its support in bits is

$$
b(Q)=\log_2\left(\frac{3(1-e)}{e}\right),
\qquad e=\min(0.75,10^{-Q/10}).
$$

For two agreeing calls the likelihood ratios multiply, so we add the bits before rounding down. The [encoder](https://github.com/genomewalker/fqdup/blob/867b6be7e8ebcbf5027c9f01bfcf8b35efac65b4/src/derep_detail/mate_evidence.hpp) writes one byte per position.

* If both mates cover the position and both support the output base with $e_1,e_2<0.75$, the byte is $\lfloor b(Q_1)+b(Q_2)\rfloor$. Otherwise a doubly covered position gets zero. A missing call inside the overlap still occupies a position.
* If only one mate reaches the position and its call agrees with the output, the byte is $128+\lfloor b(Q)\rfloor$. The high bit marks single coverage. It contributes no extra support. A sole call that differs from the output gives zero.

At position 23 the two Q40 calls give $\lfloor 2\log_2(29997)\rfloor=29$ bits for A. When we change A to C the byte becomes zero. We can read it directly for this control. The file begins with eight bytes of header, `private` is first and we skip 22 bases to reach position 23.

```bash
for run in control copies
do
    od -An -tu1 -j 30 -N 1 "$run/evidence.bin"
done
```

We expect 29 and 0, in that order. The last eight bytes of the file hold a checksum. The checksum covers the headers, sequences, qualities, order and support bytes. Keep each file with its own `merged.fq`. If we change the merge policy, we regenerate both files together.

## Which sequence represents the family?

Now we can [deduplicate with mate evidence](Derep.md#protecting-rare-changes-with-the-original-reads). Keep the original merge order.

```bash
for run in control copies
do
    fqdup derep -i "$run/merged.fq" -o "$run/representatives.fq.gz" \
        --evidence "$run/evidence.bin"
    gzip -dc "$run/representatives.fq.gz" |
        awk 'NR%4==1 {id=$1} NR%4==2 {print id,substr($0,23,1)}'
done
```

In `control` we get two records, `@private A` and `@parent1 C`. In `copies` we get just `@private C`. The read name survived but the A did not. Have a look at the sequences we gave `derep`. In `copies` all three already carry C. Whichever representative we choose, we cannot recover the A. We can still [inspect the family](View.md) to find which reads we grouped.

If the question concerns a rare allele, keep the raw pairs, inspect the disputed rows and compare the two stages separately. Even ten copies that agree can share a substitution acquired early in PCR. Repeated sequencing can give us a precise call for a descendant while leaving the base in the original molecule uncertain.
