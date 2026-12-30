# Algorithm

A cytosine that deaminates to uracil before PCR can produce a T in both mates of an amplified copy. `merge` can call that T with high confidence. To estimate how often damage contributes to such calls, `profile` compares base frequencies near the ends of reads with frequencies in the interior.

| Decision | Evidence | Method |
|---|---|---|
| Do the mates share a fragment position? | Placement and base qualities | [Overlap likelihood](Merge-algorithm.md#what-probability-are-we-estimating) |
| Is a terminal difference common in this library? | Frequencies by distance from the end | [Profile](Damage.md#reading-a-terminal-curve) and [masking](Damage-Aware-Deduplication.md#from-terminal-frequencies-to-a-mask) |
| Could clipping explain different endpoints? | Unique sequence continuations | [Extension](#fqdup-extend) |
| Should a rare sequence join a larger family? | Abundance, substitutions and mate support | [Standard correction](PCR-Error-Correction.md#decision-score) and [family models](Family-models.md) |

[Worked examples with public shotgun and capture data](Shotgun-and-capture.md)

## fqdup merge

`fqdup merge` reverse-complements R2 and aligns the original reads before trimming. For two 75-base reads from a 120-base fragment, R1 starts at position 1 and the reverse complement of R2 starts at position 46. Positions 46–75 have two observations each.

| Fragment positions | Observations | Bases in the initial consensus |
|---|---|---|
| 1–45 | R1 alone | 45 from R1 |
| 46–75 | Both mates | 30 calls, one per position |
| 76–120 | Reverse complement of R2 alone | 45 from R2 in R1 orientation |

With a base call from each mate in all 30 shared columns, two mismatches pass the [8% mismatch limit](Merge-algorithm.md#place-the-mates-before-quality-trimming) and three fail. Ordinary joins also require at least 11 called columns, a positive alignment score and a compatible placement. A repeat can veto the join.

If the calls at position 60 disagree, A at Q32 against G at Q20 gives an initial A at Q12. The merger subtracts the lower quality from the higher one. A [comparison with other copies](Merge-algorithm.md#when-other-copies-can-change-a-base) can still revise this call.

### Short fragments and adapter read-through

For a **50-base fragment**, each 75-base read continues 25 bases beyond the insert. The mates share 50 fragment positions. The extra 25 bases on each read can help locate the adapter boundary, but they supply no bases to the consensus.

For any proposed length *L*, let *a* and *b* count bases inside the fragment on R1 and R2. Each is the smaller of the read length and *L*. In an ungapped placement the overlap is

$$
\mathrm{o(L) = \max(0, a + b - L).}
$$

The 50-base fragment has complete overlap. A 140-base fragment leaves only 10 shared bases. [Tests for overlaps below 11 bases](Merge-algorithm.md#test-short-overlaps-against-competing-placements) compare alternative placements or require a read spanning the junction.

### When the mates stay separate

fqdup [chooses a high-quality interval in each mate](Merge-algorithm.md#trim-mates-that-remain-separate) and writes paired survivors to `r1.fq` and `r2.fq`. A single survivor goes to `orphan.fq`. If neither mate survives, the pair contributes no FASTQ record. Counting only `merged.fq` will underrepresent long fragments.

If you plan to deduplicate merged reads, `--derep-evidence` saves [the original mates’ support for each base](Merge.md#what-the-evidence-file-contains). Keep `merged.fq` in its original order with `evidence.bin`.

## Profile and split

[Profile](Damage.md) estimates the frequency of T at successive distances from the 5′ end across the library. [Split](Split.md) uses the fitted pattern to classify a read. Reads with too few informative positions can remain unresolved even in a library with a pronounced terminal T excess.

Use the library preparation protocol to choose between single-stranded and double-stranded models. Either preparation can undergo target capture.

## fqdup sort

[Sort](Sort.md) uses the identifier before the first space or tab in each header. A stable sort puts matching identifiers in the same order across files if each identifier occurs once in each file. Repeated identifiers need an additional check because the input order breaks ties.

**Skip sorting when using `evidence.bin`.** The evidence records follow the original order of the merged FASTQ.

## fqdup extend

Clipping can leave copies of the same fragment with different endpoints. [Extend](Extend.md) looks for a path beyond each end in a de Bruijn graph. Each vertex is a word of length *k*. An edge joins two successive words that share *k* − 1 bases.

For example, the last four bases of `AACGT` match the first four of `ACGTA`. Following that edge adds A. If the graph also supports `ACGTC`, the walk stops at `AACGT` because either A or C could come next. Even with a single continuation, the next word must have only one supported predecessor.

The extended sequences serve as **grouping keys**. Keep the original reads for the final output.

## Extension grouping inside fqdup derep

If three reads extend to the same key, fqdup carries the longest original read into the next step with a count of three. Input order breaks length ties. The count preserves the evidence from the other two observations without putting inferred flanks into the final FASTQ.

## fqdup derep

Consider two sequences that differ at one position. One occurs 20 times, the other once.

1. **Grouping.** After length filtering, the strand and [masking rules](Damage-Aware-Deduplication.md) may already put the two sequences in the same group.
2. **Candidate search.** The standard index encodes A and T alike, and C and G alike. An A↔T difference preserves the key. An A↔G difference changes it. [Other family models](Family-models.md#why-the-search-finds-a-candidate) use different indexes.
3. **Correction.** The [standard score](PCR-Error-Correction.md#decision-score) combines the original calls, their qualities and the support for the proposed parent. A high-quality difference can keep the singleton separate even at 20 to 1.

[Derep](Derep.md) writes an observed representative from each surviving group. To inspect the grouping later, request `--cluster-format` during the run and open the resulting file with [view](View.md).

## Canonical hashing

For example, `AACGTATTGCACGGTC` and its reverse complement `GACCGTGCAATACGTT` produce the same key in the default unmasked, strand-independent mode. fqdup computes the 128-bit XXH3 hash *H* of the sequence *s* and its reverse complement *r(s)*. It chooses the smaller hash.

$$
\mathrm{K(s) = \min(H(s), H(r(s))).}
$$

Taking the reverse complement simply exchanges the two hashes. With `--no-revcomp`, only the input orientation contributes. Even a perfect sequence match cannot establish that two records came from one original molecule. Independent molecules can share both endpoints, especially in a deeply sequenced capture library.

## Memory model

[Sorting](Sort.md) limits memory by spilling sorted runs to disk. Dereplication indexes distinct groups, so a library with many unique fragments can require more memory than a highly duplicated one. Extension also stores distinct words in its graph. See [memory and runtime](Performance.md#memory) for the components of each estimate.

[Inspect a family](View.md) · [Plan memory use](Performance.md#memory) · [Compare merger results](Merge-benchmarks.md)
