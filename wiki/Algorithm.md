# Algorithm

Two measurements of the same DNA fragment can disagree for different reasons. The sequencer may misread a base in one mate. A PCR error can appear in both mates and in several copies. Damage that predates amplification can recur throughout a family.

**What counts as independent evidence depends on the decision.** A second observation in the overlap helps resolve a sequencing error. Agreement between mates tells us much less about a change that was already present when the fragment was copied.

| Decision | Evidence | Method |
|---|---|---|
| Do the mates share a fragment position? | Placement and base qualities | [Overlap likelihood](Merge-algorithm.md#what-probability-are-we-estimating) |
| Is a terminal difference common in this library? | Frequencies by distance from the end | [Profile](Damage.md#reading-a-terminal-curve) and [masking](Damage-Aware-Deduplication.md#from-terminal-frequencies-to-a-mask) |
| Could clipping explain different endpoints? | Unique sequence continuations | [Extension](#fqdup-extend) |
| Should a rare sequence join a larger family? | Abundance, substitutions and mate support | [Standard correction](PCR-Error-Correction.md#decision-score) and [family models](Family-models.md) |

To run these steps on public data, follow the [shotgun and capture tutorial](Shotgun-and-capture.md).

## fqdup merge

fqdup reverse-complements R2 so both reads face the same way, then tests possible fragment lengths before quality trimming. A weak base at the end of one mate may have a strong call in the other.

Two 75-base reads from a 120-base fragment give 150 observations across 120 positions. Number the fragment from the first base of R1. The middle 30 positions have two observations each.

| Fragment positions | Observations | Bases in the initial consensus |
|---|---|---|
| 1–45 | R1 alone | 45 from R1 |
| 46–75 | Both mates | 30 calls, one per position |
| 76–120 | Reverse complement of R2 alone | 45 from R2 in R1 orientation |

Suppose both mates call a base at all 30 shared positions. The [ordinary alignment test](Merge-algorithm.md#place-the-mates-before-quality-trimming) requires at least 11 such positions and allows up to 8% mismatches. At 30 positions, two mismatches pass and three fail. The alignment must also score above zero and place the mates in a configuration that can be joined. A competing placement in a repeat can still rule it out.

At position 60, suppose R1 calls A at Q32 and the reverse complement of R2 calls G at Q20. The initial consensus takes A at **Q12**, the difference between the two scores. Evidence from other copies can change a call later. The [consensus rules](Merge-algorithm.md#call-bases-in-a-merged-fragment) explain when this can happen, even for two agreeing mates.

### Short fragments and adapter read-through

For a **50-base fragment**, each 75-base read continues 25 bases beyond the insert. The mates share 50 fragment positions. The extra 25 bases on each read can help locate the adapter boundary, but they supply no bases to the consensus.

For any proposed length *L*, let *a* and *b* count bases inside the fragment on R1 and R2. Each is the smaller of the read length and *L*. In an ungapped placement the overlap is

$$
\mathrm{o(L) = \max(0, a + b - L).}
$$

The two placements give 75 + 75 − 120 = 30 and 50 + 50 − 50 = 50. A short **fragment** can therefore have complete overlap. A short **overlap** presents the opposite problem. Just a few matching bases may coincide by chance. [Tests for overlaps below 11 bases](Merge-algorithm.md#test-short-overlaps-against-competing-placements) compare alternative placements or require a read spanning the junction.

### When the mates stay separate

fqdup [chooses a high-quality interval in each mate](Merge-algorithm.md#trim-mates-that-remain-separate) and writes paired survivors to `r1.fq` and `r2.fq`. A single survivor goes to `orphan.fq`. If neither mate survives, the pair contributes no FASTQ record. Counting only `merged.fq` will underrepresent long fragments.

If you plan to deduplicate merged reads, `--derep-evidence` saves [the original mates’ support for each base](Merge.md#what-the-evidence-file-contains). Keep `merged.fq` in its original order with `evidence.bin`.

## Profile and split

Suppose T occurs more often at the 5′ end than in the interior. [Profile](Damage.md) estimates how that excess changes with distance from the end. [Split](Split.md) uses the fitted pattern to classify individual reads and can leave a read unresolved. A library can show clear terminal damage even when most reads carry too little evidence to classify individually.

Choose the damage model according to how the library was prepared. Capture enriches selected targets. It does not tell you whether the library was made with a single-stranded or double-stranded protocol.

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

Suppose one sequence occurs 20 times and another occurs once. They differ at a single position. Before treating the rare sequence as a copying error, fqdup has to answer three questions.

1. **Are they already equivalent?** After filtering by length, fqdup groups reads under the chosen strand and [terminal masking rules](Damage-Aware-Deduplication.md).
2. **Can the search find the common sequence?** In the standard search, A and T share one index value and C and G share the other. An A↔T difference preserves the key. An A↔G difference changes it. [Other family models](Family-models.md#why-the-search-finds-a-candidate) retrieve candidates under different assumptions.
3. **Is the proposed correction credible?** The [standard correction score](PCR-Error-Correction.md#decision-score) uses the original calls, their qualities and the support for the proposed parent. A high-quality difference can keep the rare sequence separate even at a count ratio of 20 to 1.

[Derep](Derep.md) writes an observed representative from each surviving group. To inspect the grouping later, request `--cluster-format` during the run and open the resulting file with [view](View.md).

## Canonical hashing

For example, `AACGTATTGCACGGTC` and its reverse complement `GACCGTGCAATACGTT` produce the same key in the default unmasked, strand-independent mode. fqdup computes the 128-bit XXH3 hash *H* of the sequence *s* and its reverse complement *r(s)*. It chooses the smaller hash.

$$
\mathrm{K(s) = \min(H(s), H(r(s))).}
$$

Taking the reverse complement simply exchanges the two hashes. With `--no-revcomp`, only the input orientation contributes. Even a perfect sequence match cannot establish that two records came from one original molecule. Independent molecules can share both endpoints, especially in a deeply sequenced capture library.

## Memory model

Two libraries with the same number of reads can need very different amounts of RAM. [Sorting](Sort.md) limits memory by spilling sorted runs to disk. Dereplication indexes distinct groups, so a library with many unique fragments can require more memory than a highly duplicated one. Extension also stores distinct words in its graph. See [memory and runtime](Performance.md#memory) for the components of each estimate.

[Inspect a family](View.md) · [Plan memory use](Performance.md#memory) · [Compare merger results](Merge-benchmarks.md)
