# Algorithm

[Tutorial](Shotgun-and-capture.md) · [Command index](Usage.md) · [Benchmark definitions](Merge-benchmarks.md#fragment-recovery)

A **pair** consists of two observations of one library fragment. A **family** is a set of records grouped by sequence evidence. A **molecule count** requires assumptions about amplification and coincident sequences. The distinction matters when many fragments cover the same captured target.

## fqdup merge

Reverse complement the second mate. For read lengths $\mathrm{n_1,n_2}$ and proposed fragment length $\mathrm{L}$, R1 covers $\mathrm{[0,n_1)}$ and the reversed mate covers $\mathrm{[L-n_2,L)}$. Intersect both with the proposed fragment. Their shared length in the ungapped case is

$$
\mathrm{o(L)=\max\{0,\min(n_1,L)-\max(0,L-n_2)\}.}
$$

With two 75-base reads, a 110-base insert gives 40 bases of overlap. A 50-base insert gives 50 bases of overlap and 25 bases beyond each insert end. Counting the read-through sequence as overlap would inflate support for the short placement.

[Placement and consensus](Merge-algorithm.md) explains how candidates compete, how qualities enter the call and what happens when no placement wins. Save [mate evidence](Derep.md#protecting-rare-changes-with-the-original-reads) if the next step needs to distinguish a disagreement from two concordant observations.

## Profile and split

[Profile](Damage.md) estimates end-specific substitution patterns from the library. [Split](Split.md) asks which records support that pattern. Capture changes sampling depth. Double- versus single-stranded preparation changes the substitution model. A captured library can have either preparation.

## fqdup sort

[Sort](Sort.md) orders records by the header identifier. A synchronized join between two files requires matching keys in the same order. This differs from grouping by sequence. With `evidence.bin`, retain merge order and skip sorting.

## fqdup extend

Two copies trimmed to different lengths can share a path through a de Bruijn graph. [Extend](Extend.md) counts observed words of length $\mathrm{k}$ and follows supported continuations. A read of length $\mathrm{L}$ supplies at most $\mathrm{\max(0,L-k+1)}$ words. Repeated sequence can make a continuation ambiguous.

## Extension grouping inside fqdup derep

Extended sequences serve as grouping keys. For each group, fqdup carries the longest original read forward, breaking length ties by input order. The group count accompanies it. If three reads become one representative at this step, that representative contributes three observations to subsequent grouping. Inferred flanks never enter the final FASTQ.

## fqdup derep

1. Apply length filters and build exact sequence groups under the chosen [strand and masking rules](Damage-Aware-Deduplication.md).
2. Retrieve plausible parents. The [search proof](Family-models.md#why-the-search-finds-a-candidate) depends on the permitted substitutions and family model.
3. Evaluate the original bases, qualities, support and rivals. A retrieved candidate may fail the [PCR decision](PCR-Error-Correction.md#decision-score).
4. Write observed representatives. Inspect counts and recorded joins with [view](View.md).

## Canonical hashing

Let $\mathrm{H}$ denote the 128-bit hash and $\mathrm{r}$ reverse complementation. In the ordinary unmasked mode the key is

$$
\mathrm{K(s)=\min\{H(s),H(r(s))\}.}
$$

Since $\mathrm{r(r(s))=s}$ on A/C/G/T, reversing a read exchanges the two arguments and leaves the minimum unchanged. `--no-revcomp` retains orientation. Identical keys are evidence of sequence identity under those transformations. Even two truly identical fragments may have different molecular origins.

## Memory model

External sorting trades temporary space for resident memory. Deduplication retains an index of distinct groups, so the number and length of distinct sequences matter as well as total depth. Extension adds a graph whose size depends on distinct words. [Memory and runtime](Performance.md#memory) separates those costs.
