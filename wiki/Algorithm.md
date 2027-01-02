# From two reads to a family of sequences

Suppose we find a T at the first position of a fragment. R1 and R2 agree. We sequence ten copies of the fragment and all ten have the same T. How many times have we observed the base that was present in the living organism?

We have to place the observations on the history of the molecule. Take a genomic C. If it deaminates to uracil before amplification, a polymerase can incorporate A opposite it. After amplification we can read T in every copy. Increase the sequencing depth as much as you like and we may still call T.

We will follow a fragment through fqdup. At each step we will change the unit we count. The links give the equations, parameters and exceptions for that particular calculation.

## fqdup merge

Take two reads of 75 bases. Assume for the moment that the fragment is 120 bases long and has no indels. Number its positions from 1. After reverse complementing R2 we have

```text
position   1               46        75              120
R1         |-------------------------|
RC(R2)                     |--------------------------|
                           < 30 bp  >
```

Write $a$ and $b$ for the read lengths and $L$ for a candidate insert length. The parts of the reads that fall inside the insert cover the closed intervals

$$
I_1=[1,\min(a,L)],\qquad
I_2=[\max(1,L-b+1),L].
$$

Their intersection gives the number of shared positions before excluding ambiguous calls.

$$
o(L)=\max\{0,\min(a,L)+\min(b,L)-L\}.
$$

With 30 called columns, two disagreements give $2/30=6.67\%$, three give $3/30=10\%$. Two pass the ordinary 8% mismatch check. Three fail it, but a second test can still recover the pair. To accept the placement we also need the score, overlap and ambiguity checks in the [merge algorithm](Merge-algorithm.md).

### Short fragments and adapter read-through

Try changing only $L$. For a read of length $a$ we have $\max(0,a-L)$ bases beyond the insert.

| Insert | Shared positions | Beyond the insert per mate | What can we see? |
|---:|---:|---:|---|
| 50 | 50 | 25 | Both reads cover the entire fragment and run into the adapters. |
| 120 | 30 | 0 | We see the middle twice. |
| 140 | 10 | 0 | A short match can also occur at a different placement. |
| 160 | 0 | 0 | We have no observations for positions 76–85. |

The expression $a+b-L$ would give 100 bases of overlap for a 50 bp insert. It counts the read-through twice. This is one reason to consider the adapter boundary and the placement together. [Short overlap tests](Merge-algorithm.md#test-short-overlaps-against-competing-placements) deal with the other extreme.

### Which base do we call?

A Phred score $Q$ represents a nominal error probability $e=10^{-Q/10}$. Suppose R1 reports A at Q32 and the other read, in the same orientation, reports G at Q20. For an illustration assume that all three wrong calls are equally likely and that the two sequencing errors are independent given the copied base $B$. The likelihood ratio is

$$
\frac{P(A,G\mid B=A)}{P(A,G\mid B=G)}
=\frac{(1-e_1)e_2/3}{(e_1/3)(1-e_2)}
\approx 16.
$$

This compares two hypotheses about **the copy we sequenced**. We have left out the other two bases and any prior on them. The ratio alone does not give the probability that the genomic base was A. See [consensus](Consensus.md) for the actual quality calculation and the checks before replacing a call.

### When the mates stay separate

For $P$ input pairs, let $M$ pairs merge, $B$ retain both mates separately, $S$ retain one mate and $D$ lose both. Count each pair exactly once. Count the two surviving mates twice when counting FASTQ records.

$$
P=M+B+S+D,\qquad N_{\mathrm{FASTQ}}=M+2B+S.
$$

[Merge](Merge.md) writes a separate file for each stream. [Trim](Trim.md) covers the related problem of finding the end of the insert when we have only one read.

## Profile and split

Return to the T at position one. If 32 of 100 called bases are T and the interior frequency of T is 0.26, the observed excess is $0.32-0.26=0.06$. What proportion of the original cytosines would we have to convert to explain that excess?

For a simple calculation suppose the undamaged terminal composition equals the interior composition, the C frequency is 0.20, and the only change is C to T with probability $d$.

$$
p_T'=p_T+d\,p_C,\qquad p_C'=(1-d)p_C.
$$

We would need $d=0.06/0.20=0.30$ and would expect the C frequency to fall to 0.14. Look for that decrease. A T excess with no loss of C is a good reason to question the assumptions. Even under this model the fraction of observed T calls due to conversion is $0.06/0.32=0.1875$.

These three numbers answer different questions. [Profile](Damage.md) explains the fit to each end and the checks on composition. [Split](Split.md) evaluates a read under competing models. [Gen](Gen.md) lets us work in the other direction and generate substitutions from specified probabilities.

## fqdup sort

Imagine a file with records `b`, `a` and `a`. Sorting by identifier places the two `a` records first. The [stable sort](Sort.md) keeps the first `a` ahead of the second. If we independently sort a file in which the two `a` records had already been exchanged, the identifiers will line up but the sequences may be paired incorrectly.

Use unique identifiers to match originals and extensions. When we have `evidence.bin`, keep the FASTQ in merge order. The evidence follows the records by position.

## fqdup extend

Suppose we clipped one copy of a fragment a few bases earlier than another. We would like both copies to have the same key. How far can we walk along sequences observed elsewhere in the library?

Consider words of length $k$. A possible step from $u$ to $v$ requires

$$
u_2\ldots u_k=v_1\ldots v_{k-1}.
$$

With $k=5$ for illustration, `AACGT` can lead to `ACGTA` or `ACGTC`. If both continuations have support we stop. With just one continuation we must still check the supported predecessors of the next word. A single outgoing edge can lead into a branch in the opposite direction. [Extend](Extend.md) explains how support is counted, which words enter the graph and where a walk ends.

## Extension grouping inside fqdup derep

Let $G$ be the set of reads with a common extension key. If their original lengths are 48, 52 and 50 bases, we carry the 52 bp read forward with a weight of three. For ties we take the first longest original. With input positions $i$ and original read lengths $\ell_i$, the selection is

$$
i^*=\min\{i\in G:\ell_i=\max_{j\in G}\ell_j\},\qquad w_G=|G|.
$$

Inferred flanks can change which reads we group. We write the observed sequence of the representative.

## fqdup derep

Suppose we have 20 copies of one sequence and a single read differing at one position. Before asking whether the singleton is a PCR error, check whether we ever compared the two sequences.

1. Did both pass the length filter? Which orientation and [masked positions](Damage-Aware-Deduplication.md) defined their keys?
2. Did the index return the larger group? In the standard search a projection groups A with T and C with G. A change from A to T leaves this projection unchanged. A change from A to G alters it. A match in a reduced alphabet still requires verification in the original sequence.
3. What evidence supports joining the groups? [Standard correction](PCR-Error-Correction.md) uses abundance and the quality and location of differences. [Family models](Family-models.md) describes the alternatives when we have observations from the two mates.

### How many independent observations?

Take two mates with observations $x_1,x_2$. Let $B$ denote the base in their common template and $G$ the genomic base. If the observations are independent conditional on $B$, the likelihood marginalised over that single template is

$$
P(x_1,x_2\mid G)=
\sum_b P(B=b\mid G)P(x_1\mid b)P(x_2\mid b).
$$

Putting the sum inside a product over mates would draw a new template for each observation. The same issue arises for fragments with a shared PCR ancestor. This identity explains the distinction between mate support and molecular replication. fqdup does not infer a complete PCR genealogy. See [derep](Derep.md) for the evidence available to each model and [view](View.md) for the links it records.

## Canonical hashing

In the unmasked, strand-independent exact grouping step, let $r(s)$ denote the reverse complement of sequence $s$ and $H$ its 128-bit XXH3 fingerprint. The key is

$$
K(s)=\min\{H(s),H(r(s))\}.
$$

Since $r(r(s))=s$, we get $K(r(s))=K(s)$. Try `AACGTATTGCACGGTC` and `GACCGTGCAATACGTT`. With `--no-revcomp` the key uses only the input orientation. A hash collision and a biological coincidence are distinct problems. Even comparing every base cannot separate two independent molecules whose sequenced inserts are identical.

## Memory model

An external sort can write completed runs to disk. A family index has to find a possible relative among distinct sequences already represented. For a fixed number of reads, doubling the number of distinct sequences can therefore change the memory needed for grouping while barely affecting the sort. See [memory and runtime](Performance.md) for estimates and a measurement on ten million pairs.

[Work through a library](Shotgun-and-capture.md) · [Commands](Usage.md) · [Merge benchmarks](Merge-benchmarks.md)
