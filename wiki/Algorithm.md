# From reads to families

Two 75 bp reads from a 120 bp fragment share 30 bases. Merging gives one sequence for the pair. Deduplication then compares that sequence with the other fragments in the library.

## fqdup merge

Place R1 and reverse-complemented R2 on a fragment of length $L$. For read lengths $a$ and $b$, the two intervals on the insert are

$$
I_1=[0,\min(a,L)),\qquad I_2=[\max(0,L-b),L).
$$

Their intersection gives the overlap before quality trimming.

$$
o(L)=\max\{0,\min(a,L)+\min(b,L)-L\}.
$$

| Insert (bp) | Shared bases | Read-through per mate (bp) |
|---:|---:|---:|
| 50 | 50 | 25 |
| 120 | 30 | 0 |
| 140 | 10 | 0 |
| 160 | 0 | 0 |

For a 50 bp fragment, the last 25 bases of each read lie beyond the insert. Counting them in the overlap would double its length.

The [alignment code](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/alignment.cpp#L60-L134) tests offsets and counts mismatches. In 30 unambiguous columns the ordinary 8% filter admits two mismatches and rejects three. [Overlap and clipping](Merge-algorithm.md) gives the other placement tests, including the short-overlap rules.

### Consensus

For an A at Q32 opposite a G at Q20, the simple independent, symmetric error model gives the following likelihood ratio for A versus G. Let $e_i=10^{-Q_i/10}$.

$$
\frac{(1-e_1)e_2/3}{(e_1/3)(1-e_2)}\simeq 16.
$$

This example compares just two bases. The [consensus calculation](Consensus.md) also has to assign a quality to the call. Agreement between mates can still preserve a substitution that occurred before sequencing.

## Profile and split

A terminal T frequency of 0.32 against an interior frequency of 0.26 gives an excess of 0.06. If all of it came from C to T substitutions and the original C frequency was 0.20, the implied conversion fraction would be $0.06/0.20=0.30$.

That example assumes a known background. [Profile](Damage.md) estimates the background and fits the end patterns. [Split](Split.md) uses the fitted model to classify individual reads.

## fqdup sort

[Sort](Sort.md) keeps equal identifiers in input order. For workflows that match two files by identifier, check that the records with equal keys correspond. Keep an evidence file and its merged reads in their original order.

## fqdup extend

Two words $u$ and $v$ of length $k$ can follow one another if

$$
u_2\ldots u_k=v_1\ldots v_{k-1}.
$$

For example, `AACGT` could lead to `ACGTA` or `ACGTC`. If both continuations qualify, the [walk](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L605-L700) stops at the branch. See [Extend](Extend.md) for the support tests.

## Extension grouping inside fqdup derep

For reads sharing an extension key $G$, [extension grouping](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extension_groups.cpp#L80-L111) selects the first longest original and counts all members. With input positions $i$ and original lengths $\ell_i$,

$$
i^*=\min\{i\in G:\ell_i=\max_{j\in G}\ell_j\},\qquad w_G=|G|.
$$

Originals of 48, 52 and 50 bp give the 52 bp read a weight of three. Inferred flanks stay out of the representative FASTQ.

## fqdup derep

[Derep](Derep.md) filters reads by length and groups identical keys. [Damage masking](Damage-Aware-Deduplication.md) can change which positions distinguish two keys.

For PCR correction the standard search uses a reduced alphabet. A and T share a symbol, as do C and G. The search can therefore return candidates that differ at several bases. [PCR error correction](PCR-Error-Correction.md) checks those differences in the original sequences. [Family models](Family-models.md) covers how mate evidence affects a proposed join.

## Canonical hashing

With reverse complements enabled and masking off, the [canonical key](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/damage_keys.hpp#L117-L138) uses the smaller of two 128-bit XXH3 fingerprints. For reverse complement $r$ and hash $H$,

$$
K(s)=\min\{H(s),H(r(s))\}.
$$

For A, C, G and T, $r(r(s))=s$, so both orientations share a key. With `--no-revcomp` the key is $H(s)$. Even identical sequences can come from independent molecules.

[Shotgun tutorial](Shotgun-and-capture.md) · [Commands](Usage.md) · [Memory and runtime](Performance.md)
