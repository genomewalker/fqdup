# fqdup derep

[Algorithm](#algorithm) · [Family models](Family-models.md) · [Damage masking](Damage-Aware-Deduplication.md) · [PCR correction](PCR-Error-Correction.md)

`fqdup derep` writes one original FASTQ record per family. Add `-c` to keep the copy counts.

In the [Yuka mammoth shotgun example](Shotgun-and-capture.md), 567,391 merged reads yielded **566,171 representatives** with mate evidence. Run `guarded` on the unchanged merge output.

```bash
fqdup derep -i paired/merged.fq -o guarded.fq.gz \
    --evidence paired/evidence.bin -c counts.tsv.gz
gzip -dc counts.tsv.gz | cut -f2,3 | head
```

On the same reads sorted by ID, `standard` kept 565,460 representatives. The difference of 711 reflects several [family rules](Family-models.md). Family size counts assigned copies. Independent molecules can have identical inserts.

## Choose an input

Process one physical library at a time. Pool its lanes before sorting.

| Available input | Preparation | Use |
|---|---|---|
| Merged reads alone | [Sort by read ID](Sort.md) | [Standard deduplication](#standard-deduplication) or [compare the family models](#other-family-models) |
| `merged.fq` and `evidence.bin` from the same merge | Leave the FASTQ exactly as written | Use `--evidence` to protect supported differences |
| Full ungapped inserts and both raw mates | Sort all three on the same IDs | Use `--mate1` and `--mate2` to reconstruct mate support |
| Merged reads and the complete raw pairs, including those absent from the merge | Sort all three on the same IDs | Use `--family-model oriented` and `--pair-links` to inspect missing pairs |

Use separate paths and keep files unchanged across passes. Supply plain or gzipped four-line FASTQ with a nonempty uppercase DNA sequence and one Phred+33 byte per base. The [length limit](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L567-L575) after filtering is 65,535 bases.

### Protecting rare changes with the original reads

Save mate support during [merging](Merge.md).

```bash
fqdup merge -1 R1.fq.gz -2 R2.fq.gz -o merged --derep-evidence
fqdup derep -i merged/merged.fq -o guarded.fq.gz --evidence merged/evidence.bin
```

Keep `merged.fq` intact. The [evidence writer](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/evidence.cpp#L215-L247) and [reader](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_evidence.hpp#L79-L115) use $16+\sum_i L_i$ bytes for merged lengths $L_i$, including an eight-byte header and an eight-byte checksum over headers, sequences, qualities and support in order. Each base has one [support byte](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_evidence.hpp#L41-L73). Overlap disagreements and [consensus calls](Merge-algorithm.md#when-other-copies-can-change-a-base) absent from both mates get zero support.

For full ungapped inserts without an evidence file, use the original mates.

```bash
fqdup derep -i merged.sorted.fq.gz -o guarded.fq.gz --damage off \
    --mate1 R1.sorted.fq.gz --mate2 R2.sorted.fq.gz
```

Preserve both 5′ ends. R1 starts at the left of the insert and R2 at the right on the opposite strand. A merged A, C, G or T absent from both mates fails this join.

For the [raw join](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_guard.hpp#L24-L52), match the first header token without a terminal `/1` or `/2`. Remove merged-only prefixes such as AdapterRemoval's `M_` before sorting. IDs must be unique and strictly increasing in byte order. R1 and R2 must match in lockstep. Extra raw pairs are fine.

Either source selects `guarded`. Choose one. The [mate guard](Family-models.md#what-the-original-mates-can-establish) can reject an oriented join or change the representative. One change seen once by one mate cannot split a family. Both mates can confirm a PCR error that arose before sequencing.

### Other family models

Without mate evidence, `standard` groups reverse complements together by default. Use `--no-revcomp` to separate strands. For exact grouping alone, use plain input with `--damage report --no-error-correct`.

| Model | Comparisons | At risk |
|---|---|---|
| `standard` | [Ordinary correction](#algorithm) compares a less abundant group with a more abundant one | An isolated low-quality difference |
| `oriented` | One-substitution links from 21 bases, including links between repeated groups, preserving strand | A variant confined to one fragment length |
| `guarded` | Oriented comparisons with original mate evidence | A singly covered private change with too little support |
| `auto` | At least 30 bases, a singleton against a repeated founder at one or two substitutions | A singleton that looks like a copying error |
| `capture` | The same search with extra checks on founder support and recurrent alternatives | A real variant with little supporting evidence |

The four [experimental models](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L1878-L1905) require correction, plain input and `--damage report` or `--damage off`. Omit extensions, prior counts, `--errcor-*`, `--b3-*`, `--pcr-*` and `--protect-transversions`.

```bash
fqdup derep -i sorted.fq.gz -o oriented.fq.gz --damage off --family-model oriented
```

`oriented` and `guarded` preserve strand. [One-substitution chains](Family-models.md#following-an-oriented-family) can connect distant sequences. Recurrent 21-base contexts can split them. From 30 bases, an isolated singleton can join a repeated neighbor within three substitutions. Cluster links show differences from the representative, without establishing PCR order.

For enriched libraries, `capture` keeps repeated founders separate. Optional [allele support](Family-models.md#which-variants-reach-the-capture-evidence-table) leaves assignments unchanged. A missing row cannot rule out a variant.

```bash
fqdup derep -i sorted.fq.gz -o capture.fq.gz \
    --family-model capture --capture-evidence support.tsv
```

## Inspect pairs missing from the merged file

`--pair-links` reports raw pairs absent from the merged file. It leaves the oriented families and FASTQ unchanged. Use correction, both complete raw files and no `--evidence`.

In the [four-pair example](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/tests/pair_links.sh#L8-L38), `p1` and `p4` merged to identical 84-base inserts. The family keeps `p1` with count two. The other pairs can point to it without adding copies.

```bash
fqdup derep -i merged.sorted.fq.gz -o representatives.fq.gz \
    --family-model oriented --cluster-format families.fqcl \
    --mate1 R1.sorted.fq.gz --mate2 R2.sorted.fq.gz \
    --pair-links pairs.tsv
cat pairs.tsv
```

The [expected rows](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/tests/pair_links.sh#L51-L57) both point to family 0.

```text
raw_pair  id  action  candidate_group  segment_test         reason
2         p2  keep    0                compatible           pass
3         p3  keep    0                private_base_signal  pass
```

Check base 26 in R1. It is C in `p2` and G in `p3`.

```bash
gzip -dc R1.sorted.fq.gz | awk 'NR % 4 == 1 {id=$1} NR % 4 == 2 {print id, substr($0,26,1)}'
```

### How candidates qualify

Use the [ID rules above](#protecting-rare-changes-with-the-original-reads) and three distinct files. [All records](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/pair_links.cpp#L40-L53) need uppercase ACGTN, printable Phred+33 and lengths of 1–65,535 bases. Mate suffixes must match the file. A merged record excluded by length still accounts for its ID but cannot supply a match. If none survives, the command stops before replacing outputs.

Let $X$ be R1, $Y$ the reverse complement of R2 with qualities reversed, and $Z$ a merged donor. Their lengths are $n,r,L$. At zero-based insert offset $i$, compare $X_i$, $Y_{i+r-L}$ and $Z_i$ wherever defined. Intervals exclude the right endpoint.

```text
insert coordinate       0          24  29          55 60         84
donor                   [-----------------------------------------)
R1                      [---------------------------)
reverse complement R2                  [--------------------------)
coverage                [ R1 only     )[    both   )[    R2 only  )
```

Here $n=r=55$ and $L=84$. The 26-base overlap is $[29,55)$. **Only R1 covers base 26** (offset 25).

The [seed search](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/pair_links.cpp#L59-L76) needs $n,r\ge24$ and [donors of at least 48 bases](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/pair_links.cpp#L230-L256). For $a,b\in\lbrace0,12\rbrace$, a key matches when both 12-base words agree at the specified offsets.

$$
X[a,a+12)=Z[a,a+12),\qquad
Y[r-b-12,r-b)=Z[L-b-12,L-b).
$$

An N invalidates the key. The search drops a key when its 257th donor arrives. Repetitive ends, short mates and seed errors can hide relatives.

The [base score](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/pair_links.cpp#L79-L99) assumes independent symmetric errors at Phred scores 0–93. Calls from one underlying base agree with probability $p$, including shared errors.

$$
e(Q)=\min(0.75,10^{-Q/10}),\qquad p=(1-e_1)(1-e_2)+e_1e_2/3.
$$

Against independent uniform bases the contribution in bits is

$$
s(u,v)=
\begin{cases}
0 & \text{either call is N},\\
\log_2(4p) & u=v,\\
\log_2(4(1-p)/3) & u\ne v.
\end{cases}
$$

The [cutoff](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/pair_links.cpp#L261-L267) counts all merged records $M$ before filtering and all missing pairs $U$. [Score each donor once](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/pair_links.cpp#L137-L168), excluding each mate's own 24-base seed span. With $u=\min(r,L)$, require

$$
T=\log_2\max(1,MU),\qquad L\lt n+r,
$$

$$
S_1=\sum_{i=24}^{\min(n,L)-1}s(X_i,Z_i)\ge T,\qquad
S_2=\sum_{i=L-u}^{L-25}s(Y_{i+r-L},Z_i)\ge T.
$$

Empty sums are zero. **Worked example.** With $M=U=2$, each flank needs two bits. The intervals are $[24,55)$ and $[29,60)$. A Q40 match against Q40 gives 1.9997 bits and a mismatch about $-11.873$. For `p3`, $S_1\approx30(1.9997)-11.873\approx48.12$ and $S_2\approx61.99$. Repeated fragments violate the uniform background, so the cutoff gives no false match rate.

All passing donors must agree on $L$. The [overlap test](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/pair_links.cpp#L169-L185) compares the mates directly, including overlapping seeds, at every integer placement $1\le l\lt n+r$.

$$
O(l)=\sum_{i=\max(0,l-r)}^{\min(n,l)-1}s(X_i,Y_{i+r-l}).
$$

Require $O(L)\gt0$ and $O(L)\gt O(l)$ for every other placement. All passing donors must belong to one family. In `p3`, the 26 matching bases give 51.99 bits at length 84. The change at offset 25 lies outside the overlap.

### What the segment test detects

For each possible base $b\in\lbrace\mathrm{A,C,G,T}\rbrace$, the [observation vector](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/pair_links.cpp#L100-L107) for call $x$ is

$$
P_x(b)=
\begin{cases}
1/4 & \text{call missing or N},\\
1-e(Q_x) & b=x,\\
e(Q_x)/3 & b\ne x.
\end{cases}
$$

The [segment test](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/pair_links.cpp#L110-L135) normalizes the product of the mate vectors at $k=i+r-L$. Averaging the dot products over qualifying donor records $J$ is equivalent to using their mean vector $z_i$. Repeated records count individually.

$$
q_i(b)=\frac{P_{X_i}(b)P_{Y_k}(b)}
{\sum_c P_{X_i}(c)P_{Y_k}(c)},\qquad
z_i(b)=\frac{1}{|J|}\sum_{j\in J}P_{Z_{j,i}}(b).
$$

The dot product gives the same-base weight. Sharing the remaining weight among three alternatives gives substitution odds $R_i$.

$$
d_i=\sum_b q_i(b)z_i(b),\qquad
R_i=\frac{\max(0,1-d_i)}{3d_i}.
$$

Split the insert into R1 alone ($k\lt0$), both mates ($k\ge0$ and $i\lt n$) and R2 alone ($i\ge n$). Any nonempty region $A$ triggers `private_base_signal` if

$$
\frac{1}{|A|}\sum_{i\in A}R_i\ge1.
$$

For `p3`, Q40 G against Q40 C at offset 25 gives $d_i\approx0.00006666$ and $R_i\approx5000$. The 29 R1-only positions average about 172.4. A uniform vector gives $d_i=1/4$ and $R_i=1$, so an uninformative region can also trigger the flag. Neither result establishes common molecular origin.

| TSV column | Meaning |
|---|---|
| `raw_pair`, `id` | One-based ordinal in the complete raw files and normalized ID |
| `action` | Always `keep` |
| `candidate_group` | Zero-based family number in this run's [FQCL](cluster-format.md), or `.` |
| `segment_test` | `private_base_signal`, `compatible` or `.` when no family qualifies |
| `reason` | In order, `unseeded` for no usable hit, `flank` for no donor passing overlap geometry and flank scores, `length` for conflicting lengths, `overlap` for nonpositive, tied or inferior placement, `ambiguous` for multiple families, otherwise `pass` |

Allow two extra merged-file passes. The [ID join](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/pair_links.cpp#L195-L225) stores one bit per raw pair and up to four 64-bit keys per missing pair. Only requested keys acquire donor lists. If any pairs are missing, the [scoring pass](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/pair_links.cpp#L267-L286) rereads both raw files one pair at a time.

## Standard deduplication

Choose one command for an ID-sorted FASTQ.

```bash
fqdup derep -i sorted.fq.gz -o plain.fq.gz
fqdup derep -i sorted.fq.gz -o auto.fq.gz --extend
fqdup derep -i sorted.fq.gz -o supplied.fq.gz --extended extended.sorted.fq.gz
```

### Extension handling

The first command groups the supplied reads. `--extend` builds the [extension graph](Extend.md) with its defaults, the library type and requested threads. Its damage fit runs even with `derep --damage off`. To change graph settings, run `fqdup extend` separately.

`--extended` requires separate regular files with [matching record counts and first header tokens](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extension_groups.cpp#L30-L53) in order, including mate suffixes. Keep both files unchanged through both scans.

Group by the length and [canonical hash](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/damage_keys.hpp#L117-L137) of each extension, using only the forward hash with `--no-revcomp`. For originals $x_i$ in group $G$, the [selected row and weight](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extension_groups.cpp#L86-L112) are

$$
i_G=\min\lbrace i\in G:|x_i|=\max_{j\in G}|x_j|\rbrace,\qquad w_G=|G|.
$$

The longest original wins, with ties going to the first row. Length filtering follows selection. For example, originals of 29 and 30 bases with the same extension yield a 30-base record of weight two. `--max-length 29` drops both.

A private directory under `TMPDIR` or the system default holds selected originals and, for `--extend`, uncompressed extensions. Only originals reach the output.

### Reuse existing counts

Carry counts from a matching [cluster history](cluster-format.md) into a plain run.

```bash
fqdup derep -i sorted.fq.gz -o first.fq.gz --cluster-format first.fqcl
fqdup derep -i first.fq.gz -o second.fq.gz --prior-fqcl first.fqcl -c counts.tsv.gz
```

Each representative must [match once](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L390-L451) by full header, sequence and quality, even if later excluded by length. Reordering can change which read wins a tie. Regenerate older histories without fingerprints from the originals.

The new genealogy covers this run only. Each [replayed weight](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L644-L668) inherits the representative's orientation because the prior lacks a strand histogram.

## Algorithm

<a id="which-reads-enter-the-index"></a>

### Indexing and length filters

By default `--damage report` [samples during indexing](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L597-L610), before length filtering. The [first five million records](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/damage_profile_estimate.cpp#L491-L508) retain their original orientation. Reads below 30 bases occupy a slot but [skip the fit and adapter scan](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/damage_profile_estimate.cpp#L42-L80). The scan covers the first million eligible reads in the sample. With extensions, sampling uses selected originals.

`--damage off` skips estimation. [Collapse and adapter refits](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L1971-L2014) run before indexing. Manual amplitudes override fitted values after QC.

The [length filter](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/pair_links.hpp#L8-L13) requires $L\ge L_{\min}$ and either $L_{\max}=0$ or $L\le L_{\max}$ (defaults 16 and 0). Normally $B(x)=x$. An active [collapse mask](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/damage_keys.hpp#L51-L73) groups C with T at marked 5′ distances and G with A at marked 3′ distances. Single-stranded mode applies both classes at either end, keeping the classes distinct.

The [key](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L324-L365) uses 128-bit XXH3 $h$ after masking each orientation separately. The [group count](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L611-L665) sums input weights.

$$
K(x)=\bigl(L,\min\lbrace h(B(x)),h(B(\mathrm{rc}(x)))\rbrace\bigr),
\qquad n_g=\sum_{i:K(x_i)=g}w_i.
$$

`--no-revcomp` uses only $h(B(x))$. Plain records weigh one unless replaying counts or using [extension weights](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L1313-L1318).

<a id="which-original-do-we-keep"></a>

### Choosing an original

The first record wins unless collapse is active. For mask indicator $M_j$, the [terminal score](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L372-L387) on the input strand is

$$
D(x)=\min\left(255,\sum_{j=0}^{\min(32,L)-1}
M_j\left(\mathbf{1}\lbrace x_j=\mathrm{T}\rbrace+\mathbf{1}\lbrace x_{L-1-j}=\mathrm{A}\rbrace\right)\right).
$$

Only a [strictly higher score](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L644-L659) replaces the output record. Correction keeps the first indexed sequence and qualities. The score counts terminal T and A even in single-stranded mode. For example, if only distance zero is marked, otherwise identical reads starting with C and T can share a key. The T wins, which can bias a new damage estimate upward.

<a id="when-do-we-join-different-sequences"></a>

### Joining different sequences

For an ordinary [standard correction](PCR-Error-Correction.md), apply these tests in order.

1. Remove [contiguous masked runs](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/damage_keys.hpp#L76-L83) of lengths $m_5,m_3$ without overlap. Require equal lengths, ACGT throughout and an [interior](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L137-L169) of $L-m_5-m_3\ge20$.
2. The uncapped index groups interiors by [A/T versus C/G](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/projection.hpp#L8-L15). A positive bucket cap uses [block pairs](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L351-L379) and can miss parents. [Verification](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/packed_ops.hpp#L38-L42) allows only A↔T or C↔G. `--protect-transversions` protects those too.
3. For original parent and child counts $P,C$, [require](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L660-L708) $P\gt C$ and one or two differences. Two differences require $C\le2$. If a parent has already joined another bin, [use the root count for scoring](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1151-L1178) and the original parent for recurrence. The [empirical score](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/errcor_empirical.hpp#L202-L209) must be positive. See the [score derivation](PCR-Error-Correction.md#decision-score).
4. A mismatch at Q25 or higher blocks a join. So does an alternate at the same position with at least $\max(2,\text{snp-min-count})$ copies among the parent's candidate children, including the child's own copies. The [one-site](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1287-L1308) and [two-site](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1232-L1261) tests therefore admit only singletons at the [defaults](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/arena.hpp#L125-L148).

Consider [parent counts in descending order](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L849-L856). Within the first tier that passes, [rank parents](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1093-L1133) by likelihood relative to a perfect match. For child qualities $Q_i$ at differing sites $J$, the [Phred conversion](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/lr_score.hpp#L8-L13) and ranking give

$$
p_i=\min\left(0.75,10^{-\min(60,\max(1,Q_i))/10}\right),\qquad
\mathcal L=\prod_{i\in J}\frac{p_i}{3(1-p_i)}.
$$

The ranking assumes independent calls and equally likely alternatives. A random call contributes one. For example, two Q5 differences give about 0.024 and one Q24 difference gives 0.0013. At equal count the first parent wins if both pass. A tie for best likelihood leaves the child separate for this pass. An accepted child adds its copies to the root.

## CLI reference

```text
fqdup derep -i INPUT -o OUTPUT [options]
fqdup derep --help
fqdup derep --help-advanced
```

| Option | Meaning and default |
|---|---|
| `-i`, `--input FILE` | Required FASTQ sorted by ID, or unchanged merge output with `--evidence` |
| `-o`, `--output FILE` | Representative FASTQ, required unless a split file is requested |
| `-p`, `--threads N` | Worker threads, zero for automatic selection by default |
| `--max-mem GB` | Nonnegative preflight ceiling for estimated correction memory, zero disables it |
| `--min-length N` | Minimum length in bases, default 16, zero disables |
| `--max-length N` | Maximum length in bases, zero by default for no cutoff, otherwise at least the minimum |
| `--no-revcomp` | Keep strands separate. Automatic for `oriented` and `guarded` |
| `--family-model MODE` | `standard` by default without mates, `guarded` by default with mate support, or `auto`, `capture`, `oriented` |
| `--evidence FILE` | Support saved by `merge --derep-evidence`, guarded only |
| `--mate1 FILE`, `--mate2 FILE` | Sorted raw R1 and R2 together for guarded joins or the oriented pair report |
| `--pair-links FILE` | Plain TSV for missing pairs, oriented with both raw files |
| `--capture-evidence FILE` | Plain TSV of local allele support, capture only |
| `--extend` | Build grouping extensions internally |
| `-e`, `--extended FILE` | Use precomputed extensions in matching order instead |
| `-c`, `--cluster-stats FILE` | Compressed TSV of retained group counts |
| `--cluster-format FILE` | Write FQCL history. Requires correction and excludes both gap options. |
| `--prior-fqcl FILE` | Restore counts from matching history, plain standard input only |
| `-h`, `--help`, `--help-advanced` | Show common or extended options |

The Linux [memory estimate](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L1358-L1398) is $1.25\max(W,R+bN)/2^{30}$ GiB for resident bytes $R$, high-water mark $W$ and $N$ indexed groups. Bytes per group $b$ are 32 for standard, 40 with empirical indel rescue, 96 for auto or oriented, 104 for guarded, 128 for capture and 256 with capture evidence. An estimate above a positive ceiling stops correction. Actual [peak memory](Performance.md#memory) can be higher.

### Damage variant collapsing (default `report` — fit + QC, no clustering use)

Inspect the library with [`fqdup profile -i sorted.fq.gz`](Damage.md) before choosing `collapse`.

| Option | Meaning and default |
|---|---|
| `--damage MODE` | `report` by default, `off` skips the fit, `collapse` also uses the mask |
| `--library-type TYPE` | `auto` by default, `ds` or `double-stranded`, `ss` or `single-stranded` |
| `--subst-in FILE` | In auto mode inherit a library type explicitly declared at merge from a v3 BSUBST trailer. An inferred type is ignored. |
| `--damage-deam-sample N` | First records for the fit, default 5,000,000, zero for all |
| `--damage-scan N` | Eligible reads in the sample for adapter QC, default 1,000,000, zero for all eligible |
| `--damage-clip-pass MODE` | `report` flags stubs by default, `refit` repeats the fit after excluding affected positions, `off` skips this check |
| `--mask-threshold F` | Excess fraction strictly between 0 and 1, default 0.05 |
| `--damage-dmax F[,F]` | Manual amplitude in [0,1] for both ends or separate 5′ and 3′ amplitudes |
| `--damage-dmax5 F`, `--damage-dmax3 F` | Override one amplitude. A lone 5′ value applies to both ends. A lone 3′ value leaves 5′ at zero. |
| `--damage-lambda F` | Positive manual decay per base for both ends, default 0.5 |
| `--damage-lambda5 F`, `--damage-lambda3 F` | Set the respective decay separately, each defaults to 0.5 |
| `--damage-bg F` | Manual background in [0,1], default 0.02 |

Manual amplitudes require `--damage collapse`. Set `--library-type ss` for single-stranded masking. With amplitudes $d_5,d_3$, decay constants $\lambda_5,\lambda_3$ and threshold $\theta$, the [manual mask](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/damage_profile.hpp#L99-L109) at distances $j=0,\ldots,31$ uses

$$
M_j=\mathbf{1}\lbrace\max(d_5e^{-\lambda_5j},d_3e^{-\lambda_3j})\gt\theta\rbrace.
$$

Only excess matters here. The automatic [empirical mask](Damage-Aware-Deduplication.md#from-terminal-frequencies-to-a-mask) uses observed bins and can have gaps.

### Damaged/undamaged split

Request either or both split files.

```bash
fqdup derep -i sorted.fq.gz -o dedup.fq.gz \
    --min-length 30 \
    --out-damaged ancient.fq.gz \
    --out-undamaged modern.fq.gz \
    --damage collapse
```

| Option | Meaning and default |
|---|---|
| `--out-damaged FILE` | Representatives at or above the effective threshold |
| `--out-undamaged FILE` | Representatives below it |
| `--split-threshold F` | Requested log-likelihood ratio threshold in nats, default 0 |

With split output, omitting `-o` sends the complete FASTQ to `/dev/null`. Requesting only the damaged file then discards representatives below threshold. Use `--damage report` to split without changing the grouping key. Classification alone cannot establish age.

#### Split score

For each representative, [libtaph](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/lsd_accumulator.cpp#L39-L80) scores distances $j=0,\ldots,\min(5,L)-1$ from each end. At 5′ and single-stranded 3′, set $y=1$ for T and $y=0$ for C. At double-stranded 3′ use A and G respectively. Skip other calls. Each end $e$ has a [channel background](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/damage_profile.hpp#L202-L216) $b_e$ and decay $\lambda_e$.

The [amplitude](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/lsd_accumulator.cpp#L11-L35) $d_{\rm anc}$ uses the damaged component if the mixture converged and its amplitude exceeds 0.01. Otherwise use $\max(d_5,d_3)$. When both 5′ CpG and non-CpG amplitudes exceed 0.01, divide each by their mean to get $s_{ej}$. Use the CpG scale before G and the non-CpG scale before any other base. Use one at 3′, without a next base or without usable amplitudes.

With $c(x)=\min(1-10^{-10},\max(10^{-10},x))$, the probabilities and log-likelihood ratio are

$$
p_{ej}=c\left(b_e+(1-b_e)d_{\rm anc}s_{ej}e^{-\lambda_e j}\right),\qquad q_e=c(b_e),
$$

$$
S=\sum_{e,j}\left[y_{ej}\ln\frac{p_{ej}}{q_e}+
(1-y_{ej})\ln\frac{1-p_{ej}}{1-q_e}\right].
$$

When $d_5\gt0.01$ and $d_{\rm anc}\gt0.01$, [adjust the requested threshold](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L2087-L2103) $\tau$ for estimated prevalence.

$$
\pi=\min(1-10^{-6},\max(10^{-6},d_5/d_{\rm anc})),\qquad
\tau_{\rm eff}=\tau-\ln\frac{\pi}{1-\pi}.
$$

Otherwise $\tau_{\rm eff}=\tau$. The [damaged file](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L1170-L1182) receives scores $S\ge\tau_{\rm eff}$. For example, $\pi=0.2$ and $\tau=0$ give $\ln4\approx1.39$ nats. The [split command](Split.md) has separate classification options.

### PCR error correction (default on)

| Option | Meaning and default |
|---|---|
| `--error-correct`, `--no-error-correct` | Correction is on by default. Turning it off also excludes FQCL output. |
| `--errcor-empirical` | Default recurrence and quality rule |
| `--errcor-legacy-veto` | Use the earlier frequency rule |
| `--errcor-snp-threshold F` | Upper cutoff for dispersion adjustment and legacy fraction, [0,1], default 0.20 |
| `--errcor-snp-min-count N` | Empirical recurrence veto count, default 1 with an effective floor of 2 |
| `--errcor-snp-cutoff N` | Apply the legacy multiplier below this parent count, default 10 |
| `--errcor-snp-factor F` | Legacy low-coverage multiplier, default 1.75 |
| `--errcor-bucket-cap N` | Limit postings in pair-key buckets, zero by default for the uncapped projection search |
| `--errcor-bucket-cap-lowcomplexity` | Apply a nonzero cap only to low-complexity buckets, off by default |
| `--errcor-bucket-cap-complexity-frac F` | Low complexity below this distinct 4-mer fraction, default 0.5 |
| `--protect-transversions` | Protect A↔T and C↔G from ordinary absorption, off by default |

For interior length $l$, the [complexity fraction](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L276-L291) is the number of distinct 4-mers divided by $l-3$. The [legacy veto](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1218-L1228) blocks a join if either signature count $a$ satisfies $a\ge1$ and $a\ge fP$. At the defaults $f=0.20\times1.75=0.35$ below ten parent copies and $f=0.20$ otherwise.

#### Several damage differences

With empirical correction and an active collapse profile, the [screen](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phase3_error_correct.inc#L1336-L1365) uses the upper median indexed length. Let $J$ contain interior sites whose [damage probability](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/damage_profile.hpp#L113-L125) $p_j$ exceeds the threshold. By default $|J|\ge3$ and $\sum_{j\in J}p_j\ge0.1$ are required to start [damage comparisons](PCR-Error-Correction.md).

| Option | Meaning and default |
|---|---|
| `--b3-disable` | Skip this stage, otherwise enabled when eligible |
| `--b3-min-n-elig N` | Minimum eligible interior positions, default 3 |
| `--b3-min-mass F` | Minimum summed probability, nonnegative, default 0.1 |
| `--b3-deam-threshold F` | Deamination probability cutoff, [0,1], default 0.01 |
| `--b3-max-hamming N` | Maximum differences, 3–8, default 5 |
| `--b3-count-ratio F` | Positive minimum parent to child count ratio, default 5 |

#### Gaps

Both gap options default to off. They require empirical scoring and exclude substitution history. For $n_I$ insertions and $n_D$ deletions in bases, the [gap contribution](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/errcor_empirical.hpp#L211-L230) is $-\alpha_I n_I-\alpha_D n_D+B\mathbf{1}\lbrace\text{gap in mask}\rbrace$ nats. The [three-nat offset](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/errcor_empirical.hpp#L127-L130) applies once per link, including a pure gap.

| Option | Meaning and default |
|---|---|
| `--errcor-adj-len` | Probe lengths differing by one base |
| `--errcor-rescue-indels` | Search for pure gaps up to edit distance two |
| `--rescue-min-hits N` | Shared syncmers, 1–65,535 when set. Automatic minimum 3 for sketch cap at least 16, otherwise 2. |
| `--rescue-topk N` | Positive maximum candidate parents per query, default 32 |
| `--rescue-bundle-hot N` | Skip bundles at or above this occupancy, minimum 2, default 50 |
| `--rescue-hash-hot N` | Skip posting lists at or above this length, minimum 1, default 4,096 |
| `--rescue-alpha-ins F` | Nonnegative insertion penalty per base, default 2 |
| `--rescue-alpha-del F` | Nonnegative deletion penalty per base, default 2 |
| `--rescue-mask-bonus F` | Bonus for a gap in a masked region, default 1 |

#### PCR annotations

| Option | Meaning and default |
|---|---|
| `--pcr-cycles N` | Nonnegative cycle count, zero for automatic estimation by default |
| `--pcr-efficiency F` | Amplification efficiency per cycle, [0,1], default 1 |
| `--pcr-error-rate F` | Positive substitutions per base per doubling, default 5.3e-7 |

With $c$ cycles, efficiency $\eta$ and error rate $\phi$, the [PCR model](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L1940-L1951) gives $D_{\rm eff}=c\log_2(1+\eta)$ effective doublings and rate $\phi D_{\rm eff}$ per base. If the rate is zero and indexed rows $R$ outnumber initial groups $G\gt0$, standard correction [estimates](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep.cpp#L270-L281) $D_{\rm eff}=\log_2(R/G)$. Each selected extension representative counts as one row. The ordinary substitution score does not use this rate.

## Output

### Reads

Output follows original record order. Use `.gz` for compressed FASTQ. Only representatives receive split scores. See `fqdup-derep.log` for the summary.

Regular outputs are staged beside their destinations. If a rename fails, the program attempts to roll back earlier replacements. This cannot guarantee crash recovery across filesystems.

### Cluster statistics (`-c FILE.tsv.gz`)

The compressed TSV follows the complete FASTQ, one row per family.

| Column | Meaning |
|---|---|
| `hash` | Group's 128-bit XXH3 hash as 32 hexadecimal characters |
| `seq_len` | Length of the original representative in bases |
| `count` | Total copies assigned to the family, including carried weights |

Use [view](View.md) with [cluster history](cluster-format.md) to examine substitution paths.

[Performance](Performance.md)
