# fqdup derep

We have four pairs from the same capture library. We merged `p1` and `p4` and obtained the same 84 bases twice. What do we keep? And if we find the same sequence in `p2` and `p3`, can we add another two copies to the family?

Let's start with the merged reads. We will keep a table with the counts so we can follow what happens to the four pairs.

```bash
fqdup derep -i merged.sorted.fq.gz -o representatives.fq.gz \
    --damage report --no-error-correct -c counts.tsv.gz
gzip -dc counts.tsv.gz | cut -f2,3
```

For the two identical records we expect

```text
seq_len count
84      2
```

We keep `p1`, the first record, with its own sequence and qualities. The count tells us how many records we grouped. Two independent fragments captured from the same region can also give us these 84 bases. We will [look for the two missing pairs](#inspect-pairs-missing-from-the-merged-file) before we decide what to do with them.

## Choose an input

Work with one physical library at a time. If we have several lanes from that library we can pool them before sorting. The first thing to check is what we saved when we merged the reads.

| What we have | How we prepare the files | What we can do |
|---|---|---|
| Merged reads alone | [Sort by read ID](Sort.md) | [Standard deduplication](#standard-deduplication) or [compare the family models](#other-family-models) |
| `merged.fq` and `evidence.bin` from the same merge | Leave the FASTQ exactly as written | Use `--evidence` to protect supported differences |
| Full ungapped inserts and both raw mates | Sort all three on the same IDs | Use `--mate1` and `--mate2` to reconstruct mate support |
| Merged reads and the complete raw pairs, including those absent from the merge | Sort all three on the same IDs | Use `--family-model oriented` and `--pair-links` to inspect missing pairs |

Use separate paths and keep the files unchanged while `derep` rereads them. Supply four-line FASTQ, plain or gzip, with a nonempty sequence and one quality byte per base. Use uppercase DNA and Phred+33. After length filtering the longest supported read is 65,535 bases.

### Protecting rare changes with the original reads

Suppose we want to know whether both mates carried a particular T. If we still have the raw files, we can save that information during [merging](Merge.md).

```bash
fqdup merge -1 R1.fq.gz -2 R2.fq.gz -o merged --derep-evidence
fqdup derep -i merged/merged.fq -o guarded.fq.gz --evidence merged/evidence.bin
```

Do not sort, trim or filter this `merged.fq`. The checksum covers the headers, sequences, qualities and support bytes in order. With merged read lengths $L_i$ in bases, the evidence file occupies $16+\sum_i L_i$ bytes. Each base has a quality-derived support score in whole bits and information about whether two mates agreed or only one covered it. Disagreements in the overlap get zero support. If [consensus across copies](Merge-algorithm.md#when-other-copies-can-change-a-base) introduced a third base absent from both mates, it also gets zero support. Keep the raw data.

If we already have full ungapped inserts but no evidence file, we can join them to the original mates.

```bash
fqdup derep -i merged.sorted.fq.gz -o guarded.fq.gz --damage off \
    --mate1 R1.sorted.fq.gz --mate2 R2.sorted.fq.gz
```

Here R1 starts at the left of the insert and R2 starts at the right on the opposite strand. We need the original 5′ ends. Trimming an end or introducing a gap can move the base we are checking. An A, C, G or T in the insert absent from both mates fails this join.

Use the first header token as the ID and ignore a terminal `/1` or `/2` for matching. Remove any prefix added to the merged ID alone, such as AdapterRemoval's `M_`, before sorting. IDs must be unique and strictly increasing in byte order. R1 and R2 must have the same IDs in lockstep. Extra raw pairs are fine if the merged IDs occur in order. We need neither a reference nor molecular tags.

Either input selects `guarded` by default. Choose one source of support. The [mate guard](Family-models.md#what-the-original-mates-can-establish) checks proposed joins in the oriented model, including singleton rescue. Agreement in the overlap can protect a difference. Outside the overlap we can sometimes use repeated sequences or several changes on one insert. A single change seen once by one mate cannot split a family.

There is a separate choice when two singletons differ at just one singly covered site. The guard can favor the better supported read using raw qualities there and corroborating or competing calls on other fragments from this library. Strong competing evidence preserves the original choice. The membership and the count stay the same.

If a PCR change arose before we sequenced the fragment, both mates can agree on it. Keeping such changes protects some rare alleles at the cost of retaining some copies. The [shotgun and capture tutorial](Shotgun-and-capture.md) follows both input routes.

### Other family models

With no mate information the default is `standard`. We can first leave every distinct sequence separate with `--damage report --no-error-correct` on plain input. By default a sequence and its reverse complement count together. Add `--no-revcomp` to keep their orientations separate.

When there are many copies of the same captured fragment it matters whether we allow two *repeated* sequences to join. Write $n_x$ for the number of copies of sequence $x$ and $H(x,y)=\sum_{i=0}^{L-1}\mathbf{1}\{x_i\ne y_i\}$ for the number of substitutions between two sequences of length $L$.

| Model | Which comparisons do we allow? | What do we risk losing? |
|---|---|---|
| `standard` | [Ordinary correction](#algorithm) compares a less abundant group with a more abundant one | An isolated low-quality difference |
| `auto` | At least 30 bases, a singleton against a repeated founder at one or two substitutions | A singleton that looks like a copying error |
| `capture` | The same search with extra checks on founder support and recurrent alternatives | A real variant with little supporting evidence |
| `oriented` | One-substitution links from 21 bases, including links between repeated groups, preserving strand | A variant confined to one fragment length |
| `guarded` | Oriented comparisons with original mate evidence | A singly covered private change with too little support |

The last four are experimental alternatives. Use them with correction on, plain input and `--damage report` or `--damage off`. Leave out extensions, prior counts, `--errcor-*`, `--b3-*`, `--pcr-*` and `--protect-transversions`. The [family models](Family-models.md) give the tests, search bounds and scores for each comparison.

For `auto` and `capture`, $n_x=1$, $n_y\ge2$, $L\ge30$ and $H(x,y)\in\{1,2\}$ are necessary for the singleton to join the founder. If we want two repeated sequences to stay separate, we can try

```bash
fqdup derep -i sorted.fq.gz -o capture.fq.gz \
    --family-model capture --capture-evidence support.tsv
```

The optional table reports local support for competing bases without changing the representatives. Read `anchor_row` as a one-based record number in the output FASTQ and `position` as a one-based offset. Reverse complement a minus-strand witness before checking its base. The quality and PCR scores compare explanations for the calls. Several copies can descend from one amplification error, so a supported pair alone cannot establish a genotype or two original molecules.

The report needs a connected set of one-substitution links and two surviving representative alleles. Two reads with $H=2$ can enter family resolution yet leave no row if the intervening sequence is missing. We cannot use the absence of a row as evidence against an allele.

If our inserts retain their original orientation and we are willing to join repeated sequences, we can run

```bash
fqdup derep -i sorted.fq.gz -o oriented.fq.gz --damage off --family-model oriented
```

With $L\ge21$, each link joins equal lengths at $H=1$. A chain of links can put two reads several substitutions apart in one component. The model looks for repeated 21-base contexts supporting both alleles at two other lengths, or repeated support here and at another length. From 30 bases an isolated singleton can join when the repeated neighbors within three substitutions point to one unprotected component. More than 4,096 visits across the four block lists abort this rescue.

In `oriented` the most abundant sequence wins and the first occurrence breaks a tie. Base qualities do not decide this choice. Both `oriented` and `guarded` keep reverse complements distinct. Links in the cluster file describe differences from the representative. We cannot infer the order in which PCR changes occurred from these links.

## Inspect pairs missing from the merged file

Let's go back to `p2` and `p3`. We need both complete raw files, including `p1` and `p4`. Here we ask for a report alongside the oriented families.

```bash
fqdup derep -i merged.sorted.fq.gz -o representatives.fq.gz \
    --family-model oriented --cluster-format families.fqcl \
    --mate1 R1.sorted.fq.gz --mate2 R2.sorted.fq.gz \
    --pair-links pairs.tsv
cat pairs.tsv
```

The example in `tests/pair_links.sh` has these two rows.

```text
raw_pair  id  action  candidate_group  segment_test         reason
2         p2  keep    0                compatible           pass
3         p3  keep    0                private_base_signal  pass
```

Both point to family 0. Only `p3` has a change at base 26 in R1. We can check this in the original file.

```bash
gzip -dc R1.sorted.fq.gz | awk 'NR % 4 == 1 {id=$1} NR % 4 == 2 {print id, substr($0,26,1)}'
```

We should find C in `p2` and G in `p3`. Does R2 confirm the G? To answer that we need the insert length.

### How candidates qualify

Use the ID rules for the raw join above. A mate suffix, when present, must match the file. The three files must be distinct with uppercase ACGTN, printable Phred+33 and lengths of 1–65,535 bases. A merged record excluded by length still accounts for its ID. It cannot supply a family match. If no merged row survives the length filters the command stops without replacing the outputs.

The report requires `oriented`, correction enabled and both raw files. Leave out `--evidence`. Here the mates supply only the report. The output FASTQ and families are the same as for the oriented run on merged reads alone. A missing pair cannot become a donor. The plain TSV includes every raw ID absent from the merged file, including pairs dropped or reduced to a single mate upstream.

Call R1 $X$, the reverse complement of R2 $Y$ and one merged donor $Z$. Reverse the R2 qualities too. Their lengths in bases are $n,r,L$. With zero-based offsets and an excluded right endpoint, at insert coordinate $i$ we compare $X_i$, $Y_{i+r-L}$ and $Z_i$ wherever defined.

```text
insert coordinate       0          24  29          55 60         84
donor                   [-----------------------------------------)
R1                      [---------------------------)
reverse complement R2                  [--------------------------)
coverage                [ R1 only     )[    both   )[    R2 only  )
```

Here $n=r=55$ and $L=84$. The overlap is $[29,55)$, or 26 bases. Base 26 has offset 25. **Only R1 covers it.**

We first need $n,r\ge24$ and $L\ge48$. For $a,b\in\{0,12\}$ we try up to four pairs of 12-base words, keeping the positions in the key.

$$
X[a,a+12)=Z[a,a+12),\qquad
Y[r-b-12,r-b)=Z[L-b-12,L-b).
$$

Both equalities must hold for the same key with no N in either word. We discard a key as soon as its 257th merged record arrives. A donor hit by several keys is scored once. Repetitive ends, short mates and errors in the seeds can hide relatives.

For calls with $Q\in\{0,\ldots,93\}$ we use symmetric independent errors. The probability of agreement given one underlying base includes the chance that both calls make the same error.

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

Let $M$ count **all** merged records before length filtering and $U$ all missing pairs. We leave the entire 24-base seed span out of each mate's own flank score. With $u=\min(r,L)$, the tests are

$$
T=\log_2\max(1,MU),\qquad L<n+r,
$$

$$
S_1=\sum_{i=24}^{\min(n,L)-1}s(X_i,Z_i)\ge T,\qquad
S_2=\sum_{i=L-u}^{L-25}s(Y_{i+r-L},Z_i)\ge T.
$$

Empty sums are zero. With $M=U=2$ we need two bits on each side. The two intervals are $[24,55)$ and $[29,60)$. A Q40 match against Q40 gives about 1.9997 bits and a mismatch gives about $-11.873$ bits. For `p3` the first score is $30(1.9997)-11.873\approx48.12$ bits and the second is about 61.99 bits. Both pass. This cutoff scales with the number of possible comparisons. Repeated fragments violate the independent uniform background, so the cutoff cannot tell us a false match rate.

All passing donors must agree on $L$. We now compare the mates directly, including any overlapping seed positions. For every integer placement $1\le l<n+r$ compute

$$
O(l)=\sum_{i=\max(0,l-r)}^{\min(n,l)-1}s(X_i,Y_{i+r-l}).
$$

We require $O(L)>0$ and $O(L)>O(l)$ for every other placement. This also covers inserts shorter than a mate. For `p3` the 26 matching overlap bases give about 51.99 bits at 84 bases. The change at offset 25 contributes nothing to this comparison. Finally all passing donors must belong to one family.

### What the segment test detects

For each insert position and each possible base $b\in\{\mathrm{A,C,G,T}\}$ write the observation vector for a call $x$ as

$$
P_x(b)=
\begin{cases}
1/4 & \text{call missing or N},\\
1-e(Q_x) & b=x,\\
e(Q_x)/3 & b\ne x.
\end{cases}
$$

Multiply the two mate vectors and normalize. Average the donor vectors over the set $J$ of qualifying merged records. Repeated records contribute individually. At $k=i+r-L$ we have

$$
q_i(b)=\frac{P_{X_i}(b)P_{Y_k}(b)}
{\sum_c P_{X_i}(c)P_{Y_k}(c)},\qquad
z_i(b)=\frac{1}{|J|}\sum_{j\in J}P_{Z_{j,i}}(b).
$$

The dot product gives the same-base weight. Spreading the remaining weight equally over three alternative bases gives the odds for a single substitution relative to agreement.

$$
d_i=\sum_b q_i(b)z_i(b),\qquad
R_i=\frac{\max(0,1-d_i)}{3d_i}.
$$

Within $0\le i<L$ we separate R1 alone ($k<0$), both mates ($k\ge0$ and $i<n$) and R2 alone ($i\ge n$). We flag `private_base_signal` if any nonempty region $A$ satisfies

$$
\frac{1}{|A|}\sum_{i\in A}R_i\ge1.
$$

At offset 25 in `p3`, Q40 G against Q40 C gives $d_i\approx0.00006666$ and $R_i\approx5000$. Across the 29 R1-only positions the mean is about 172.4. This explains how the pair can pass the placement tests and still get flagged. A uniform vector gives $d_i=1/4$ and $R_i=1$. Even a tie in an uninformative region can trigger the flag.

For our four pairs we keep the merged family count at **two**. We retain both raw pairs for inspection. We have no second read covering the G and even `compatible` cannot establish that `p2` came from the same molecule.

| TSV column | How we read it |
|---|---|
| `raw_pair`, `id` | One-based ordinal in the complete raw files and normalized ID |
| `action` | Always `keep` |
| `candidate_group` | Zero-based family number in this run's [FQCL](cluster-format.md), or `.` |
| `segment_test` | `private_base_signal`, `compatible` or `.` when no family qualifies |
| `reason` | In order, `unseeded` for no usable hit, `flank` for no donor passing overlap geometry and flank scores, `length` for conflicting lengths, `overlap` for nonpositive, tied or inferior placement, `ambiguous` for multiple families, otherwise `pass` |

Allow two extra passes over the merged file. The first join records one bit per raw pair and up to four 64-bit keys per missing pair. Only requested keys shared with eligible merged reads acquire donor lists. If any pairs are missing we reread both mate files to score one pair at a time. Peak memory depends on keys and matching donors. Trying all overlapping placements costs more for long mates.

## Standard deduplication

For a sorted FASTQ we can run any one of these commands.

```bash
fqdup derep -i sorted.fq.gz -o plain.fq.gz
fqdup derep -i sorted.fq.gz -o auto.fq.gz --extend
fqdup derep -i sorted.fq.gz -o supplied.fq.gz --extended extended.sorted.fq.gz
```

### Extension handling

The first command groups the sequences as supplied. The second builds the [extension graph](Extend.md) with its defaults, passing along the library type and requested threads. The graph has its own damage fit. For example, `--damage off` on `derep` does not turn off that fit. To change graph settings, run `fqdup extend` separately and use the third command.

Supply separate regular files. `--extended` needs the same number of records and the same first header tokens in the same order, including any mate suffix. R2 belongs in a paired workflow. Keep the files unchanged through both scans.

For extended sequence $e_i$ and original sequence $x_i$ at row $i$, we group by the length and canonical hash of $e_i$. With `--no-revcomp` we use just the forward hash. For each group $G$ we take

$$
i_G=\min\{i\in G:|x_i|=\max_{j\in G}|x_j|\},\qquad w_G=|G|.
$$

In other words, the longest **original** wins, with ties going to the first row. The next pass sees $x_{i_G}$ with weight $w_G$. If two originals of 29 and 30 bases give the same extension, we carry two copies of the 30-base representative into grouping. With `--max-length 29` we would lose the whole group. Length filtering happens after this choice.

The private temporary directory under `TMPDIR` or the system default holds original representatives and, for `--extend`, uncompressed extensions. Only the original records can appear in the final FASTQ.

### Reuse existing counts

If we already saved the representatives and [cluster history](cluster-format.md), we can carry their counts into another plain run.

```bash
fqdup derep -i sorted.fq.gz -o first.fq.gz --cluster-format first.fqcl
fqdup derep -i first.fq.gz -o second.fq.gz --prior-fqcl first.fqcl -c counts.tsv.gz
```

Keep the FASTQ and FQCL together. Every representative, including one later excluded by length, must match exactly once. The versioned fingerprint covers the whole header, sequence and quality. Reordering preserves the association but can change the winner of a tie. Regenerate older histories without fingerprints from the originals.

We recover the weights. A new genealogy describes the current run only. The prior has no strand histogram, so each weight inherits the orientation of its representative.

## Algorithm

### Which reads enter the index?

By default `--damage report` collects a sample during indexing. We use the first five million records in their original orientation, including records filtered out by length. Reads below 30 bases occupy a slot but do not enter the fit. The adapter scan uses the first million eligible reads in the sample. With extension these records are already the selected originals. The fit supplies QC, cluster metadata and any requested [split](#damagedundamaged-split).

With `--damage off` we skip estimation. With `--damage collapse` we fit before grouping because the [empirical mask](Damage-Aware-Deduplication.md#from-terminal-frequencies-to-a-mask) changes the key. An explicit adapter refit also needs a separate scan. Manual amplitudes replace the model after QC.

For a nonempty read of length $L$, require $L\ge L_{\min}$ and either $L_{\max}=0$ or $L\le L_{\max}$. The defaults are 16 and 0 bases respectively. Write $B(x)$ for the sequence used for comparison. Usually $B(x)=x$. With an active collapse mask, at marked distances we give C and T the same token at 5′ and G and A the same token at 3′ for double-stranded libraries. In single-stranded mode both classes are used at either end. The two classes remain distinct.

Let $h$ be XXH3 with a 128-bit result. We mask each orientation separately. The default key and group count are

$$
K(x)=\bigl(L,\min\{h(B(x)),h(B(\operatorname{rc}(x)))\}\bigr),
\qquad n_g=\sum_{i:K(x_i)=g}w_i.
$$

With `--no-revcomp` we use only $h(B(x))$. A plain record has $w_i=1$ unless we replay counts. The hash is a way of indexing sequences. Even if there were no hash collisions we could not distinguish independent molecules with identical inserts.

### Which original do we keep?

Usually we keep the first record. When the collapse profile is active, write $M_j=1$ for a marked distance and zero otherwise. On the input strand we compute

$$
D(x)=\min\left(255,\sum_{j=0}^{\min(32,L)-1}
M_j\left(\mathbf{1}\{x_j=\mathrm{T}\}+\mathbf{1}\{x_{L-1-j}=\mathrm{A}\}\right)\right).
$$

A later record replaces the output representative only for a strictly higher score. The code counts terminal T and A even in single-stranded mode. It keeps the first indexed sequence and qualities for correction. For example, if only distance zero is marked, two otherwise identical double-stranded reads beginning with C and T can share a key. With identical last bases we emit the one starting with T. Re-estimating damage on these representatives alone can bias the estimate upwards.

### When do we join different sequences?

The [PCR correction equations](PCR-Error-Correction.md) describe the candidate search, empirical score, recurrence vetoes and separate damage and gap paths. Here is how to follow a proposed ordinary substitution in the standard model.

1. Take the contiguous marked runs of lengths $m_5,m_3$ from the two ends without overlap. We need an interior of $L-m_5-m_3\ge20$ bases, equal lengths and A, C, G or T throughout. A representative containing N stays out. A 19-base read can therefore have exact copies yet never enter this comparison.
2. The uncapped index groups interiors by their A/T and C/G pattern. Verification compares the actual bases. We require one or two differences, all A↔T or C↔G. The other four pairs C↔T, G↔A, G↔T and C↔A are protected. `--protect-transversions` protects the remaining two. A positive bucket cap switches to pairs of blocks and can exclude eligible parents.
3. For original parent count $P$ and child count $C$, require $P>C$. Two differences also require $C\le2$. The [empirical score](PCR-Error-Correction.md#decision-score) must be positive. The abundance of each endpoint enters once even when two qualities enter the score.
4. Any child mismatch at Q25 or above blocks an ordinary empirical join. So does a signature count of at least $\max(2,\text{snp-min-count})$ for the same alternate at the same position among the parent's candidate children. The child's own copies count. A two-copy child can enter the search and still fail this [recurrence check](PCR-Error-Correction.md#singleton-high-quality-clamp). At the defaults only singletons can pass.

We consider parents in descending tiers of original abundance. Within the first tier with passing candidates, let $J$ contain the differing positions and $Q_i$ the child's Phred scores. To compare parents we use the likelihood relative to a perfect match.

$$
p_i=\min\left(0.75,10^{-\min(60,\max(1,Q_i))/10}\right),\qquad
\mathcal L=\prod_{i\in J}\frac{p_i}{3(1-p_i)}.
$$

The model assumes independent calls with equally likely alternatives. A random call contributes a factor of one. Two Q5 differences give about 0.024 and one Q24 difference gives about 0.0013. If both parents passed at the same count we choose the one with two Q5 differences. If the highest likelihood ties we keep the child separate for this pass, even if a lower tier would pass. An accepted child adds its copies to the parent and we keep the parent's original representative.

Use `--no-error-correct` to stop at sequence grouping. A low-quality private variant can look like a PCR error, and the ranking above cannot assign a probability of shared ancestry.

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

The memory check uses Linux resident memory $R$, its high-water mark $W$ in bytes and the number $N$ of indexed groups. It estimates $1.25\max(W,R+bN)/2^{30}$ GiB before correction. The allowance $b$ in bytes per group is 32 for standard, 40 with empirical indel rescue, 96 for auto or oriented, 104 for guarded, 128 for capture and 256 for capture with `--capture-evidence`. An estimate above a positive ceiling stops the run. Peak use can still exceed the estimate. See [memory planning](Performance.md#memory).

### Damage variant collapsing (default `report` — fit + QC, no clustering use)

Before choosing `collapse` we can inspect the library with [`fqdup profile -i sorted.fq.gz`](Damage.md).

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

Manual amplitudes require `--damage collapse`. Specify `--library-type ss` for single-stranded masking. With amplitudes $d_5,d_3$, decay constants $\lambda_5,\lambda_3$ and threshold $\theta$, the manual mask at distances $j=0,\ldots,31$ uses

$$
M_j=\mathbf{1}\{\max(d_5e^{-\lambda_5j},d_3e^{-\lambda_3j})>\theta\}.
$$

The background drops out because we are testing excess. The automatic [empirical mask](Damage-Aware-Deduplication.md) uses observed bins and can have gaps.

### Damaged/undamaged split

To separate the surviving representatives by their terminal calls we can request one or both files.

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

With either split output, omitting `-o` sends the complete FASTQ to `/dev/null`. If we ask only for the damaged file, representatives below the threshold then appear in no FASTQ. We can use `--damage report` to split without changing the grouping key. The filenames describe a classification and give no independent evidence of age.

#### Split score

For each representative the libtaph sample score examines distances $j=0,\ldots,\min(5,L)-1$ from each end. At 5′ and single-stranded 3′ let $y=1$ for T and $y=0$ for C. At double-stranded 3′ use A and G respectively. Skip other calls. Write $b_e$ for the channel background at end $e$ and $\lambda_e$ for its decay per base.

Use the damaged-component amplitude $d_{\rm anc}$ if the mixture converged and that amplitude exceeds 0.01. Otherwise use $\max(d_5,d_3)$. At 5′, if both CpG and non-CpG amplitudes exceed 0.01, divide each by their arithmetic mean to get its scale $s_{ej}$. Use the CpG scale when the next base is G and the non-CpG scale otherwise. With no next base, no usable pair of amplitudes or at 3′ use one.

Let $c(x)=\min(1-10^{-10},\max(10^{-10},x))$. For each scored call the two probabilities and the total log-likelihood ratio are

$$
p_{ej}=c\left(b_e+(1-b_e)d_{\rm anc}s_{ej}e^{-\lambda_e j}\right),\qquad q_e=c(b_e),
$$

$$
S=\sum_{e,j}\left[y_{ej}\ln\frac{p_{ej}}{q_e}+
(1-y_{ej})\ln\frac{1-p_{ej}}{1-q_e}\right].
$$

For requested threshold $\tau$, when both $d_5>0.01$ and $d_{\rm anc}>0.01$ we adjust for estimated prevalence.

$$
\pi=\min(1-10^{-6},\max(10^{-6},d_5/d_{\rm anc})),\qquad
\tau_{\rm eff}=\tau-\ln\frac{\pi}{1-\pi}.
$$

Otherwise $\tau_{\rm eff}=\tau$. We write to the damaged file when $S\ge\tau_{\rm eff}$. With $\pi=0.2$ and $\tau=0$ the effective threshold rises to $\ln4\approx1.39$ nats. The separate [split command](Split.md) has its own classification choices.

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

For an interior of length $l$ the complexity fraction is the number of distinct 4-mers divided by $l-3$. In the legacy rule a signature of count $a$ vetoes a join when $a\ge1$ and $a\ge fP$ for the parent count used in the veto. At the defaults $f=0.20\times1.75=0.35$ below ten copies and $f=0.20$ otherwise. Either signature suffices for two changes.

#### Several damage differences

This stage needs an enabled collapse profile and empirical correction. At the upper median indexed sequence length we take the interior positions $J$ with modelled damage probability $p_j$ strictly above the threshold. We require both $|J|\ge3$ and $\sum_{j\in J}p_j\ge0.1$ at the defaults. Passing this screen only starts the [damage comparisons](PCR-Error-Correction.md).

| Option | Meaning and default |
|---|---|
| `--b3-disable` | Skip this stage, otherwise enabled when eligible |
| `--b3-min-n-elig N` | Minimum eligible interior positions, default 3 |
| `--b3-min-mass F` | Minimum summed probability, nonnegative, default 0.1 |
| `--b3-deam-threshold F` | Deamination probability cutoff, [0,1], default 0.01 |
| `--b3-max-hamming N` | Maximum differences, 3–8, default 5 |
| `--b3-count-ratio F` | Positive minimum parent to child count ratio, default 5 |

#### Gaps

Both options for comparing different lengths are off by default. They use empirical scoring and cannot be recorded in the substitution genealogy. For $n_I$ inserted and $n_D$ deleted bases the gap contribution in nats is $-\alpha_I n_I-\alpha_D n_D+B\mathbf{1}\{\text{gap in mask}\}$. The three-nat score offset applies once per link, including a pure gap.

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

With $c$ cycles, efficiency $\eta$ and error rate $\phi$ we report $D_{\rm eff}=c\log_2(1+\eta)$ effective doublings and rate $\phi D_{\rm eff}$ per base. If the rate is zero and indexed rows $R$ outnumber initial groups $G>0$, standard correction can estimate $D_{\rm eff}=\log_2(R/G)$. This uses rows, including one per selected extension representative. These annotations do not determine the ordinary substitution score.

## Output

### Reads

We reread the input and write one original FASTQ record per surviving family in original record order. Use `.gz` for compressed FASTQ. Only representatives receive split scores. See `fqdup-derep.log` for the run summary.

Regular outputs are staged beside their destinations. If a rename fails, the program attempts to roll back earlier replacements. This cannot guarantee crash recovery across filesystems.

### Cluster statistics (`-c FILE.tsv.gz`)

The compressed TSV follows the representatives in the complete output. It has one row per family.

| Column | Meaning |
|---|---|
| `hash` | Group's 128-bit XXH3 hash as 32 hexadecimal characters |
| `seq_len` | Length of the original representative in bases |
| `count` | Total copies assigned to the family, including carried weights |

Use [view](View.md) with the [cluster history](cluster-format.md) to examine substitution paths. For our four pairs the TSV count remains two even though both missing pairs pointed to that family.

[Performance](Performance.md) · [PCR error correction](PCR-Error-Correction.md) · [Family models](Family-models.md)
