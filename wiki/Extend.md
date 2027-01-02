# fqdup extend

After orienting our reads in the same direction we have two ending in `AAGCCGATCGACGTCCA`. In another two reads we can see one more base, a C. Did we clip one base too many in the first two reads? Let's see what happens if we use the sequence on either side of a read to group copies.

Here we have the forward and reverse reads from the 17-base example in `tests/extend_decisions.sh`. We will keep the qualities high and add at most one base at each end.

```bash
cat > short.fq <<'EOF'
@forward
AAGCCGATCGACGTCCA
+
IIIIIIIIIIIIIIIII
@reverse
TGGACGTCGATCGGCTT
+
IIIIIIIIIIIIIIIII
@support
AAGCCGATCGACGTCCAC
+
IIIIIIIIIIIIIIIIII
@support_rc
GTGGACGTCGATCGGCTT
+
IIIIIIIIIIIIIIIIII
EOF

fqdup extend -i short.fq -o extended.fq -k 17 --no-damage --max-extend 1
paste short.fq extended.fq
```

Read the sequence of the second record from right to left, complementing each base. The G that we add to its left is the same observation as the C on the right of the forward sequence. We should see the following two changes.

```text
                  original             extended
forward           AAGCCGATCGACGTCCA    AAGCCGATCGACGTCCAC
reverse           TGGACGTCGATCGGCTT    GTGGACGTCGATCGGCTT
```

Now we can check what we would have kept with and without extension. We turn off PCR correction to isolate the effect of grouping.

```bash
fqdup derep -i short.fq -o plain.fq --damage off --no-error-correct -c plain.tsv.gz
fqdup derep -i short.fq -o grouped.fq --damage off --no-error-correct \
    --extended extended.fq -c grouped.tsv.gz
gzip -dc plain.tsv.gz
gzip -dc grouped.tsv.gz
cat grouped.fq
```

With reverse complements pooled, the two lengths give us two groups of two. After extension we expect one group of four. Of the two 18-base originals, `@support` comes first. We keep that read with its original C and quality. We still cannot tell whether the short inserts really ended there. If the fragment ends are what we want to measure, we can keep the plain groups and check how much our result depends on that last base.

For a library of merged reads we would usually let `extend` estimate the damage profile.

```bash
fqdup extend -i sorted.fq.gz -o extended.sorted.fq.gz
fqdup derep -i sorted.fq.gz --extended extended.sorted.fq.gz -o dedup.fq.gz
```

Keep the original file and the extension file in exactly the same order. For one run with the graph defaults we can use `fqdup derep -i sorted.fq.gz -o dedup.fq.gz --extend`. To use the original mate support when deciding which changes to keep, follow the [paired example](Shotgun-and-capture.md#deduplicate-with-mate-support).

## Algorithm

### Choose interior words

We build the graph from the reads in this file. We use zero-based positions and exclude the right endpoint of an interval. For a read of length $L$ bases, let $a_5,a_3$ be the requested exclusion lengths. We take the 5′ end first so the two intervals cannot overlap.

$$
m_5=\min(a_5,L),\qquad m_3=\min(a_3,L-m_5),\qquad I=[m_5,L-m_3).
$$

How do we get $a_5$ and $a_3$?

* With `--no-damage` both are zero. This takes precedence over manual lengths.
* With `--mask-5` and `--mask-3` we use the two lengths only to build the graph. We skip the fit. There is no allowance for a damaged base when walking back over the read and no replacement of terminal bases in the output.
* Otherwise we fit the [terminal profile](Damage-Aware-Deduplication.md#from-terminal-frequencies-to-a-mask) on the first 1,000,000 records by default. Reads shorter than 30 bases use a sample slot but do not contribute to the fit.

For the empirical mask let $j$ be the distance in bases from the end, starting at zero. At each available position below 32, the 5′ channel uses T among T and C. At 3′ we use A among A and G for double-stranded libraries, T among T and C for single-stranded libraries and no 3′ channel for a neutral fit. For channel $c$, let $n_{cj}$ count the opportunities, $f_{cj}$ the observed fraction and $b_c$ its baseline. The single-stranded 3′ baseline is the background T frequency divided by the sum of the background T and C frequencies, with a positive denominator. The other two channels use their fitted baselines.

$$
M_j=\mathbf{1}\{\text{some channel }c\text{ has } n_{cj}\ge100,\quad
0\le f_{cj},b_c\le1,\quad f_{cj}-b_c>\theta\}.
$$

Missing or invalid bins give no support. The default $\theta$ is 0.05. We use the contiguous run from the terminus in this shared mask.

$$
a=\min\bigl(\{j:0\le j<32,\ M_j=0\}\cup\{32\}\bigr).
$$

For each end we use $a$ only if the profile is enabled and that end has a finite positive amplitude. A neutral 3′ channel always gets zero. If positions 0 and 2 pass and position 1 fails, we exclude just the first base at an active end. The isolated mark at position 2 has no effect on extension.

### Build the graph

An anchor is a word of $k$ bases. Adjacent words share $k-1$ bases. Before checking the calls we have at most

$$
N_k=\max(0,L-m_5-m_3-k+1),\qquad
N_{k+1}=\max(0,L-m_5-m_3-k)
$$

word starts and adjacent pairs respectively. A 30-base read gives 14 words at $k=17$. Excluding two bases at the left and three at the right leaves nine words and eight adjacent pairs. A read of exactly 17 bases can supply a word but no next base.

For a word $w$ starting at $p$ we require $[p,p+k)\subseteq I$. All bases must be A, C, G or T, in either case, with Phred+33 scores $Q_i=\operatorname{ASCII}(q_i)-33\ge Q_{\min}$, by default 20. We also require

$$
\left|\{w_iw_{i+1}:0\le i<k-1\}\right|\ge3.
$$

For example, `ATATA` contains only AT and TA. We skip it even if all the calls have Q40. Each neighboring base, at $p-1$ or $p+k$, must itself be inside $I$, have a valid base and pass the quality cutoff to supply an edge.

We encode A, C, G and T as 0, 1, 2 and 3. For codes $x_i$, the complement is $3-x_i$. The two orientations of a word share a key.

$$
F(w)=\sum_{i=0}^{k-1}x_i4^{k-1-i},\qquad
R(w)=\sum_{i=0}^{k-1}(3-x_i)4^i,\qquad K(w)=\min(F(w),R(w)).
$$

An odd word cannot equal its reverse complement because the middle base would have to complement itself. At $k=31$ we need 62 bits. The packed observation reserves seven of its 64 bits for flags and flanking bases. The table keeps the low 57 key bits and uses the high bits in choosing one of 4,096 shards. In particular two 31-mers with identical low bits can retain different successors.

A right neighbor contributes its base in the observed direction. A left neighbor contributes its complement in the opposite direction. This is how `@support` and `@support_rc` together reach the default minimum of two observations. For an oriented word $u$ and base $b$, let $N(u,b)$ count these observations, including repeated copies. The stored count and the set of supported bases are

$$
C(u,b)=\min(255,N(u,b)),\qquad
B(u)=\{b:C(u,b)\ge t\},\qquad t=\text{minimum count}.
$$

### Walk only unambiguous edges

We try the rightmost word first for the right end, moving one position to the left on each retry. For the left end we start with the reverse complement of the leftmost word and move to the right. We try every encodable word, including words over fitted positions. We do not apply the quality cutoff again to the query. A word with an N cannot be an anchor.

At start $p$, the number $s$ of already sequenced bases between the anchor and the end is

$$
s_{\rm right}=L-p-k,\qquad s_{\rm left}=p.
$$

For each step from $u$ we look up its oriented counts. Normally we need one supported base $b$. We drop the first base, append $b$ and check the new word $v$ from the other direction.

$$
F(v)=(4F(u)+x_b)\bmod 4^k,\qquad
R(v)=\lfloor R(u)/4\rfloor+(3-x_b)4^{k-1}.
$$

$$
\deg^+(u)=|B(u)|=1,\qquad
\deg^-(v)=|B(\operatorname{rc}(v))|=1.
$$

A missing word, no supported edge or several supported edges stop an ordinary step. At $k=5$, suppose `AACGT` continues only to `ACGTA`. If `TACGT` also leads to `ACGTA` with sufficient support, the second check sees two predecessors and we stop before adding A.

Number the steps $h=0,1,\ldots$ and use the fitted exclusion length $m$ for the end we are walking towards. For $h<s-m$ we must reproduce the observed base. On the right this is the base at $p+k+h$. On the left it is the complement of the base at $p-1-h$. An unknown base fails this check. For $s-m\le h<s$ the path can cross a fitted terminal position without agreeing with the call. Only steps $h\ge s$ add sequence.

Take `AACGTG` and two copies of `AACGTAC` as in the junction example in `tests/extend_decisions.sh`. From `AACGT` the graph predicts A and then C. We still have one observed base to cross, a G. With no fitted mask the A fails and we cannot append C to make `AACGTGC`.

For a requested maximum $E$ bases per side and $w$ successful steps, the walk budget and the number of new bases are

$$
H=\min(s+E,E+511),\qquad 0\le w\le H,\qquad \ell=\max(0,w-s).
$$

The scratch buffer has $E+512$ slots and reserves one. Check `walk_budget_truncated` in `fqdup-extend.log` for attempts with $s>511$. We take the first anchor that gives $\ell>0$ on each side. We discard the retraced part and reverse complement the new left flank back into read orientation.

### When can we cross a fork?

There is one exception to the two degree checks. We must be retracing a fitted position, $0\le h<s$ and $s-h\le m$, with exactly two supported bases. They must be the expected pair in the direction of the walk.

| End of the original read | Intact and damaged calls in the read | Intact and damaged calls in the walk |
|---|---|---|
| 5′, either preparation | C and T | G and A |
| 3′, double-stranded | G and A | G and A |
| 3′, single-stranded | C and T | C and T |

Let $U,D$ be the stored counts for the intact and damaged choices. With end amplitude $A$, decay $\lambda$ per base and channel background $b$, we calculate

$$
j=s-1-h,\qquad p_j=A\exp(-\lambda j)+b,\qquad
\frac{D}{U+D}\le\min(0.25,p_j+0.05).
$$

Both counts must reach $t$ and $p_j$ must be finite. When the inequality holds we follow the intact base and skip the predecessor check for this step. Otherwise the fork stops us. This rule never resolves a fork beyond the read.

With 18 C and 2 T observations on a single-stranded 3′ walk, $2/20=0.10$. At $p_j=0.08$ the cutoff is 0.13 and we follow C. The five percentage points are a tolerance. The cap requires $U\ge3D$, so a saturated $D=255$ always fails. Saturation of $U$ alone can inflate the observed fraction and stop a walk. These counts give us a rule for choosing a path, with no estimate of the probability that a particular molecule followed it.

## Output format

The output has one four-line record per input record in the same order, with the original header and qualities. Its length is $L+\ell_5+\ell_3$. Added bases receive `#` (Phred 2). A `.gz` suffix selects compression.

**Keep this file for grouping only.** Even if both new flanks have length zero, fitted positions in the original sequence can contain byte `0x01` for C or T at 5′ and single-stranded 3′ ends, or `0x02` for G or A at double-stranded 3′ ends. The writer leaves other bases and inferred flanks alone. Supply the original reads to `-i` and this file to `--extended`. See [how derep chooses the representative](Derep.md#extension-handling) and compare [family counts](cluster-format.md) before interpreting a decrease in distinct sequences.

## CLI reference

```text
fqdup extend -i INPUT -o OUTPUT [options]
```

Use separate file paths. The graph and extension passes reread the input. Standard input cannot be rewound.

| Option | Meaning and default |
|---|---|
| `-i`, `--input FILE` | Required merged FASTQ, plain or gzip |
| `-o`, `--output FILE` | Required grouping file, plain or gzip |
| `-k INT` | Odd word length in bases from 5 to 31, default 17 |
| `--min-count INT` | Minimum observations per edge, 1–255, default 2 |
| `--max-extend INT` | New bases per side, 1–255, default 100 |
| `--min-qual INT` | Minimum Phred score when building the graph, 0–93, default 20 |
| `--threads INT` | Positive worker count, default 1 |
| `--bbhash` | Request BBHash minimal perfect hashing with a 32-bit fingerprint if compiled in. Default lookup uses binary search. |
| `--library-type TYPE` | `auto` by default, `ds` or `double-stranded`, `ss` or `single-stranded` |
| `--no-damage` | Skip fitting and all exclusion, off by default |
| `--mask-5 INT`, `--mask-3 INT` | Manual graph exclusions in bases, 0–32 each. Give both or neither. |
| `--mask-threshold FLOAT` | Excess fraction strictly between 0 and 1, default 0.05 |
| `--damage-sample INT` | First records for the fit, default 1,000,000, zero for all |
| `--no-damage-qc` | Disable adapter and hexamer QC and the clip pass, leaving estimation on |
| `--damage-qc-scan-reads INT` | Eligible reads to scan for adapter stubs, default 1,000,000, zero for all eligible in the sample |
| `--damage-clip-pass MODE` | `report` flags suspected stubs by default, `refit` excludes the affected positions and repeats the fit, `off` skips the check |
| `-h`, `--help` | Show command help |

[Memory planning](Performance.md#memory) · [Deduplication](Derep.md)
