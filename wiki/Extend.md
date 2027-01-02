# fqdup extend

Use overlapping reads from a merged shotgun library to group copies that may have lost a few terminal bases. Keep the original and extended files in the same order.

```bash
fqdup extend -i sorted.fq.gz -o extended.sorted.fq.gz
fqdup derep -i sorted.fq.gz --extended extended.sorted.fq.gz -o dedup.fq.gz
```

For one run with defaults, use `fqdup derep -i sorted.fq.gz -o dedup.fq.gz --extend`. For decisions based on the original mates, see the [paired example](Shotgun-and-capture.md#deduplicate-with-mate-support).

**Worked example.** In this [17-base test case](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/tests/extend_decisions.sh#L49-L76), two longer reads support the same extra base on opposite strands.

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

The forward read gains a C on the right and its reverse complement gains a G on the left.

```text
                  original             extended
forward           AAGCCGATCGACGTCCA    AAGCCGATCGACGTCCAC
reverse           TGGACGTCGATCGGCTT    GTGGACGTCGATCGGCTT
```

Compare groups with PCR correction disabled.

```bash
fqdup derep -i short.fq -o plain.fq --damage off --no-error-correct -c plain.tsv.gz
fqdup derep -i short.fq -o grouped.fq --damage off --no-error-correct \
    --extended extended.fq -c grouped.tsv.gz
gzip -dc plain.tsv.gz
gzip -dc grouped.tsv.gz
cat grouped.fq
```

Pooling reverse complements gives two groups of two before extension and one group of four afterwards. The [longest original](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extension_groups.cpp#L87-L112) wins, with ties going to the first occurrence. Here `@support` keeps its original C and quality. If fragment endpoints matter, compare both results. A supported continuation alone cannot establish the true end.

## Algorithm

### Choose interior words

For length $L$ and requested exclusions $a_5,a_3$, the [graph](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L866-L875) uses a zero-based, half-open interval.

$$
m_5=\min(a_5,L),\qquad m_3=\min(a_3,L-m_5),\qquad I=[m_5,L-m_3).
$$

[Mask selection](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L755-L785) follows this order.

* `--no-damage` sets both exclusions to zero.
* Paired `--mask-5` and `--mask-3` skip fitting. They exclude bases only from graph construction.
* Otherwise the [terminal profile](Damage-Aware-Deduplication.md#from-terminal-frequencies-to-a-mask) uses the first million records by default. Reads shorter than 30 bases [occupy a sample slot](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/damage_profile_estimate.cpp#L51-L82) but contribute no observations to the fit.

At distance $j$ from either end, starting at zero, the [empirical mask](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/empirical_damage_mask.hpp#L13-L43) tests each available channel $c$ over at most [32 positions](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/damage_profile.hpp#L99-L100). The 5′ fraction is T among T and C. At 3′ use A among A and G for double-stranded libraries, T among T and C for single-stranded libraries and no channel for a neutral fit.

Let $n_{cj}$ count opportunities and $f_{cj}$ be the observed fraction. Baseline $b_c$ comes from the fit except at single-stranded 3′ ends, where it is $T_{\rm bg}/(T_{\rm bg}+C_{\rm bg})$ for a positive denominator. Missing or invalid bins give no support. The default $\theta$ is 0.05.

$$
M_j=\mathbf{1}\lbrace\text{some channel }c\text{ has } n_{cj}\ge100,\quad
0\le f_{cj},b_c\le1,\quad f_{cj}-b_c\gt\theta\rbrace.
$$

Each [active end](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L580-L591) uses the initial run of this shared mask.

$$
a=\min\bigl(\lbrace j:0\le j\lt32,\ M_j=0\rbrace\cup\lbrace32\rbrace\bigr).
$$

An end requires an enabled fit and finite positive amplitude. A neutral 3′ end always gets zero. For example, marks at 0 and 2 alone exclude just one base.

### Build the graph

**Upper bounds.** Before filtering, the interior supplies at most $N_k$ words and $N_{k+1}$ adjacent pairs.

$$
N_k=\max(0,L-m_5-m_3-k+1),\qquad
N_{k+1}=\max(0,L-m_5-m_3-k)
$$

At $k=17$, a 30-base read gives 14 words. Excluding two bases on the left and three on the right leaves nine words and eight pairs.

For a word $w$ starting at $p$, the [graph builder](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L873-L934) requires $[p,p+k)\subseteq I$, A/C/G/T in either case and $Q_i=\mathrm{ASCII}(q_i)-33\ge Q_{\min}$ (default 20). A flanking base at $p-1$ or $p+k$ must also pass these checks to contribute an edge. Each word needs [at least three distinct dinucleotides](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L127-L135).

$$
\left|\lbrace w_iw_{i+1}:0\le i\lt k-1\rbrace\right|\ge3.
$$

For example, `ATATA` has only AT and TA. The [encoding](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L79-L125) assigns A, C, G and T codes $x_i=0,1,2,3$. Both strands share the [canonical key](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L935-L948).

$$
F(w)=\sum_{i=0}^{k-1}x_i4^{k-1-i},\qquad
R(w)=\sum_{i=0}^{k-1}(3-x_i)4^i,\qquad K(w)=\min(F(w),R(w)).
$$

Odd $k$ rules out self-complementary words. A 31-mer uses 62 bits. Each [packed observation](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L239-L260) reserves seven bits for flags and flanks, keeps 57 key bits and uses the high bits to choose among 4,096 shards.

A right neighbour contributes its base in the observed direction. A left neighbour contributes its complement in the opposite direction. For oriented word $u$ and base $b$, let $N(u,b)$ count observations including copies. [Stored counts](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L392-L405) saturate at 255. [Support](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L620-L631) requires $t$ observations, two by default.

$$
C(u,b)=\min(255,N(u,b)),\qquad
B(u)=\lbrace b:C(u,b)\ge t\rbrace,\qquad t=\text{minimum count}.
$$

### Walk only unambiguous edges

Try [anchors](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L1129-L1208) from each end inward, one base at a time. The left walk uses reverse complements. Query words may overlap fitted positions and need only be encodable. An N disqualifies a word. At start $p$, the number of observed bases to retrace is

$$
s_{\rm right}=L-p-k,\qquad s_{\rm left}=p.
$$

An ordinary [step](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L658-L690) drops the first base of $u$, appends $b$ and checks the new word $v$ from the opposite direction.

$$
F(v)=(4F(u)+x_b)\bmod 4^k,\qquad
R(v)=\lfloor R(u)/4\rfloor+(3-x_b)4^{k-1}.
$$

$$
\deg^+(u)=|B(u)|=1,\qquad
\deg^-(v)=|B(\mathrm{rc}(v))|=1.
$$

Missing words or ambiguous edges stop the walk. For example, even if `AACGT` leads only to `ACGTA`, a second supported predecessor `TACGT` blocks the step.

At step $h=0,1,\ldots$, let $m$ be the [fitted exclusion](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L745-L748) for this end. For $h\lt s-m$, the [retrace check](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L662-L666) requires agreement with the base at $p+k+h$ on the right or the complement at $p-1-h$ on the left. Unknown bases fail. For $s-m\le h\lt s$ the path may disagree. Only $h\ge s$ adds sequence.

In the [junction test](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/tests/extend_decisions.sh#L29-L47), two copies of `AACGTAC` predict A after `AACGT`. The observed G in `AACGTG` blocks the unmasked walk before it can append C.

For maximum extension $E$ per side and $w$ successful steps, the [512 extra slots](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L742-L743) in the [walk buffer](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L1355-L1356) set the [walk budget and added length](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L1153-L1165).

$$
H=\min(s+E,E+511),\qquad 0\le w\le H,\qquad \ell=\max(0,w-s).
$$

One slot stays free. Attempts with $s\gt511$ increment [`walk_budget_truncated`](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L1329-L1338) in `fqdup-extend.log`. Each side keeps the first anchor yielding $\ell\gt0$. The [left flank](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L1193-L1206) returns to read orientation by reverse complementation.

<a id="when-can-we-cross-a-fork"></a>
### Crossing a fork

The [fork rule](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L636-L658) applies only during fitted retracing, $0\le h\lt s$ and $s-h\le m$. Exactly two bases must reach $t$.

| End of the original read | Intact and damaged calls in the read | Intact and damaged calls in the walk |
|---|---|---|
| 5′, either preparation | C and T | G and A |
| 3′, double-stranded | G and A | G and A |
| 3′, single-stranded | C and T | C and T |

Let $U,D$ be stored counts for intact and damaged calls. With end amplitude $A$, decay $\lambda$ per base and channel background $b$, follow the intact base if $p_j$ is finite and

$$
j=s-1-h,\qquad p_j=A\exp(-\lambda j)+b,\qquad
\frac{D}{U+D}\le\min(0.25,p_j+0.05).
$$

This step skips the predecessor check. All other forks stop the walk.

**Example.** With 18 C and 2 T observations at a single-stranded 3′ end, $2/20=0.10$. At $p_j=0.08$ the cutoff is 0.13, so C wins. The cap implies $U\ge3D$. A saturated $D=255$ always fails. Saturating $U$ can inflate the damaged fraction.

## Output format

**Use the extended file for grouping only.** The [writer](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L1250-L1288) preserves input order, headers and original qualities. Each record has $L+\ell_5+\ell_3$ bases. Added bases receive `#` (Phred 2).

Even without extension, [fitted positions](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/extend.cpp#L568-L577) can contain byte `0x01` for C/T at 5′ or single-stranded 3′ ends, or `0x02` for G/A at double-stranded 3′ ends. Inferred flanks remain unchanged. Supply originals to `-i` and grouping records to `--extended`. See [representative selection](Derep.md#extension-handling) and [family counts](cluster-format.md).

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
