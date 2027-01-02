# fqdup trim

Use `fqdup trim` to remove residual adapter stubs from merged shotgun reads. For raw reads, use [single-end trimming](#raw-single-end-reads) or [merge paired reads](Merge.md). **Keep the original merged file for `derep --evidence`.** Trimming shifts bases relative to the support scores in `evidence.bin`.

## Residual stubs in merged reads

```bash
fqdup trim -i merged.fq.gz -o cleaned.fq.gz 2> trim.log
cat trim.log
```

Check the detected words and [clipping percentages](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/trim.cpp#L412-L418). Each end counts clipped reads once, including discarded reads, and divides by all input reads. A read can count at both ends.

[Length limits](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/trim.cpp#L196-L200) still apply when the log reports no stubs. The dropped count includes overlong reads. For example, removing six bases from a 20-base read leaves 14, below the default minimum of 15. Compare lengths and [terminal composition](Damage.md) before [sorting](Sort.md).

```bash
for file in merged.fq.gz cleaned.fq.gz
do
  gzip -dc "$file" | awk 'NR % 4 == 2 {n[length($0)]++}
    END {for (i in n) print i, n[i]}' | sort -n > "$file.lengths"
done
```

<a id="which-reads-contribute-to-detection"></a>
### Detection sample

The [scan](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/trim.cpp#L288-L310) buffers the first million records by default. Reads shorter than 30 bases use a slot and can be clipped later. For length $L\ge30$, the [six-base windows](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/trim.cpp#L75-L82) start at zero-based offsets

$$
j_5=0,\qquad j_m=\lfloor L/2\rfloor-3,\qquad j_3=L-6.
$$

For $L=31$ the middle window spans bases 13–18 in one-based coordinates. [Encoding](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/library_interpretation_hex.cpp#L16-L39) accepts A/C/G/T in either case. For end $e$, $S_e$ contains reads with valid words at both that end and the midpoint. An ambiguous midpoint excludes both comparisons.

For each of $4^6=4096$ words $w$, the [paired counts](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/trim.cpp#L32-L40) compare the terminal word $w_{r,e}$ with the middle word $w_{r,m}$ across the same reads.

$$
T_e(w)=\sum_{r\in S_e}\mathbf{1}\lbrace w_{r,e}=w\rbrace,\qquad
I_e(w)=\sum_{r\in S_e}\mathbf{1}\lbrace w_{r,m}=w\rbrace.
$$

The [screen and ranking](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/trim.cpp#L42-L59) use raw counts for each end, without pseudocounts.

$$
I\ge20,\qquad T\gt8I.
$$

With 20 midpoint hits, 160 terminal hits fail and 161 pass. With 19 midpoint hits, no terminal count suffices. Word 1 outranks word 2 if $T_1 I_2\gt T_2 I_1$. Ties favour the smaller encoded word.

<a id="how-often-would-sampling-noise-pass-the-screen"></a>
### Theoretical bound on sampling noise

This derivation assumes independent reads and exchangeable terminal and middle positions within each read. For one word, let $d$ count reads where exactly one position matches and $X$ count terminal matches among them.

$$
X\mid d\sim\mathrm{Binomial}(d,1/2),\qquad T-I=2X-d.
$$

For $d\gt0$ and fixed $u\gt0$, Hoeffding's inequality gives

$$
P(T-I\ge u\mid d)\le\exp\left(-\frac{u^2}{2d}\right).
$$

Passing requires $d\gt0$. Since $d\le T+I$ and $T\gt8I$,

$$
\frac{(T-I)^2}{2d}\ge\frac{(T-I)^2}{2(T+I)} \gt\frac{49I}{18}\ge\frac{490}{9}.
$$

For each $d$, take $u=\sqrt{2d(490/9)}$. Averaging over $d$ and summing over both ends and all words gives

$$
P(\text{any pass})\le2\cdot4^6\exp(-490/9)\lt2\times10^{-20}.
$$

PCR copies, fragmentation and damage can violate these assumptions. The bound gives no estimate of real sequence loss. `trim` uses only the count screen.

<a id="which-words-get-clipped"></a>
### Stub selection and clipping

The [selection rules](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/trim.cpp#L60-L71) guard against terminal T and A enrichment from deamination.

1. If no 5′ word qualifies or the top one starts with T, [skip both ends](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/trim.cpp#L309-L310).
2. Keep up to five ranked 5′ words that do not start with T.
3. Keep up to five ranked 3′ words that do not end in A.

[Clipping](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/trim.cpp#L160-L195) matches literally, including case. Automatic words are uppercase. Remove one matching 5′ word if at least six bases remain, then one matching 3′ word if at least 12 remain. Each cut removes six qualities too.

```bash
fqdup trim -i merged.fq.gz -o manual.fq.gz --stub3 AGATCG
```

Either [manual option](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/trim.cpp#L279-L287) disables detection at both ends. `--stub5` cuts once. [Manual 3′ clipping](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/trim.cpp#L358-L363) repeats while at least 12 bases remain and the suffix matches. For example, automatic clipping of `AGATCG` from a 26-base read with two terminal copies leaves 20 bases. The command above leaves 14 and drops the read.

### Options for merged reads

| Option | Meaning and default |
|---|---|
| `-i, --input FILE` and `-o, --output FILE` | Required FASTQ paths. Use a fresh output name ending in `.gz` for gzip |
| `-p, --threads N` | Thread setting, defaults to available hardware concurrency with a minimum of one |
| `--scan-reads N` | First 1000000 records. Zero buffers the entire input for detection |
| `--stub5 SEQ`, `--stub3 SEQ` | One literal six-character word per supplied end. No manual words by default |
| `--min-length N` | Minimum retained bases, default 15 |
| `--max-length N` | Maximum retained bases, default 0 disables the upper bound |
| `-h, --help` | Print usage |

Both limits are inclusive after clipping. The [writer](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/trim.cpp#L342-L352) skips empty reads.

## Raw single-end reads

Trim low-quality ends from raw shotgun reads and keep fragments of at least 30 bases.

```bash
fqdup trim --single-end -i raw.fq.gz -o raw.cleaned.fq.gz \
  --min-length 30 --quality-trim ends --min-phred 10 \
  --report raw.trim.tsv
cat raw.trim.tsv
```

Use distinct paths and an unchanged regular FASTQ file, plain or gzip. This mode rejects standard input, NUL bytes and FQT/FQC traces. [Records](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/trim_single.cpp#L95-L108) need printable `@` headers and `+` separators, IUPAC DNA letters and one printable Phred+33 symbol per base. Ambiguous bases never match adapters.

### Work through a read

Keep the same half-open interval $[a,b)$ of sequence $s$ and qualities, initially $[0,L)$. Adapter matches are exact and case-insensitive, with minimum overlap $m$.

1. [Fixed clips](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/trim_single.cpp#L109-L117) of $h_5,h_3$ bases set $a=\min(h_5,L)$, then $b=L-\min(h_3,L-a)$.
2. For [5′ adapter](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/trim_single.cpp#L118-L130) $A$, advance $a$ by the largest $m\le k\le\min(|A|,b-a)$ with $s[a:a+k]=A[|A|-k:|A|]$, if any.
3. For [3′ adapter](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/trim_single.cpp#L131-L147) $B$, scan $i=a,\ldots,b-1$ with $k_i=\min(|B|,b-i)$. Set $b=i$ at the first $k_i\ge m$ with $s[i:i+k_i]=B[0:k_i]$. A full internal match removes everything after it too. Partial matches must reach the end.
4. With [quality trimming](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/trim_single.cpp#L148-L157) set to `ends`, let $Q_i=\mathrm{ASCII}(q_i)-33$ and $J=\lbrace i:a\le i\lt b,\ Q_i\ge Q_{\min}\rbrace$. Keep $[\min J,\max J+1)$ or an empty read if $J$ is empty.
5. The [length filter](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/trim_single.cpp#L158-L172) keeps $\ell=b-a$ if $\ell\gt0$, $\ell\ge L_{\min}$ and either $L_{\max}=0$ or $\ell\le L_{\max}$.

```bash
fqdup trim --single-end -i raw.fq.gz -o adapters.fq.gz \
  --adapter5 AACCGG --adapter3 AGATCG --adapter-min-overlap 3 \
  --min-length 4 --quality-trim ends --min-phred 10
```

**Worked example.** Clipping `CCGG` and `AGA` from `CCGGTACGTAAGA` leaves `TACGTA`. With scores 9, 10, 4, 30, 10, 8, the result is `ACGT`. Both Q10 ends and the internal Q4 survive. Four bases meet the example minimum.

### Options for raw reads

| Option | Meaning and default |
|---|---|
| `--single-end` | Select raw mode. Omit stub and scan options |
| `-i, --input FILE` and `-o, --output FILE` | Required input and output FASTQ paths. A `.gz` output selects gzip |
| `-p, --threads N` | 1 to 64, default 1 |
| `--clip5 N`, `--clip3 N` | Fixed counts in bases, each default 0 |
| `--adapter5 SEQ`, `--adapter3 SEQ` | Optional literal A/C/G/T sequences in read orientation |
| `--adapter-min-overlap N` | Required only when supplying adapters. From 1 to the length of the shortest supplied adapter |
| `--quality-trim MODE` | `none` by default, or `ends` |
| `--min-phred N` | Required for `ends`, forbidden for `none`. Integer from 0 to 93 |
| `--min-length N` | Required explicitly, in bases |
| `--max-length N` | 0 by default, otherwise at least the minimum |
| `--report FILE` | Also save the standard error summary as a tab-separated report |
| `-h, --help` | Use `fqdup trim --single-end --help` |

### Account for the lost bases

The `raw_single_end_v1` report [checks both totals](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/trim_single.cpp#L188-L194). $H_5,H_3,A_5,A_3,Q$ count bases removed by fixed clips, adapter clips and quality trimming.

$$
\begin{aligned}
N_{\mathrm{input}}&=N_{\mathrm{retained}}+N_{\mathrm{empty}}+
N_{\mathrm{short}}+N_{\mathrm{long}},\\
B_{\mathrm{input}}&=H_5+H_3+A_5+A_3+Q+
B_{\mathrm{retained}}+B_{\mathrm{discarded}}.
\end{aligned}
$$

`discarded_bases` counts the bases left in rejected reads after trimming. Check `short_reads` and `long_reads` for length losses. Clipping stages can count the same read.

[Check end composition](Damage.md) · [Choose a deduplication route](Derep.md#choose-an-input)
