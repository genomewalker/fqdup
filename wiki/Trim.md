# fqdup trim

We have a file of merged fragments and keep seeing the same six
bases at the 3′ end. How much sequence would we lose if we removed
them? And would we also remove part of the damage signal?

We will start with `merged.fq.gz` and keep the original file for
comparison. For raw single reads go to [single-end trimming](#raw-single-end-reads).
For raw pairs, use [merge](Merge.md) first so we can use the overlap
to locate the insert. If we saved `evidence.bin`, use the matching
`merged.fq` unchanged with `derep --evidence`. Trimming breaks the
correspondence between bases and support scores.

## Residual stubs in merged reads

```bash
fqdup trim -i merged.fq.gz -o cleaned.fq.gz 2> trim.log
cat trim.log
```

Look for the detected words, the two clipped counts and the number
of reads written. A read clipped at both ends enters both counts.
A read clipped and then discarded still contributes to the clipping
counts. Both percentages use all input reads as the denominator.
Even when the log says no stubs were detected, the length filters
still run. The dropped count also includes reads over a requested
maximum.

Let's compare the length distributions before we [sort](Sort.md).
The first column is the length in bases and the second is the count.

```bash
for file in merged.fq.gz cleaned.fq.gz
do
  gzip -dc "$file" | awk 'NR % 4 == 2 {n[length($0)]++}
    END {for (i in n) print i, n[i]}' | sort -n > "$file.lengths"
done
```

A read of 20 bases with one six-base stub leaves 14 bases. With the
default minimum of 15, the whole record disappears. If the short
fragments matter to the analysis, inspect their loss alongside the
[terminal composition](Damage.md) before adopting the cut.

### Which reads contribute to detection?

We scan the first million records by default, buffering them so we
can clip them too. For a read of length $L\ge30$ we take three words
of length six. With zero-based offsets their starting positions are

$$
j_5=0,\qquad j_m=\lfloor L/2\rfloor-3,\qquad j_3=L-6.
$$

For 31 bases the middle word covers bases 13 through 18 in one-based
coordinates. For each end $e$ we keep a set $S_e$ of reads with a
usable A/C/G/T word at both that end and the midpoint. An ambiguous
midpoint excludes the read from both comparisons. An ambiguous 3′
word can leave the 5′ comparison intact. Shorter reads still count
towards the scan limit and can be clipped later.

Write $w_{r,e}$ and $w_{r,m}$ for the two words in read $r$.
For each of the $4^6=4096$ words $w$ we count

$$
T_e(w)=\sum_{r\in S_e}\mathbf{1}\{w_{r,e}=w\},\qquad
I_e(w)=\sum_{r\in S_e}\mathbf{1}\{w_{r,m}=w\}.
$$

Both frequencies have denominator $|S_e|$. For one end, dropping
the subscript, the conditions for a candidate are exactly

$$
I\ge20,\qquad T>8I.
$$

With 20 midpoint hits, 160 terminal hits fail and 161 pass. With
19 midpoint hits we miss even a genuine adapter seen thousands of
times at the end. Among passing words we rank $w_1$ ahead of $w_2$
when $T_1 I_2>T_2 I_1$. Equal products favour the smaller encoded
word. There is no pseudocount. Adding one could change the winner
and therefore the decision at both ends.

### How often would sampling noise pass the screen?

Suppose reads are independent and the terminal and midpoint positions
are exchangeable within a read under the null. For one word, discard
comparisons where both positions match it or neither does. Of the $d$
discordant comparisons, let $X$ count terminal wins. Then

$$
X\mid d\sim\mathrm{Binomial}(d,1/2),\qquad T-I=2X-d.
$$

For $d>0$ and a fixed $u>0$, Hoeffding's inequality gives

$$
P(T-I\ge u\mid d)\le\exp\left(-\frac{u^2}{2d}\right).
$$

A passing word requires $d>0$. Since $d\le T+I$ and $T>8I$, we have

$$
\frac{(T-I)^2}{2d}\ge\frac{(T-I)^2}{2(T+I)} >\frac{49I}{18}\ge\frac{490}{9}.
$$

For each fixed $d$ a pass therefore requires a difference greater
than $\sqrt{2d(490/9)}$. The bound holds after averaging over $d$.
Summing across both ends and all words gives

$$
P(\text{any pass})\le2\cdot4^6\exp(-490/9)<2\times10^{-20}.
$$

PCR copies can violate independence. Fragmentation and damage can
make the two positions differ systematically. We cannot use this
calculation to estimate how often we clip genuine sequence in our
library.

### Which words get clipped?

Deamination can enrich T at the 5′ end and A at the 3′ end. The
order of the checks matters here.

1. If no 5′ word qualifies, or if the top 5′ word starts with T,
   we call **no stubs at either end**. An isolated 3′ enrichment
   therefore cannot trigger automatic clipping.
2. Otherwise we take the first five qualifying 5′ words that do
   not start with T, or all such words if fewer qualify.
3. We then take up to five qualifying 3′ words, skipping those
   ending in A.

We apply the list to the buffered records and the rest of the file
in input order. We remove one exact 5′ match if at least six bases
are present. We next check the 3′ end if at least 12 bases remain.
Each cut removes six quality characters too. Automatic clipping stops
after one word at each end. We measured enrichment at the original
terminus only.

Suppose we know from the preparation that `AGATCG` occurs in tandem
at the 3′ end. We can supply the word ourselves.

```bash
fqdup trim -i merged.fq.gz -o manual.fq.gz --stub3 AGATCG
```

Either manual option disables detection at **both** ends. Manual
`--stub5` still cuts once. Manual `--stub3` repeats while the current
length is at least 12 and the last six bases match literally. For a
26-base read ending in two copies, automatic clipping of that word
leaves 20 bases. The manual command leaves 14 and drops the read.
The 3′ clipped count increases by one in either case.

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

Both limits are inclusive and apply after clipping. Empty sequences
are skipped. If we give just one manual word, the other end is left
alone.

## Raw single-end reads

Here we have the original reads and want to remove low-quality ends
but keep internal bases. Let's keep at least 30 bases and save the
counts for this sample.

```bash
fqdup trim --single-end -i raw.fq.gz -o raw.cleaned.fq.gz \
  --min-length 30 --quality-trim ends --min-phred 10 \
  --report raw.trim.tsv
cat raw.trim.tsv
```

Use a regular, unchanged plain or gzipped FASTQ file. This mode checks
the input for NUL bytes before processing and rejects standard input,
FQT/FQC traced reads and overlapping input, output or report paths.
Use printable `@` headers and `+` separators, IUPAC DNA letters and
one printable Phred+33 symbol per base. Ambiguous DNA letters can
remain in the read but never match an adapter.

### Work through a read

We keep a half-open interval $[a,b)$ of the original sequence $s$
and the same interval of its qualities. We start with $[0,L)$.

1. **Fixed clips.** For requested counts $h_5,h_3$ we set
   $a=\min(h_5,L)$, then $b=L-\min(h_3,L-a)$. This order prevents
   the two cuts from counting the same bases twice.
2. **5′ adapter.** For adapter $A$ and minimum overlap $m$, try
   $m\le k\le\min(|A|,b-a)$. Take the largest $k$ for which
   $s[a:a+k]=A[|A|-k:|A|]$ and advance $a$ by $k$. With no match
   we leave $a$ alone.
3. **3′ adapter.** For adapter $B$ visit $i=a,\ldots,b-1$ in order.
   Set $k_i=\min(|B|,b-i)$. At the first $i$ with $k_i\ge m$ and
   $s[i:i+k_i]=B[0:k_i]$, set $b=i$ and stop. A full internal match
   removes everything after it too. A partial match has to reach
   the end. Both adapter searches ignore case and permit no errors.
4. **Quality.** With `ends`, let $Q_i=\mathrm{ASCII}(q_i)-33$ and
   $J=\{i:a\le i<b,\ Q_i\ge Q_{\min}\}$. Keep $[\min J,\max J+1)$
   if $J$ is nonempty. Otherwise the read becomes empty. With
   `none` we skip this step.
5. **Length.** For the final length $\ell=b-a$ keep a read only if
   $\ell>0$, $\ell\ge L_{\min}$ and either $L_{\max}=0$ or
   $\ell\le L_{\max}$.

For example, try these exact adapter sequences on a file where we
expect both adapters.

```bash
fqdup trim --single-end -i raw.fq.gz -o adapters.fq.gz \
  --adapter5 AACCGG --adapter3 AGATCG --adapter-min-overlap 3 \
  --min-length 4 --quality-trim ends --min-phred 10
```

On `CCGGTACGTAAGA` we lose `CCGG` from the left and `AGA` from the
right, leaving `TACGTA`. Suppose its scores are 9, 10, 4, 30, 10, 8.
We retain `ACGT`. Both Q10 bases survive, as does the internal Q4.
This four-base read passes the example minimum exactly.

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

In `raw_single_end_v1` the read categories are mutually exclusive.
Let $H_5,H_3,A_5,A_3,Q$ be the base counts removed by fixed clips,
adapter clips and quality trimming. The report checks both totals.

$$
\begin{aligned}
N_{\mathrm{input}}&=N_{\mathrm{retained}}+N_{\mathrm{empty}}+
N_{\mathrm{short}}+N_{\mathrm{long}},\\
B_{\mathrm{input}}&=H_5+H_3+A_5+A_3+Q+
B_{\mathrm{retained}}+B_{\mathrm{discarded}}.
\end{aligned}
$$

`discarded_bases` counts what was left in rejected reads after all
cuts. If most losses are in that field, inspect `short_reads` and
`long_reads` before changing the quality threshold. The separate
`*_reads` counts for clipping stages can overlap.

[Check end composition](Damage.md) · [Choose a deduplication route](Derep.md#choose-an-input)
