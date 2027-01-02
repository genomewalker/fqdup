# fqdup split

Let's go back to the [merged and deduplicated mammoth reads](Shotgun-and-capture.md). If a read starts with T, how can we tell whether the molecule carried a C there? We can look for another fragment that spans the same site. On some reads we find no overlap at all. Let's keep those reads in the calculation when we report how much of the library we could classify.

## Preview and separate

```bash
fqdup profile -i dedup.fq.gz -o preview
jq . preview/report.json
fqdup split -i dedup.fq.gz -o separated

for file in dedup.fq.gz separated/*.fq.gz
do
    echo "$file"
    gzip -dc "$file" | awk 'END {print NR/4}'
done
```

Use fresh directories and the same input and options. If we know the preparation we give both commands `--library-type ds` or `--library-type ss`. Otherwise they use the [library call](Damage.md#library-type-detection). `--preserve-ends` retains the ends during profiling. Without `-o`, `split` creates `dedup.split` for this input.

| File in `separated/` | What we count |
|---|---|
| `selected.fq.gz` | Reads passing the selection rule |
| `remainder.fq.gz` | Reads assigned to the remainder by that rule |
| `unresolved.fq.gz` | Reads for which the method abstained |
| `report.json` | The method, evidence and counts for this run |

The three FASTQ counts should add up to the input. Suppose we select 120 of 1,000 reads and leave 400 unresolved. We selected 12% of the input and 20% of the 600 classified reads. If preparation remains unknown, all reads go to `unresolved.fq.gz` and the second percentage is undefined. Neither percentage tells us how many molecules are ancient.

Before interpreting a score, check which route we used.

| Input or option | Selection rule |
|---|---|
| DS directory run | [Overlaps and sequence context](#double-stranded-libraries) |
| SS directory run | [Sample score and possible witness recovery](#single-stranded-libraries) |
| `--ss-overlap --library-type ss` | [SS overlaps alone](#using-ss-overlaps) |
| `--joint-split` with declared DS or SS | [Held-out end fits with direct witnesses](#joint-evidence) |
| Named `--out-damaged` and `--out-undamaged` files | [Sample score for either preparation](#model-files) |

## Double-stranded libraries

For DS the directory command runs the CT channel of `--read-damage` with `--ct-policy context`. In this section we read the 3′ end in reverse complement, so a G→A change there also appears as C→T. An overlapping read that covers a site is a potential witness. It need not come from the same molecule or even the same genome.

### Finding a partner

We use uppercase A, C, G and T sequences of 30–300 bases. Other records stay unresolved. For $N$ eligible reads start with a minimum $m=17$ and add one for each limit in $32000,128000,512000,\ldots$ strictly below $N$. The first search starts six bases in and also tries ten when $m\le21$. The extended CT search tries offsets 2, 4, 12 and 16 with the search minimum reduced by two. This leaves different numbers of terminal positions available to test.

For each candidate, a prefix of $l$ aligned positions with $d_l$ disagreements gives span $l-4d_l$. Take the best span $s$, scanning while the previous mismatch count is at most five. Require $s\ge m-2$. Hold out $w$ positions up to 12, bounded by the start of the comparison. Rank first by $8\min(m+6,s)+2w$, then by span, held width, start and witness index. The fit uses partners with $s\ge m$. A paired observation requires Q20 on both bases. Each end contributes up to 12 sites.

### Does the library support an excess?

Pool the ends by offset $j$. For a witness C, count opportunities $n_j$ and query T hits $y_j$. Let $B$ be the number of A↔G disagreements among $M$ control observations with witness A or G. We use

$$
b=\frac{B+1}{M+360},\quad w_j=e^{-j/3.5},\quad
Z=\frac{\sum_j w_j(y_j-bn_j)}
{\sqrt{1+1.6b\sum_j w_j^2 n_j}}.
$$

We also want an excess near the ends. Sum the hits and opportunities separately for the end band $E$ (positions 0–3) and the interior band $I$ (positions 6–11). With $r=n_E/n_I$ define

$$
S=\frac{y_E-r y_I}{\sqrt{1+y_E+r^2y_I}}.
$$

For unpaired observations compare 0–3 with 7–11. In each band let $f=(T+0.5)/(C+T+1)$ and $v=f(1-f)/(C+T+1)$. The gradient $G$ is the outer minus inner $f$ divided by $\sqrt{v_E+v_I}$, or zero when either band is empty.

* We need at least 500 eligible reads, 120 opportunities and 12 hits, with at least three hits per end. The hit fraction must reach $b+0.015$, with $b<0.04$ and $Z\ge5$.
* Normally we need $S>0$ and either $G\ge3$ or $S\ge4$.
* If $n_I<0.1n_E$, the main slope becomes a pooled two-proportion score comparing 0–1 with 3–5. It must reach 4. With any inner observations the original $S$ must also be positive and either $G\ge3$ or $S\ge4$.

When this fit fails, check the [six-position fit](#when-the-extended-fit-fails) before concluding that every read will be unresolved.

### Fitting the conversion curve

Try distances $\tau=1.5,2,\ldots,8$ bases in half-base steps. For $u_j=e^{-j/\tau}$ calculate

$$
D=\sum u_j(y_j-bn_j),\quad H=\sum n_j u_j^2,\quad
A=\left[\frac{D}{H+1}\right]_{0.01}^{0.70}.
$$

Here $[x]_a^b$ clips $x$ to the interval $[a,b]$. Choose the largest $2AD-A^2H-\tfrac12\log^2(\tau/3.5)$. The marginal rate is $a_j=A u_j$. To allow conversions to occur together we use pairs of witness-C sites on the same read. For hit indicators $Y_i$, put $d_i=(1-b)a_i$, $\mu_i=b+d_i$. Sum once per pair.

$$
U=\sum_{i<j}(Y_i-\mu_i)(Y_j-\mu_j),\quad
V=\sum_{i<j}d_id_j.
$$

If conversions were independent, the expected product of the two centred indicators would be zero. A positive excess increases the rate we assign to a susceptible read. The fit uses ten extra counts in each sum and bounds the mixing fraction.

$$
F=\left[\frac{1}{1+\max(0,U+10)/(V+10)}\right]_{\max(0.18,A/0.92)}^1,\quad
h_j=\frac{a_j}{F}.
$$

$F$ is the fitted weight of the higher-rate component in this classifier. Keep it separate from the [profile fraction](Damage.md#ancient-fraction-estimation-json-only).

### What does a T contribute?

Count GC after excluding eight bases at both ends. With length $L$, use $g=[(GC+14)/(L-16+28)]_{0.18}^{0.82}$ and $o=g/(1-g)$. For one end let $a$ count paired agreements, $r$ reverse T→C mismatches and $d$ other mismatches excluding C→T and T→C. For a witness C and query T the local noise is

$$
\begin{aligned}
J&=[m-s-0.55a+2.7d+1.6r]_{-8}^{6},\\
\epsilon_j&=\left[\max(0,b-0.002)+0.0002+0.006\,4^J+0.0005d^2
+0.46\left(10^{-Q/10}+10^{-Q_w/10}/o\right)\right]_{10^{-6}}^{0.5}.
\end{aligned}
$$

The packed qualities saturate at Q34. Across both ends form four products, skipping query positions below Q20 and starting each product at one.

$$
I=\prod_{\text{query C}}(1-h_j),\quad
O=\prod_{\text{unpaired T}}(1+h_j o),\quad
C=\prod_{\text{hits}}\left[1+h_j(1/\epsilon_j-1)\right],\quad
R=\prod_{\text{hits}}(1-h_j).
$$

For $H=IOC$ and $D=H+(1-F)/F$ the regime, witnessed and any-event scores are

$$
P_{\rm high}=H/D,\qquad P_{\rm witness}=(H-IOR)/D,\qquad
P_{\rm any}=(H-IR)/D.
$$

When the T has no witness we can increase $P_{\rm any}$ without any increase in witnessed support. For example, with just one unpaired T, $h=0.2$, $o=1$ and $F=0.5$ we get $P_{\rm witness}=0$ and $P_{\rm any}=0.2/2.2$ before context adjustment.

### Reads without a partner

The context calculation needs at least 500 usable training reads from a systematic sample with stride $\max(1,\lceil N_{\rm input}/60000\rceil)$. For interior GC count $g_i$ and length $n_i=L_i-16$, let $\mu$ be the mean of $g_i/n_i$ clipped to $[0.06,0.94]$, and $m_2$ the mean of $g_i(g_i-1)/(n_i(n_i-1))$. The smoothed GC estimate uses

$$
t=\left[\frac{\mu(1-\mu)}{\max(0.0001,m_2-\mu^2)}-1\right]_6^{400},
\qquad p(g,n)=\left[\frac{g+t\mu}{n+t}\right]_{0.06}^{0.94}.
$$

For prediction we add Q20 terminal G calls to $g$ and terminal purines to $n$ over the first eight positions on each oriented end. Replace $o$ by the odds of $p(g,n)$. Seven neighbours, with C and T sharing a category, give a context multiplier $f$. Interior training starts ten bases from the ends. At depth $k$ a context with fewer than three observations inherits its parent multiplier. Otherwise, take the prior odds $u$ from the mean expected C probability and parent multiplier $f_0$. With $c$ observed C calls among $n$ sites, set

$$
p_k=\frac{c+(40+20k)f_0u/(1+f_0u)}{n+40+20k},\qquad
f=\left[\frac{\operatorname{odds}([p_k]_{0.06}^{0.94})}{u}\right]_{0.2}^{5}.
$$

For reads with no paired sites the context fit recomputes $P_{\rm any}$ using $1+ofh_j$ for each T and capping $h_j$ at 0.95. For $K=65536$ put each new score in bin $j=\lfloor K P_{\rm any}\rfloor$. Sum charges $2K-j$ over reads whose original any-event score reached 0.65. Starting at the highest bin, admit whole bins of new scores at least 0.65 until the next bin would exceed that sum. If bin $j$ is too costly, raise the cutoff to $(j+1)/K$.

**The directory run selects on the any-event score**, normally at 0.65. An unselected read with no low-quality positions and event score at most 0.20 goes to the remainder. The rest stay unresolved. If fewer than half the eligible reads have partners in the six-position data, a selection with witnessed support below 0.65 is moved to unresolved. Thus the example with one T cannot establish a conversion on its own.

### When the extended fit fails

The original fit uses offsets 0–5 separately on each end. For CT, let $n_X$ count partners carrying $X$, $y$ count C→T hits and $B$ count A↔G disagreements at a site. Its expected background and variance are

$$
s=\frac{0.65n_C+0.35n_T}{n_A+n_G+100},\qquad
E=(B+0.5)s,\qquad V=E(1+s).
$$

For $n_C>0$, set $b=[E/n_C]_{10^{-6}}^{0.49}$. The end score sums $w_j(y_j-E_j)$ with $w_j=e^{-j/3.5}$ and divides by $\sqrt{0.25+\sum w_j^2V_j}$. Pool both ends with 0.5 in place of 0.25 for the joint score. The shape score compares offsets 0–2 with 3–5, each needing ten opportunities. Let $Y$ sum $y-E$, $W$ sum $V+\max(0,y-E)$ and $r$ be the outer to inner opportunity ratio.

$$
S=\frac{Y_E-rY_I}{\sqrt{0.25+W_E+r^2W_I}}.
$$

For $\tau=1,1.25,\ldots,12$ use the same $D,H$ calculation with $E_j$ replacing $bn_j$ and $n_C$ as support. Maximize $D^2/H$ for positive $D,H$ and use $\min(0.90,D/H)$ for the peak.

An end needs a positive fit, 500 eligible reads, 150 opportunities, eight hits and expected background below 10% of opportunities. It can pass alone with end score at least 7 and shape at least 3.5. Otherwise it needs positive shape and bilateral support. That takes joint score at least 5, both end scores at least 2 and summed shape at least 3.5. The alternative requires joint score at least 7, both end scores at least 3.5, positive shapes and an unpaired gradient of at least 3.5 across the two ends. That gradient uses the same bands as the shape test with at least 100 unpaired C or T calls per band per end.

For the pair sums $U,V$ above use the site-specific noise. Let $W$ sum $\mu_i(1-\mu_i)\mu_j(1-\mu_j)$ across those pairs. With at least 100 pairs and $V>0$ set $x=\max(0,(U-2\sqrt{W+1})/(V+1))$, otherwise $x=0$. Now $F=\max(0.02,\max_j a_j/0.95,1/(1+x))$.

A witnessed T contributes $1+h_j(1/b_j-1)$ to the likelihood ratio and a witnessed intact C contributes $1-h_j$. Other sites contribute one. Let $L$ be their product and $L_j$ each factor. Then

$$
P_{\rm high}=\frac{FL}{FL+1-F},\qquad
P_{\rm witness}=P_{\rm high}\left(1-\prod_{\text{hits}}\frac{1-h_j}{L_j}\right).
$$

For risk, include unpaired T sites in the product with factor $1-\min(0.99,u_j/F)$, where $u_j$ is the fitted unpaired event contribution accounting for competing channels. Select with witnessed support at least 0.80. With no masked active site and risk at most 0.20 assign the remainder. Missing evidence, an inactive CT fit and intermediate calls leave reads unresolved.

To examine these alternatives use `fqdup split --read-damage --help`. The experimental `--ct-policy inward` retries an unsupported extended fit with noise at least 0.04 and at least 500 eligible reads. It can extend short spans with inward exact matches, then retains sites while moving outwards through compatible purine or pyrimidine pairs. It uses the retry only if supported. Its `--ct-min-event` defaults to 0.65 and accepts 0.65–1. The directory run uses `context`.



## Single-stranded libraries

For an SS preparation we look for C→T at **both** ends. In a directory run we first estimate a fresh [sample score](#model-files) from the original reads. Reads outside the length limits stay unresolved. What can we do if we cannot get a usable prior? Unless the depleted-purine check blocks the call, we can still ask whether other fragments carry C where we see T.

### When the sample score is unavailable

Take reads of at least 30 bases. Just inside each 12-base end window take an unambiguous Q20 18-mer with at least ten different three-base words. Keep unique keys. The search stops if the index exceeds two million keys. Search other reads in both orientations. A witness base must be at least six bases from an end. We need Q20 on both sides and agreement among witnesses. Reject an end with a disagreement other than C→T.

How do we know whether the hits accumulate near the ends? First take fully checked windows with one isolated C→T. For each such event at offset $j$, let $\mathcal C$ contain the positions with precursor C in that window. Its contribution is

$$
l_j=\log\left(0.25+0.75
\frac{|\mathcal C|e^{-j/3}}{\sum_{k\in\mathcal C} e^{-k/3}}\right).
$$

A window with only one possible C gives zero whatever its position. At each end require $\sum l_j-\max(0,\max l_j)>3$. This removes the strongest positive contribution before we decide.

Let $O$ and $I$ count isolated hits at offsets 0–5 and 6–11, $n=O+I$ and $m$ the isolated count for a competing substitution. We use both ends for the following checks.

* For the usual call require $O-I>4\sqrt n$ and $n-m>5\sqrt{n+m}$ for each alternative. The other route uses the same outer excess, compares against the opposite substitution at the same five-unit cutoff and requires more C→T events than all the remaining mismatches combined. Both ends must pass the same route and show decay.
* For sparse data require decay, at least 40 isolated hits in total and 12 per end. For each alternative require $n-1>m+2\sqrt{n-1+m}$ on each end.
* A final check removes one outer hit at each end. Require the outer excess and substitution comparisons on the reduced counts at multipliers 3 and 3, with the pooled isolated counts passing at 4 and 5.

Use the first supported rule. Under the usual rule we need at least five checked positions at an end and either several hits or a first hit at $j<4$. If isolated non-C→T mismatches outnumber the C→T hits, tighten that first-hit limit to $j<2$. The sparse rule needs all 12 positions checked and a first hit at $j<3$ ($j<1$ in noisy data), or several hits with the first at $j<4$. The last rule needs all 12 checked and several hits with the first at $j<4$. This search can select a read. It leaves all others unresolved.

### Using SS overlaps

```bash
fqdup split -i dedup.fq.gz -o ss-overlaps --library-type ss --ss-overlap
```

This separate option implies `--preserve-ends` and cannot be combined with `--joint-split`. Stay within 250,000 records and 50 million bases. A blocked or over-limit run leaves everything unresolved. The remainder is always empty.

Use unambiguous reads of 30–1,000 bases with a unique core after removing six positions on each side. The search uses five folds, skips 9-mers occurring more than 24 times and needs at least 18 aligned positions.

In the training folds estimate the mixture weight $\pi$ for divergent overlaps from the histogram of alignment lengths $l$ and interior mismatch counts $d$. For sparse training edges let $t$ count C↔T changes and $n$ count C or T bases. The transition multiplier and the divergent weight used when scoring an overlap are

$$
\beta=\max\left(1,\frac{10+\sum t}{10+\sum nd/(3l)}\right),\qquad
v=\frac{\pi\,0.022^d\,0.978^{l-d}}
{\pi\,0.022^d\,0.978^{l-d}+(1-\pi)\,0.002^d\,0.998^{l-d}}.
$$

For column error $a$ and alignment risk $\rho$ the noise term is

$$
r=\min\left(0.25,\frac{a+(0.02/3)v\beta+0.25\rho}{1+\rho}\right).
$$

During fitting, use the relative likelihood from the capped alignment search for the divergent weight. For witness T sites with column weights $w$, add the reverse excess $\max(0,\sum w(\mathbf1_{\rm query\ C}-r)/(250+\sum w))$ to the noise, capping the result $b$ at 0.25. For witness C sites and query T indicator $Y$, fit each end over $A=0,0.005,0.01,0.02,0.035,0.05,0.07,0.095,0.13,0.18,0.25,0.35$.

$$
p=b+(1-b)Ae^{-j/3},\qquad
l_e(A)=\sum w[Y\log p+(1-Y)\log(1-p)].
$$

Average the positive amplitudes with likelihood weights. The evidence for a signal on **both** ends is

$$
A_e=\frac{\sum_{A>0}A e^{l_e(A)}}{\sum_{A>0}e^{l_e(A)}},\qquad
b_e=\log\frac{\sum_{A>0}e^{l_e(A)}}{11e^{l_e(0)}},\qquad
B=\prod_e\frac{1}{1+\exp(-[b_e]_{-100}^{100})}.
$$

Now consider witness C and query T with query error at most 0.01 and column error at most $0.02/3$. For a terminal hit at $j=0,\ldots,5$, write $h_j=A_e e^{-j/3}$ for the end-specific fitted signal. With witness weights $w$ and alternative risks $r$ the site vote and combined support before the single-site adjustment are

$$
v_j=\sum_{\rm witnesses}w\frac{h_j}{h_j+(1-h_j)r},\qquad
z=B\left[1-\prod_j(1-\min(0.999999999,v_j))\right],
$$

where the product covers sites on both ends. For a single site, other positions contribute a likelihood factor $L$. With $h'=\min(0.75,2h)$, an intact C contributes $1-h'$ and a T contributes $1+R h'$, where $R$ is the ratio of interior C to T counts with one added to each, omitting 12 bases at either end of each training read. Multiply the odds $z/(1-z)$ by $2L/(1+L)$ and halve them for a conflicting mismatch at least six bases inside the witness. Convert odds $a$ back to $a/(1+a)$.

For fitted divergence parameter $\pi$ the cutoff is

$$
0.975-0.020\left[\frac{\pi-0.05}{0.40}\right]_0^1.
$$

A second calculation can select a read with stronger overlap evidence. For a Q20 T, keep 2–8 unique direct matches with risk at most 0.01, or 1–8 matches in the overlap graph. Among the first four ranked matches require at least two Q20 C calls for direct evidence or one for the graph. For site likelihood scores $s_j$ require $Bs_j\ge0.980$ at one direct site or $B(1-\prod_j(1-s_j))\ge0.984$ across graph sites. When comparing this run with the SS directory result, count the unresolved reads in each. We have no negative calls from `--ss-overlap`.

## Joint evidence

Let's take the same merged, deduplicated fragments. If we have the library preparation in our notes, we can ask a stricter question. Do we see a terminal substitution supported by another read **and** by a pattern fitted on other fragments?

```bash
fqdup profile -i dedup.fq.gz -o joint-preview --joint-split --library-type ds
fqdup split -i dedup.fq.gz -o joint --joint-split --library-type ds
```

Give `ss` for a single-stranded preparation. This implies `--preserve-ends`. The run keeps up to 1,000,000 queries and 100,000,000 query bases in memory. Eligible sequences have 30–1,000 ACGT bases and at least Q20 over the first and last seven bases. Read the 3′ end backwards, complementing it for DS only. We can now use C and T in both comparisons.

### Fitting the ends on other reads

Keep identical cores together in five folds. For a nonempty held-out fold use the next two folds cyclically for the interior model and the remaining two for the terminal fit. Each training pair needs at least 1,000 observations. The fits for the chosen direction have to settle.

The libtaph fit tries exposed fractions $u=0.10+0.15i$ for $i=0,\ldots,6$. For each end $e$ and offset $k=0,\ldots,4$, let $b$ be the conditional interior product probability after shifting its log odds by $\gamma_{ek}\in[-4,4]$. For peak $0\le x_e\le0.95u$ and persistence $0.1\le r\le0.99$ the exposed conversion term is $d=x_e r^k/u$ in the matching channel and zero otherwise. For Phred quality $Q$ the probabilities of observing the product are

$$
a=10^{-Q/10},\qquad \epsilon=\frac{a}{3-2a},\qquad
p_0=\epsilon+(1-2\epsilon)b,\qquad
p_1=p_0+(1-2\epsilon)(1-b)d.
$$

For observed product indicator $Y$ write $P(p)=p^Y(1-p)^{1-Y}$. At each of the two GC values $g$ compute the mixture **after** multiplying positions within an end. For fragment $i$ we obtain

$$
L_i=\frac12\sum_g\prod_e
\left[(1-u)\prod_k P(p_{0,iegk})+u\prod_k P(p_{1,iegk})\right].
$$

For each $u$ maximize

$$
J_u=\sum_i\log L_i-\tfrac12\left(8\sum_e x_e^2+
16(r-0.70)^2+4\sum_{e,k}\gamma_{ek}^2\right).
$$

The convergence check uses predicted improvement below $10^{-5}$ within 256 iterations. Weight the fits by $w_u\propto\exp(J_u-\max J)$, halve the two endpoint weights and normalize to sum to one. The local intensity for held-out fold $f$ is

$$
q_{fe}(k)=\sum_u w_u x_{e,u}r_u^k,\qquad
\bar q_e(k)=\frac15\sum_f q_{fe}(k).
$$

Keep this intensity separate from the observed mismatch rate and the [profile curve](Damage.md#reading-a-terminal-curve). We now need overlapping fragments to measure mismatches.

### Checking the precursor

1. Test offsets 0–4 with an exact Q20 16-mer at 5–20. Repeat at 9–13 using 14–29 for the control. Exclude seeds with more than 64 occurrences among queries or among witnesses. Skip the query itself.
2. Extend inwards at Q20, stopping before the last five bases. Allow one disagreement only with at least 31 exact matches. In the test window use Q20 positions at least five bases into the witness. Require agreement or a witness C opposite query T. Exact interior matches including the seed plus usable window positions must reach 19.
3. At the site itself require Q30 on both reads and a unanimous precursor C. Count a C or T in the query as a trial and a T as a hit.

Let $(y_t,n_t)$ and $(y_c,n_c)$ be the hits and trials at the end and control. Both denominators must be positive. Unless the depletion check blocks the end, require positive variance and

$$
p=\frac{y_t+y_c}{n_t+n_c},\qquad
\frac{y_t/n_t-y_c/n_c}{\sqrt{p(1-p)(1/n_t+1/n_c)}}\ge4,\qquad
0<\bar q_e(0),\qquad \bar q_e(4)\le\bar q_e(0)/2.
$$

Split the controls according to whether at least 24 positions outside the site support the match. For control hits $y_g$ in $n_g$ trials in the matching group, set

$$
c_0=\frac{y_c+1}{n_c+2},\qquad c=\frac{y_g+100c_0}{n_g+100}.
$$

One hit at an enabled end selects the read if its own fold gives

$$
q=q_{fe}(k)\ge\max\left(\frac{q_{fe}(0)}4,4(1-q)c\right).
$$

With $c=0.01$ the noise comparison requires $q\ge0.04/1.04\simeq0.0385$. A peak of 0.20 raises the requirement to 0.05. A local intensity of 0.04 therefore fails.

To assign the remainder we need both ends enabled. Every candidate product must reach Q20 and have unanimous Q30 witness support for the product itself. A read with no candidate products also passes this check. All other unselected reads stay unresolved.

### Recovery with additional witnesses

Add `--witness-fastq other.fq.gz` to both commands for extra merged reads from the same specimen, extract, treatment and preparation. Use a separate regular file with 30–1,000 ACGTN bases per read and Phred+33 qualities. Exact and reverse-complement copies of queries or earlier witnesses add no evidence. The first copy supplies the qualities. An empty usable set, more than two million distinct witnesses or more than 200 million witness bases gives an error.

Keep the query fit and primary assignments fixed. Recompute the repetitive-seed filter and controls with the additional witnesses. Only unresolved queries can move. We need two qualifying sites, which can share a witness, or one at offset zero confirmed by at least two distinct witnesses with different alignment starts.

Count `recovered.fq.gz` as a fourth partition of the original queries. The extra reads never enter the output. In `witness_fastq` add `two_sites` and `replicated_first_base_only` to check the recovery count. `no_query_precursor_hit` can overlap those categories. Report the primary and recovered counts separately so we can see what adding the second file changed.

## Model files

To reproduce the directory preview use `-o DIR`. Naming the output files invokes the legacy classifier. Let's save a fit and use it to score the same reads.

```bash
fqdup profile -i dedup.fq.gz --library-type ds --model-bin-out sample.bin
fqdup split -i dedup.fq.gz --model-bin sample.bin \
    --out-damaged damaged.fq.gz --out-undamaged undamaged.fq.gz \
    --out-unresolved unresolved.fq.gz
```

Alternatively pair `--damage-json-out` with `--damage-json`. Supply only one model. Keep the originating reads with it. The default digest check rejects a different input. `--allow-model-mismatch` bypasses that check. The explicit preparation must agree with the saved call. Refit older models that silently recorded DS as the default. With unknown preparation the classifier abstains and a score dump requested with `FQDUP_SPLIT_SCORES` shows `NA`. `--unresolved-as-undamaged` changes only the destination. The summary still counts those reads as unresolved.

With direct estimation `--damage-deam-sample` defaults to 5,000,000 records and zero uses all reads. If the limit is reached, the larger end estimate exceeds 0.02 and the state is neither `DETECTED` nor `LOW_ABUNDANCE`, the estimator tries the full file. Named outputs omit reads outside `--min-length` and `--max-length` (defaults 16 and 0 bases, with 0 removing the upper bound). The binary reader checks the [length bins](#interpreting-the-length-bins) for integrity. Only the sample fit enters the score.

### Scoring one fragment

At each end use offsets $j=0,\ldots,\min(5,L)-1$. At 5′ and SS 3′ use T as event $Y=1$ and C as $Y=0$. At DS 3′ use A and G respectively. Ignore case and skip other bases. There is no quality term here.

Use `mixture_d_damaged` for $d$ if the mixture converged and this value exceeds 0.01. Otherwise use the larger fitted end `dmax`. If both 5′ CpG and non-CpG amplitudes exceed 0.01, use the next base to choose CpG for G and non-CpG otherwise. Put $s=2d_{\rm context}/(d_{\rm CpG}+d_{\rm nonCpG})$. Elsewhere, including the 3′ end, use $s=1$.

For end background $b_e$ and decay rate $\lambda_e$ per base, clip both probabilities to $[10^{-10},1-10^{-10}]$ before taking natural logs.

$$
p_0=b_e,\qquad p_1=b_e+(1-b_e)d s e^{-\lambda_e j},\qquad
\ell=\sum_{e,j}\left[Y\log\frac{p_1}{p_0}+(1-Y)\log\frac{1-p_1}{1-p_0}\right].
$$

### Which prior enters the decision?

We need an estimate of the damaged fraction for this classifier. Start with the [co-occurrence estimate](Damage.md#estimating-the-fraction-from-co-occurrence) $\pi_c$ in state `DETECTED` or `TRACE`. Use the unsmoothed interior $b=T/(T+C)$ or the last rate when unavailable. Let $a$ be the largest 5′ T fraction over offsets 0–4 minus $b$. Require positive excess and at least twice the positive standard deviation of the context T rates from offset 8 onwards. The estimated conversion among damaged fragments is

$$
D=\left[\frac{a}{\pi_c(1-b)}\right]_0^1.
$$

For positive $D$ and bulk amplitude $A=\max(d_5,d_3)$, use the bulk standard error $\sigma$, falling back to $0.2A$. The point estimate and approximate limits are

$$
\pi=[A/D]_0^1,\qquad
\pi_{\pm}=[(A\pm1.96\sigma)/D]_0^1.
$$

The channel screen pairs the 16 5′ C→T excesses with reverse-complement 3′ G→A excesses. The mean must exceed 0.015 and the mean absolute difference must be below half the mean for DS or 0.15 times the mean for SS. When valid, the difference-in-differences statistic must reach 0.010 at 5′ for SS or at the weaker end for DS. A lower limit above 0.005 gives `DETECTED`. Otherwise an upper limit reaching 0.005 gives `TRACE`.

The `LOW_ABUNDANCE` recovery can use the difference-in-differences evidence after a failed screen or the usable amplitude when one DS end is artifactual. For that amplitude use relative error $\sqrt{(\sigma/A)^2+(0.035/D)^2}$. Require a lower limit above 0.005 and either $A\ge0.04$ with at least 200 opportunities or the difference-in-differences support. A flag such as `ANCIENT_CPG` alone supplies no positive point estimate.

For those four states we still need a positive point estimate and known preparation. Clip the prior to $[10^{-6},1-10^{-6}]$. Except for `LOW_ABUNDANCE`, compare the single-precision score with the cutoff for `--split-threshold` $\tau$.

$$
\ell\ge\tau-\log\frac{\pi}{1-\pi}.
$$

At the default $\tau=0$, a prior of 0.10 needs a likelihood ratio of at least 9. At 0.50 a ratio of 1 suffices. So the same terminal T can give different assignments in two samples. With `LOW_ABUNDANCE` rank the $N$ eligible reads and take the top $\lfloor\pi N\rfloor$. Resolve ties at the cutoff in input order. A nonzero `--split-threshold` is incompatible with this rule.

## Interpreting the length bins

For each end, position and length bin, `profile` divides reads into two
groups using the sign of their fitted score. Count the reads that carry
an informative base at that site. At the 5′ end these are T and C.
At the 3′ end use A and G for double-stranded libraries, T and C for
single-stranded libraries. The first base in each pair is the event.

Let $T$ count informative sites and $t$ count events across both groups.
In the positive-score group let those counts be $D$ and $d$. The event
frequencies in the two groups are

$$
p_+ = \frac{d}{D}, \qquad p_- = \frac{t-d}{T-D}.
$$

With 80 events in 100 informative sites versus 60 in 300, the event
is four times as frequent in the positive group. The number of reads
with an uninformative base has no effect on that ratio.

If either group has fewer than 100 informative sites the file records
two zeros. Otherwise the writer clips each frequency to $[0.0001,0.9999]$
and stores $\log(p_+/p_-)$ and $\log((1-p_+)/(1-p_-))$. The support
threshold limits reporting in sparse bins. Clipping keeps the logs finite.
The 5′ CpG slots repeat the pooled 5′ values. The same terminal observations
helped assign the groups, so these contrasts describe the fit and cannot
independently validate the classification.

[Return to the tutorial](Shotgun-and-capture.md) · [All commands](Usage.md)
