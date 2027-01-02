# fqdup split

`split` separates reads with evidence of terminal damage from the remainder and keeps uncertain calls in a third file. Start with the [SRR18349585 mammoth shotgun reads](Shotgun-and-capture.md).

## Preview and separate

```bash
fqdup profile -i paired/merged.fq -p 3 -o preview
jq '{library_decision, records, eligible, with_partner, CT: .channels.CT}' preview/report.json
fqdup split -i paired/merged.fq -p 3 -o separated
```

Reuse the tutorial preview if available. Otherwise use fresh directories and identical inputs and options. Both commands accept `--library-type ds` or `ss` and `--preserve-ends`. Without a declaration, they use the [library call](Damage.md#library-type-detection). Unknown preparation leaves all reads unresolved.

| File in `separated/` | Mammoth preview |
|---|---:|
| `selected.fq.gz` | 229 |
| `remainder.fq.gz` | 443,269 |
| `unresolved.fq.gz` | 123,893 |
| `report.json` | Method, evidence and counts |

The three [CT counts](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/read_damage.inc#L595-L633) sum to 567,391 merged reads. The inferred DS run had 452,614 eligible reads and 234,095 with a partner in the six-position search. Eligibility differs from the 452,686 reads in the profile fit. Report unresolved reads alongside selections. The selected share does not measure the ancient fraction.

| Input or option | Selection rule |
|---|---|
| DS directory run | [Overlaps and sequence context](#double-stranded-libraries) |
| SS directory run | [Sample score and possible witness recovery](#single-stranded-libraries) |
| `--ss-overlap --library-type ss` | [SS overlaps alone](#using-ss-overlaps) |
| `--joint-split` with declared DS or SS | [Held-out end fits with direct witnesses](#joint-evidence) |
| Named `--out-damaged` and `--out-undamaged` files | [Sample score for either preparation](#model-files) |

## Double-stranded libraries

The [DS directory command](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/profile.cpp#L416-L442) uses `--read-damage` with `--ct-policy context`. Reverse-complementing the 3′ end turns G→A into C→T. An overlapping read covering a site is a witness. It can come from a different molecule or genome.

### Finding a partner

[Eligible sequences](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/ds_rank.cpp#L103-L127) contain 30–300 uppercase ACGT bases. The [minimum span](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/ds_rank.cpp#L734-L740) $m$ starts at 17 and increases by one for each threshold 32,000, 128,000, 512,000, … strictly below the eligible count. The [search](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/read_damage.inc#L67-L98) starts six bases in, also trying ten for $m\le21$. The extended CT search tries offsets 2, 4, 12 and 16 at $m-2$.

[Candidate ranking](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/ds_rank.cpp#L813-L847) takes the best span $s=\max_l(l-4d_l)$ over prefixes of length $l$ with $d_l$ disagreements, scanning while the previous mismatch count is at most five. Require $s\ge m-2$. Hold out $w$ sites up to the start offset, capped at 12. Rank by $8\min(m+6,s)+2w$, then span, held width, start and witness index. [Paired observations](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/ct_witness.inc#L5-L65) need Q20 on both bases. The [fit](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/ct_recovery.hpp#L59-L95) requires $s\ge m$.

<a id="does-the-library-support-an-excess"></a>
### Library support

The [extended fit](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/ct_recovery.hpp#L155-L225) pools ends by offset $j$. For witness C, count opportunities $n_j$ and query T hits $y_j$. Let $B$ count A↔G disagreements among $M$ control observations with witness A or G.

$$
b=\frac{B+1}{M+360},\quad w_j=e^{-j/3.5},\quad
Z=\frac{\sum_j w_j(y_j-bn_j)}
{\sqrt{1+1.6b\sum_j w_j^2 n_j}}.
$$

Compare hits and opportunities in offsets 0–3 ($E$) and 6–11 ($I$). For $r=n_E/n_I$,

$$
S=\frac{y_E-r y_I}{\sqrt{1+y_E+r^2y_I}}.
$$

For unpaired sites compare 0–3 with 7–11. In each band $f=(T+0.5)/(C+T+1)$ and $v=f(1-f)/(C+T+1)$. The gradient $G=(f_E-f_I)/\sqrt{v_E+v_I}$ is zero if either band is empty.

* Require 500 eligible reads, 120 opportunities, 12 hits and three hits per end. The hit fraction must reach $b+0.015$, with $b\lt0.04$ and $Z\ge5$.
* Require $S\gt0$ and either $G\ge3$ or $S\ge4$.
* If $n_I\lt0.1n_E$, require a pooled two-proportion score of at least 4 comparing 0–1 with 3–5. Keep the original slope and gradient rule only if $n_I\gt0$.

**Mammoth preview.** In `ct_recovery`, 17,567 hits in 823,853 opportunities give 2.13%, below the 3.25% threshold ($0.01752+0.015=0.03252$). The extended fit was inactive (`applied: false`). Read the [six-position fit](#when-the-extended-fit-fails) for this run.

### Fitting the conversion curve

The [decay search](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/ct_recovery.hpp#L228-L253) tries $\tau=1.5,2,\ldots,8$ bases in half-base steps. For $u_j=e^{-j/\tau}$,

$$
D=\sum u_j(y_j-bn_j),\quad H=\sum n_j u_j^2,\quad
A=\left[\frac{D}{H+1}\right]_{0.01}^{0.70}.
$$

Maximize $2AD-A^2H-\tfrac12\log^2(\tau/3.5)$, where $[x]_a^b$ clips to $[a,b]$. For marginal rate $a_j=A u_j$, set $d_i=(1-b)a_i$, $\mu_i=b+d_i$. The [mixture fit](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/ct_recovery.hpp#L253-L266) pairs witness-C sites on the same read with hit indicators $Y_i$.

$$
U=\sum_{i\lt j}(Y_i-\mu_i)(Y_j-\mu_j),\quad
V=\sum_{i\lt j}d_id_j.
$$

Positive covariance raises the susceptible component’s rate $h_j$. Its weight $F$ differs from the [profile fraction](Damage.md#ancient-fraction-estimation-json-only).

$$
F=\left[\frac{1}{1+\max(0,U+10)/(V+10)}\right]_{\max(0.18,A/0.92)}^1,\quad
h_j=\frac{a_j}{F}.
$$

<a id="what-does-a-t-contribute"></a>
### Scoring terminal bases

The [read score](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/ct_recovery.hpp#L298-L358) uses interior GC excluding eight bases per end. For length $L$, $g=[(GC+14)/(L-16+28)]_{0.18}^{0.82}$ and $o=g/(1-g)$. Per end, count agreements $a$, reverse T→C mismatches $r$ and other mismatches $d$ excluding both directions. For witness C and query T with qualities capped at Q34,

$$
\begin{aligned}
J&=[m-s-0.55a+2.7d+1.6r]_{-8}^{6},\\
\epsilon_j&=\left[\max(0,b-0.002)+0.0002+0.006\thinspace 4^J+0.0005d^2
+0.46\left(10^{-Q/10}+10^{-Q_w/10}/o\right)\right]_{10^{-6}}^{0.5}.
\end{aligned}
$$

Multiply across both ends, skipping query bases below Q20. Empty products equal one.

$$
I=\prod_{\text{query C}}(1-h_j),\quad
O=\prod_{\text{unpaired T}}(1+h_j o),\quad
C=\prod_{\text{hits}}\left[1+h_j(1/\epsilon_j-1)\right],\quad
R=\prod_{\text{hits}}(1-h_j).
$$

With $H=IOC$ and $D=H+(1-F)/F$, the high-rate, witnessed and any-event scores are

$$
P_{\rm high}=H/D,\qquad P_{\rm witness}=(H-IOR)/D,\qquad
P_{\rm any}=(H-IR)/D.
$$

**Example.** One unpaired T with $h=0.2$, $o=1$ and $F=0.5$ gives $P_{\rm witness}=0$ and $P_{\rm any}=0.2/2.2$ before context adjustment.

### Reads without a partner

[Context training](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/ct_context.inc#L81-L126) needs 500 usable reads at stride $\max(1,\lceil N_{\rm input}/60000\rceil)$. For interior GC count $g_i$ and length $n_i=L_i-16$, let $\mu$ be the mean of $g_i/n_i$ clipped to $[0.06,0.94]$, and $m_2$ the mean of $g_i(g_i-1)/(n_i(n_i-1))$.

$$
t=\left[\frac{\mu(1-\mu)}{\max(0.0001,m_2-\mu^2)}-1\right]_6^{400},
\qquad p(g,n)=\left[\frac{g+t\mu}{n+t}\right]_{0.06}^{0.94}.
$$

[Prediction](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/ct_context.inc#L127-L163) adds Q20 G to $g$ and purines to $n$ over eight sites per oriented end. Replace $o$ with the odds of $p(g,n)$. Seven neighbours, with C/T sharing a category, give a [context multiplier](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/ct_context.inc#L33-L80). Interior training omits ten bases per end. At depth $k$ fewer than three observations inherit the parent multiplier $f_0$. Otherwise use odds $u$ of the mean expected C probability and $c$ observed C calls among $n$ sites.

$$
p_k=\frac{c+(40+20k)f_0u/(1+f_0u)}{n+40+20k},\qquad
f=\left[\frac{\mathrm{odds}([p_k]_{0.06}^{0.94})}{u}\right]_{0.2}^{5}.
$$

With no paired sites, recompute $P_{\rm any}$ using $1+ofh_j$ per T and capping $h_j$ at 0.95. The [cutoff](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/ct_context.inc#L192-L218) bins new scores at $j=\lfloor K P_{\rm any}\rfloor$, $K=65536$. Sum $2K-j$ over original scores at least 0.65. Admit whole bins of new scores at least 0.65 from highest down. If the next bin exceeds this sum, raise the cutoff to $(j+1)/K$.

[Extended selection](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/ct_recovery.hpp#L423-L431) uses the any-event score, normally at 0.65. Unselected reads with no masked sites and risk at most 0.20 enter the remainder. Others stay unresolved. If fewer than half the eligible reads have six-position partners, the [sparse overlap check](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/read_damage.inc#L597-L613) withholds selections with witnessed support below 0.65.

### When the extended fit fails

The [six-position fit](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/read_evidence.hpp#L152-L194) treats ends separately. At each offset 0–5, $n_X$ counts partners carrying $X$, $y$ counts C→T hits and $B$ counts A↔G disagreements.

$$
s=\frac{0.65n_C+0.35n_T}{n_A+n_G+100},\qquad
E=(B+0.5)s,\qquad V=E(1+s).
$$

For $n_C\gt0$, set $b=[E/n_C]_{10^{-6}}^{0.49}$. The [end score](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/read_evidence.hpp#L239-L316) sums $w_j(y_j-E_j)$ with $w_j=e^{-j/3.5}$ and divides by $\sqrt{0.25+\sum w_j^2V_j}$. Pool ends with 0.5 replacing 0.25. For bands 0–2 and 3–5 with ten opportunities each, let $Y$ sum $y-E$, $W$ sum $V+\max(0,y-E)$ and $r$ be the outer to inner opportunity ratio.

$$
S=\frac{Y_E-rY_I}{\sqrt{0.25+W_E+r^2W_I}}.
$$

For $\tau=1,1.25,\ldots,12$, reuse $D,H$ with $E_j$ replacing $bn_j$ and $n_C$ as support. Maximize $D^2/H$ for positive $D,H$ and set peak $\min(0.90,D/H)$.

An end needs a positive fit, 500 eligible reads, 150 opportunities, eight hits and expected background below 10% of opportunities. It passes alone at score 7 and shape 3.5. Otherwise require positive shape and bilateral support.

* Joint score at least 5, both end scores at least 2 and summed shape at least 3.5.
* Alternatively, joint score at least 7, both end scores at least 3.5, both shapes positive and [unpaired gradient](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/read_evidence.hpp#L216-L238) at least 3.5. The same bands need 100 unpaired C/T calls each per end.

For [pair sums](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/read_evidence.hpp#L325-L357) $U,V$ use site-specific noise. Sum $W=\sum_{i\lt j}\mu_i(1-\mu_i)\mu_j(1-\mu_j)$. With 100 or more pairs and $V\gt0$, set $x=\max(0,(U-2\sqrt{W+1})/(V+1))$, else $x=0$. Then $F=\max(0.02,\max_j a_j/0.95,1/(1+x))$.

In the [likelihood product](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/read_evidence.hpp#L422-L491) $L=\prod_j L_j$, a witnessed T contributes $1+h_j(1/b_j-1)$, a witnessed intact C contributes $1-h_j$ and other sites contribute one.

$$
P_{\rm high}=\frac{FL}{FL+1-F},\qquad
P_{\rm witness}=P_{\rm high}\left(1-\prod_{\text{hits}}\frac{1-h_j}{L_j}\right).
$$

For risk, include unpaired T sites with factor $1-\min(0.99,u_j/F)$, using the [unpaired contribution](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/read_evidence.hpp#L359-L405) $u_j$ adjusted for competing channels. Select at witnessed support 0.80 or higher. With no masked active site and risk at most 0.20 assign the remainder. Missing evidence, inactive CT and intermediate calls leave reads unresolved.

`fqdup split --read-damage --help` lists alternatives. Experimental [`--ct-policy inward`](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/ct_inward.inc#L3-L63) retries unsupported fits with noise at least 0.04 and 500 eligible reads. It extends short spans inward, then checks compatible purine or pyrimidine pairs outward. Only a supported retry replaces the fit. `--ct-min-event` accepts 0.65–1 (default 0.65).

## Single-stranded libraries

SS uses C→T at both ends. Directory mode estimates the [sample score](#model-files) from the input. Out-of-range reads remain unresolved. Without a usable prior, [witness recovery](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/split.cpp#L267-L281) can still select reads unless depleted purines block it.

### When the sample score is unavailable

The [search](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/ss_witness.inc#L99-L209) uses reads of at least 30 bases. Immediately inward of each 12-base end window, take a unique Q20 18-mer with at least ten distinct triplets. The index stops at two million keys. Search both orientations. Require Q20 on both bases, witnesses at least six bases from an end and agreement among witnesses. Reject ends with mismatches other than C→T.

For a fully checked window with one isolated C→T at offset $j$, let $\mathcal C$ contain all precursor C positions. Its [decay contribution](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/ss_witness.inc#L44-L75) is

$$
l_j=\log\left(0.25+0.75
\frac{|\mathcal C|e^{-j/3}}{\sum_{k\in\mathcal C} e^{-k/3}}\right).
$$

Each end needs $\sum l_j-\max(0,\max l_j)\gt3$. Let $O,I$ count isolated hits at 0–5 and 6–11, $n=O+I$ and $m$ count a competing substitution. Apply the [end contrasts](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/ss_witness.inc#L9-L98) and [selection rules](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/ss_witness.inc#L153-L235) in order.

* **Usual.** Both ends need decay and $O-I\gt4\sqrt n$. Require $n-m\gt5\sqrt{n+m}$ for every alternative, or on both ends beat the reverse substitution at that cutoff and outnumber all other mismatches combined. Require at least five checked positions and either multiple hits or a first hit at $j\lt4$ ($j\lt2$ if other isolated mismatches predominate).
* **Sparse.** Require decay, 40 isolated hits total, 12 per end and $n-1\gt m+2\sqrt{n-1+m}$ for every alternative on each end. Check all 12 positions. Require first hit at $j\lt3$ ($j\lt1$ in noisy data), or several hits starting at $j\lt4$.
* **Pooled.** Remove one outer hit per end. Require outer excess and substitution comparisons at multipliers 3 and 3 per end, 4 and 5 pooled. Check all 12 positions and require several hits starting at $j\lt4$.

Other reads remain unresolved.

### Using SS overlaps

```bash
fqdup split -i ss.fq.gz -o ss-overlaps --library-type ss --ss-overlap
```

This [separate mode](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/ss_overlap.inc#L6-L52) implies `--preserve-ends` and excludes `--joint-split`. Limits are 250,000 records and 50 million bases. Blocked or over-limit runs leave all reads unresolved. The remainder stays empty.

[Filter](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/ss_overlap.cpp#L792-L830) to unambiguous 30–1,000 bp reads with unique cores after removing six bases per end. The [five-fold search](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/ss_overlap.cpp#L36-L150) skips 9-mers occurring over 24 times and needs 18 aligned positions.

[Training](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/ss_overlap.cpp#L294-L339) estimates divergent overlap weight $\pi$ from length $l$ and interior mismatch count $d$. For sparse edges, $t$ counts C↔T changes and $n$ counts C/T bases. The transition multiplier and scoring weight are

$$
\beta=\max\left(1,\frac{10+\sum t}{10+\sum nd/(3l)}\right),\qquad
v=\frac{\pi\thinspace 0.022^d\thinspace 0.978^{l-d}}
{\pi\thinspace 0.022^d\thinspace 0.978^{l-d}+(1-\pi)\thinspace 0.002^d\thinspace 0.998^{l-d}}.
$$

The [column error](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/ss_overlap.cpp#L278-L288) $a$ is the sum of base error probabilities divided by three. For alignment risk $\rho$, normalize weights $1/(1+\rho)$ by the larger of one and their site sum. The [scoring noise](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/ss_overlap.cpp#L375-L380) is

$$
r=\min\left(0.25,\frac{a+(0.02/3)v\beta+0.25\rho}{1+\rho}\right).
$$

During [fitting](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/ss_overlap.cpp#L335-L365), use the capped search’s relative likelihood for $v$. Add reverse excess $\max(0,\sum w(\mathbf1_{\rm query\ C}-r)/(250+\sum w))$ from witness T sites with weights $w$, capping $b$ at 0.25. For witness C and query T indicator $Y$, fit each end over $A=0,0.005,0.01,0.02,0.035,0.05,0.07,0.095,0.13,0.18,0.25,0.35$.

$$
p=b+(1-b)Ae^{-j/3},\qquad
l_e(A)=\sum w[Y\log p+(1-Y)\log(1-p)].
$$

Likelihood weighting gives end amplitudes and bilateral evidence.

$$
A_e=\frac{\sum_{A\gt0}A e^{l_e(A)}}{\sum_{A\gt0}e^{l_e(A)}},\qquad
b_e=\log\frac{\sum_{A\gt0}e^{l_e(A)}}{11e^{l_e(0)}},\qquad
B=\prod_e\frac{1}{1+\exp(-[b_e]_{-100}^{100})}.
$$

[Site votes](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/ss_overlap.cpp#L367-L401) require witness C, query T, query error at most 0.01 and column error at most $0.02/3$. For $j=0,\ldots,5$, $h_j=A_e e^{-j/3}$.

$$
v_j=\sum_{\rm witnesses}w\frac{h_j}{h_j+(1-h_j)r},\qquad
z=B\left[1-\prod_j(1-\min(0.999999999,v_j))\right],
$$

The product spans both ends. For one supported site, multiply likelihood factors at other positions. With $h'=\min(0.75,2h)$, C contributes $1-h'$ and T contributes $1+Rh'$. $R$ is the interior C/T ratio with one added to each count, excluding 12 bases per end. Multiply odds $z/(1-z)$ by $2L/(1+L)$ for product $L$. Halve for a conflicting mismatch at least six bases inside the witness. Convert odds $a$ to $a/(1+a)$ and select at or above

$$
0.975-0.020\left[\frac{\pi-0.05}{0.40}\right]_0^1.
$$

The [graph replaces pair scoring](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/ss_overlap.cpp#L828-L862) only with [support](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/ss_overlap.cpp#L258-L289) of at least 0.20, median divergent weight at least 0.15 and a passing [quartet check](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/ss_overlap.cpp#L464-L484). Otherwise direct matches can rescue unselected reads.

[Direct or graph evidence](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/ss_overlap.cpp#L750-L788) uses a Q20 T and 2–8 unique direct matches with risk at most 0.01, or 1–8 graph matches. Among the first four ranked matches require two Q20 C calls for direct evidence or one for the graph. For [site likelihoods](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/ss_overlap.cpp#L635-L749) $s_j$, require $Bs_j\ge0.980$ at one direct site or $B(1-\prod_j(1-s_j))\ge0.984$ across graph sites.

## Joint evidence

`--joint-split` requires a declared preparation. It combines independent terminal fits with direct witnesses. For a known DS library, run

```bash
fqdup profile -i paired/merged.fq -o joint-preview --joint-split --library-type ds
fqdup split -i paired/merged.fq -o joint --joint-split --library-type ds
```

Use `ss` for single-stranded input. This mode preserves ends. [Queries](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/joint_split.inc#L115-L144) are limited to 1,000,000 reads and 100,000,000 bases. [Eligible reads](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/terminal_model.cpp#L55-L61) span 30–1,000 bases. The first and last seven bases must be ACGT at Q20 or higher. Interior N calls are allowed. Read 3′ backwards, complementing for DS only.

### Fitting the ends on other reads

[Five folds](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/terminal_model.cpp#L264-L331) keep [identical cores together](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/sequence_context.inc#L3-L30). For each nonempty held-out fold, train the interior on the next two folds cyclically and the terminal model on the other two. Each training pair needs 1,000 observations.

For exposed fractions $u=0.10+0.15i$, $i=0,\ldots,6$, let $b$ be the interior product probability after shifting log odds by $\gamma_{ek}\in[-4,4]$ at end $e$, offset $k=0,\ldots,4$. For peak $0\le x_e\le0.95u$ and persistence $0.1\le r\le0.99$, use $d=x_e r^k/u$ in the matching channel and zero otherwise. [Phred error](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/terminal_model.cpp#L80-L100) and [product probabilities](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/joint_fit.inc#L26-L79) give

$$
a=10^{-Q/10},\qquad \epsilon=\frac{a}{3-2a},\qquad
p_0=\epsilon+(1-2\epsilon)b,\qquad
p_1=p_0+(1-2\epsilon)(1-b)d.
$$

For product indicator $Y$ put $P(p)=p^Y(1-p)^{1-Y}$. Multiply sites within each end before mixing, then average the two GC values $g$ for fragment $i$.

$$
L_i=\frac12\sum_g\prod_e
\left[(1-u)\prod_k P(p_{0,iegk})+u\prod_k P(p_{1,iegk})\right].
$$

For each $u$ maximize the penalized log likelihood

$$
J_u=\sum_i\log L_i-\tfrac12\left(8\sum_e x_e^2+
16(r-0.70)^2+4\sum_{e,k}\gamma_{ek}^2\right).
$$

[Optimization](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/joint_fit.inc#L82-L122) requires predicted improvement below $10^{-5}$ within 256 iterations. [Grid weights](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/terminal_model.cpp#L238-L255) are proportional to $\exp(J_u-\max J)$, with endpoints halved before normalization. The [fold average](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/terminal_profile.hpp#L18-L34) requires settled fits.

$$
q_{fe}(k)=\sum_u w_u x_{e,u}r_u^k,\qquad
\bar q_e(k)=\frac15\sum_f q_{fe}(k).
$$

### Checking the precursor

The [overlap search](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/joint_split.inc#L149-L215) tests offsets 0–4 with an exact Q20 16-mer at 5–20 and controls 9–13 with 14–29. Skip self matches and seeds with over 64 queries or witnesses. Extend inward at Q20 before the last five bases. One disagreement needs 31 exact matches. Test Q20 sites at least five bases into the witness, allowing agreement or C opposite T. Exact interior matches including seed plus usable window sites must reach 19.

[Count trials](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/joint_split.inc#L232-L259) at Q30 on both reads with unanimous precursor C and query C/T. T counts as a hit. For terminal and control hits and trials $(y_t,n_t),(y_c,n_c)$, the [pooled test](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/joint_split.inc#L70-L79) needs positive denominators and variance. Unless depletion blocks the end, [enable it](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/joint_split.inc#L263-L280) when

$$
p=\frac{y_t+y_c}{n_t+n_c},\qquad
\frac{y_t/n_t-y_c/n_c}{\sqrt{p(1-p)(1/n_t+1/n_c)}}\ge4,\qquad
0\lt\bar q_e(0),\qquad \bar q_e(4)\le\bar q_e(0)/2.
$$

Group controls by whether at least 24 other positions support the match. For $y_g$ hits in $n_g$ trials, use

$$
c_0=\frac{y_c+1}{n_c+2},\qquad c=\frac{y_g+100c_0}{n_g+100}.
$$

One hit at an enabled end [selects the read](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/joint_split.inc#L282-L305) when its fold gives

$$
q=q_{fe}(k)\ge\max\left(\frac{q_{fe}(0)}4,4(1-q)c\right).
$$

**Example.** With $c=0.01$ the noise cutoff is $0.04/1.04\simeq0.0385$. A peak of 0.20 raises the requirement to 0.05, so 0.04 fails.

The remainder requires both ends enabled and unanimous Q30 product support at every Q20 candidate product. Reads with no candidate products also pass. Other unselected reads stay unresolved.

### Recovery with additional witnesses

Add `--witness-fastq other.fq.gz` to both commands for merged reads from the same specimen, extract, treatment and preparation. The [supplement](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/joint_split.inc#L82-L114) must be a separate regular file with 30–1,000 ACGTN bases per read and Phred+33 qualities. Exact and reverse-complement copies add no evidence. The first copy supplies qualities. An empty usable set, over two million distinct witnesses or over 200 million witness bases gives an error.

Keep the query fit and primary calls fixed. Recompute repetitive seeds and controls. [Recovery](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/joint_split.inc#L298-L325) requires two qualifying sites (possibly one witness) or offset zero confirmed by two distinct witnesses with different alignment starts. Only unresolved queries can move to `recovered.fq.gz`. In `witness_fastq` add `two_sites` and `replicated_first_base_only`. `no_query_precursor_hit` can overlap these counts.

## Model files

Named outputs use the sample classifier. Use `-o DIR` to reproduce a directory preview.

```bash
fqdup profile -i paired/merged.fq --library-type ds --model-bin-out sample.bin
fqdup split -i paired/merged.fq --model-bin sample.bin \
    --out-damaged damaged.fq.gz --out-undamaged undamaged.fq.gz \
    --out-unresolved unresolved.fq.gz
```

Alternatively pair `--damage-json-out` with `--damage-json`. Supply one model. The [digest check](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/split.cpp#L114-L204) rejects different input unless bypassed with `--allow-model-mismatch`. Explicit preparation must agree with the saved call. Unknown preparation gives unresolved reads and `NA` in `FQDUP_SPLIT_SCORES`. `--unresolved-as-undamaged` changes only the destination.

Direct estimation samples 5,000,000 records (`--damage-deam-sample 0` uses all). [Refitting](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/split.cpp#L150-L192) tries the full file if the limit was reached, the larger end exceeds 0.02 and the state is neither `DETECTED` nor `LOW_ABUNDANCE`. Named outputs omit reads outside `--min-length` and `--max-length` (defaults 16 and 0, no upper bound). Only the sample fit enters scoring.

### Scoring one fragment

The [score table](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/lsd_accumulator.cpp#L84-L115) covers offsets $0,\ldots,\min(5,L)-1$. Use T/C for event $Y=1/0$ at 5′ and SS 3′, A/G at DS 3′. Ignore case, quality and other bases.

[Amplitude](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/lsd_accumulator.cpp#L11-L36) $d$ uses `mixture_d_damaged` if converged and above 0.01, else the larger end `dmax`. If both 5′ context amplitudes exceed 0.01, the next base selects CpG for G and non-CpG otherwise. Set $s=2d_{\rm context}/(d_{\rm CpG}+d_{\rm nonCpG})$, otherwise $s=1$, including 3′. Clip probabilities to $[10^{-10},1-10^{-10}]$ before taking natural logs.

$$
p_0=b_e,\qquad p_1=b_e+(1-b_e)d s e^{-\lambda_e j},\qquad
\ell=\sum_{e,j}\left[Y\log\frac{p_1}{p_0}+(1-Y)\log\frac{1-p_1}{1-p_0}\right].
$$

<a id="which-prior-enters-the-decision"></a>
### Sample prior and decision

Start with [co-occurrence](Damage.md#estimating-the-fraction-from-co-occurrence) $\pi_c$ in `DETECTED` or `TRACE`. The [conversion estimate](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/read_ancient_llr.cpp#L478-L552) uses interior $b=T/(T+C)$ or the last rate if unavailable. Let $a$ be peak 5′ T over 0–4 minus $b$. Require positive excess at least twice the positive standard deviation of context T rates from offset 8 onward.

$$
D=\left[\frac{a}{\pi_c(1-b)}\right]_0^1.
$$

For positive $D$ and bulk amplitude $A=\max(d_5,d_3)$, the [prior and limits](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/read_ancient_llr.cpp#L753-L780) use bulk standard error $\sigma$, falling back to $0.2A$.

$$
\pi=[A/D]_0^1,\qquad
\pi_{\pm}=[(A\pm1.96\sigma)/D]_0^1.
$$

The [channel screen](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/read_ancient_llr.cpp#L29-L74) pairs 16 5′ C→T and reverse-complement 3′ G→A excesses. The mean must exceed 0.015 and mean absolute difference must stay below half that mean for DS or an [absolute 0.15 for SS](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/damage_estimate.hpp#L56-L64). When valid, [difference-in-differences](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/read_ancient_llr.cpp#L617-L621) must reach 0.010 at 5′ for SS or the weaker end for DS. A lower limit above 0.005 gives `DETECTED`, otherwise an upper limit reaching 0.005 gives `TRACE`.

[`LOW_ABUNDANCE` recovery](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/read_ancient_llr.cpp#L640-L750) can use difference-in-differences after a failed screen or the usable DS end opposite an artifact. Its relative error is $\sqrt{(\sigma/A)^2+(0.035/D)^2}$. The single-end route needs a lower limit above 0.005, $A\ge0.04$ and 200 opportunities, or independent difference-in-differences support.

For these states or `ANCIENT_CPG`, [eligibility](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/damage_estimate.hpp#L141-L158) still requires a positive point estimate. With known preparation, clip the prior to $[10^{-6},1-10^{-6}]$. Except for `LOW_ABUNDANCE`, [compare](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/split.cpp#L208-L265) the single-precision score with the cutoff for `--split-threshold` $\tau$.

$$
\ell\ge\tau-\log\frac{\pi}{1-\pi}.
$$

**Example.** At the default $\tau=0$, a prior of 0.10 requires a likelihood ratio of at least 9. At 0.50 a ratio of 1 suffices. `LOW_ABUNDANCE` takes the top $\lfloor\pi N\rfloor$ of $N$ eligible reads, breaking ties in [input order](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/split.cpp#L324-L361). It requires $\tau=0$.

## Interpreting the length bins

[Binary model bins](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/damage_profile_lengthstrat.cpp#L265-L296) separate positive scores from other reads. At each end and offset let $T,t$ count informative bases and events overall, $D,d$ in the positive group. The [diagnostic frequencies](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/split_diagnostic.hpp#L16-L25) are

$$
p_+ = \frac{d}{D}, \qquad p_- = \frac{t-d}{T-D}.
$$

Fewer than 100 informative sites in either group gives two zeros. Otherwise clip each frequency to $[0.0001,0.9999]$ and store $\log(p_+/p_-)$ and $\log((1-p_+)/(1-p_-))$. The 5′ CpG slots repeat pooled 5′ values. These contrasts reuse classification data and cannot validate the calls independently.

[Return to the tutorial](Shotgun-and-capture.md) · [All commands](Usage.md)
