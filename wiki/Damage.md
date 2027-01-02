# fqdup profile

Let's take the [horse SD67 capture library](Shotgun-and-capture.md). After merging we have 131,618 fragments. How many of them tell us what is happening at the ends? And if we see an excess of T at the 5′ end, can we put a number on the fraction of damaged reads?

```bash
fqdup profile -i paired/merged.fq -o preview
```

Open `preview/profile.html`. In the tutorial example 120,432 fragments entered the bulk fit. The other 11,186 were shorter than 30 bases. Keep them. We can still use them in [derep](Derep.md). If we quote a damage estimate for this library we should say which fragments contributed.

We get the values behind the plots in `preview/profile.json` and a preview of [split](Split.md) in `preview/report.json`. Use a fresh directory each time. For the rest of the exercise we want the counts as well, so let's name the files ourselves.

```bash
fqdup profile -i paired/merged.fq --json profile.json --tsv profile.tsv
column -t profile.tsv
```

[Terminal curve](#reading-a-terminal-curve) · [Library call](#library-type-detection) · [Paired inputs](#paired-end-mode) · [Damaged fraction](#ancient-fraction-estimation-json-only) · [Context tables](#context-resolved-damage-blocks-json-only) · [Output fields](#output)

## Options

Use one physical library at a time. With `-i` alone we can read the summary in the terminal. Add `-o DIR` to keep the reports. Leave out `-o` for paired input and individual exports. The [split options](Split.md) for preserving ends and using overlaps also apply to the directory preview.

| Flag | Use | Default |
|---|---|---|
| `-i FILE` | Single-end or merged FASTQ, plain or gzip | Required for directory output |
| `-1 FILE -2 FILE` | Unmerged R1 and R2 FASTQ files | — |
| `-p N` | Worker threads | Available hardware threads, capped at 8 for the simple command |
| `--library-type auto\|ds\|ss` | Interpret the 3′ end according to the preparation | `auto` |
| `--mask-threshold FLOAT` | Excess cutoff for the TSV mask, strictly between 0 and 1 | 0.05 |
| `--tsv FILE` | Export per-position frequencies and denominators | — |
| `--json FILE` | Export the profile | — |
| `--json-level summary\|standard\|full` | Requested JSON detail level | `standard` |
| `--html FILE` | Write a self-contained HTML report | — |
| `--count-table-json FILE` | Write stop-channel count tables as JSON Lines | — |
| `--length-bins SPEC` | Use `auto`, `off`, a number of quantile bins or comma-separated edges | `auto` |
| `--adapter-scan-reads N` | Sample reads for adapter detection, with 0 for all reads | 1,000,000 |
| `--damage-summary FILE` | Write a binary library profile for [DART](Shotgun-and-capture.md#damage-aware-read-translation-with-dart) before deduplication | — |
| `--damage-json-out FILE` | Export the scalar model for `split --damage-json` | — |
| `--model-bin-out FILE` | Export the full model for `split --model-bin` | — |
| `--subst-in FILE` | Load external `.bsubst` counts, repeatable | — |
| `--no-oxog` | Disable the additional 8-oxoG analysis on merged input | Analysis on for merged input |
| `--min-length N`, `--max-length N` | Length filters in bases for individual exports, 0 removes the corresponding bound | 0, 0 |

The adapter scan samples a prefix. If we have sorted the file by length or quality we can use `--adapter-scan-reads 0`. Matching stubs can be clipped for profiling. When all the records carry intact fqdup merge tags with the original length and full span, the wrapper preserves the ends. For directory output we can request `--preserve-ends` explicitly. Keep the treatment of the ends the same when comparing runs. The two split model exports require a replayable single-end file.

A positive `--min-length` below 30 allows a separate short-fragment calculation from $\max(16,\text{min-length})$ through 29 bases. It leaves the 30-base cutoff for the bulk fit in place.

## Reading a terminal curve

Pick the first row of `profile.tsv`. For a read of length $L$, offset $j$ refers to index $j$ from the left and $L-1-j$ from the right, with $j=0,\ldots,14$. For the three possible observations, count the indicated bases at that end and position.

$$
f_{5j}=\frac{T_{5j}}{C_{5j}+T_{5j}},\qquad
f_{3j}^{DS}=\frac{A_{3j}}{G_{3j}+A_{3j}},\qquad
f_{3j}^{SS}=\frac{T_{3j}}{C_{3j}+T_{3j}}.
$$

DS means double-stranded and SS single-stranded. Call the denominator $n_j$. If 150 reads reach the first base and only 90 carry C or T, we have 90 observations for the 5′ curve. The TSV writes `-1` below 100 observations. Leave those values out of averages.

Where do we measure the background? On each merged fragment we pool A, C, G and T counts over the half-open interval

$$
\left[\max(15,\lfloor L/3\rfloor),\ \min(L-15,\lfloor 2L/3\rfloor)\right).
$$

A 60-base fragment supplies indices 20–39. A 30-base fragment supplies terminal observations and no interior positions. Let $u_X$ be the proportion of interior calls carrying base $X$ after pooling. With $[x]_a^b=\min(b,\max(a,x))$, the two initial fitted backgrounds are

$$
b_T=\left[\frac{u_T}{u_T+u_C+0.001}\right]_{0.001}^{0.999},
\qquad
b_A=\left[\frac{u_A}{u_A+u_G+0.001}\right]_{0.001}^{0.999}.
$$

The small addition is on the frequency scale. Check how much interior sequence we have before interpreting a fit to very short molecules.

### Fitting the decrease towards the interior

Suppose we count 60 T and 40 C at offset zero and have $b_T=0.48$. We get $f_{50}=0.60$ and an excess of 0.12. We still have no way of knowing which of those 60 T calls, if any, were originally C.

The initial fits in libtaph use T at 5′ and A at 3′. Once the preparation is resolved, SS gets a separate 3′ T fit by the same procedure. For background $b$, frequency excess $A$ at zero and rate $\lambda$ in inverse bases, we predict

$$
\hat f_j=b+A e^{-\lambda j},\qquad j_{1/2}=\frac{\log 2}{\lambda}.
$$

With $A=0.12$ and a half-distance of two bases we expect 0.54 at offset 2. Let's see why the fitted curve can miss the first point.

1. Start with $\lambda=0.2$ and $A=\max(0,f_1-b)$ if $n_1\ge100$, otherwise zero. Fewer than five covered offsets among 1–9 returns these initial values and an error sentinel of 1.
2. If $A>0.01$, take offsets 1–9 with $n_j\ge100$ and $f_j-b>0.005$. Set $w_j=n_j$ and $y_j=\log(f_j-b)$. With weighted means denoted by bars, the slope and intercept are

$$
s=\frac{\sum_j w_j(j-\bar j)(y_j-\bar y)}
        {\sum_j w_j(j-\bar j)^2},\qquad a=\bar y-s\bar j.
$$

3. Fit only if $\sum w_j$ times the slope denominator exceeds $10^{-6}$. Use $\lambda=[-s]_{0.05}^{0.5}$ and accept $e^a$ as the amplitude if $0<e^a<1-b$. Otherwise retain the initial amplitude. Bound the resulting amplitude to $[0,1-b-0.001]$.
4. Check the residuals on the frequency scale over covered offsets 1–14. The reported error is

$$
\mathrm{RMSE}=\sqrt{\frac{\sum_j n_j(f_j-\hat f_j)^2}{\sum_j n_j}}.
$$

Offset zero never enters that regression. To check for a displaced peak, libtaph compares the unsmoothed terminal and interior fractions. Write $E_j$ for their difference. Either $E_0<-0.005$ with $E_1>0.01$, or $E_1>0.02$ with $E_1-E_0>0.03$, flags a gap. At 5′ an excess of G above 0.07 also flags the first base. At 3′ the A fraction among A and G can instead exceed the pooled fraction at 1–4 by more than 0.05. Look at `position_0_artifact_5prime` and `fit_offset_5prime` in the [context evidence](#damage-context-profile-json-only).

### Paired-end mode

```bash
fqdup profile -1 R1.fq.gz -2 R2.fq.gz \
    --json paired.json --html paired.html
```

We use R1 for the 5′ end and its middle for the background. Complementing the start of R2 puts the 3′ end in fragment orientation. Running the mates separately would count both starts as 5′.

Both mates need at least 30 bases. For every candidate insert length $m$ from 15 through the shorter mate length, compare the first 15 R2 bases with the reverse complement of R1 indices $[m-15,m)$. An N counts as a mismatch. At most three mismatches at any candidate length excludes the pair as possible read-through. Check `library_call.bic.pe_short_insert_skipped`. A genuine repeated motif can pass this screen.

### Library-type detection

```bash
jq '.library_call.bic' profile.json
```

For the horse example we want to know why the profile suggests SS. Look at `library_bic_winner_model`, `library_bic_second_model` and `library_bic_margin`. Then compare the final call with the laboratory record. The preparation determines whether we look for A among G and A or T among C and T at 3′.

The comparison uses four observations. We fit 5′ T and 3′ A decays, a 3′ A spike at zero and a 3′ T decay. The T channels use $b_T$ and the A channels $b_A$. With start $s=1$, last offset 10 and the initial 5′ decay rate, put $x_j=e^{-\lambda(j-s)}$. For each decay we need at least three offsets with $n_j\ge100$. The spike fits offset zero alone with the same coverage floor. For the symmetric DS fit we pool the first two decays, keeping a separate background for each and requiring support on both sides.

$$
A_s=\left[\frac{\sum n_j x_j(f_j-b)}{\sum n_j x_j^2}\right]_0^{1-\max(b)-0.001},
\qquad p_j=[b+A_s x_j]_{0.001}^{0.999}.
$$

Here $\max(b)$ is the larger background for the shared fit. For $k_j=n_jf_j$ and $N=\sum n_j$ the binomial log likelihood and the two scores are

$$
\ell(p)=\sum_j\{k_j\log p_j+(n_j-k_j)\log(1-p_j)\},
$$

$$
B_0=-2\ell(b),\qquad B_1=-2\ell(p)+\log N,\qquad \Delta=B_0-B_1.
$$

Positive $\Delta$ favours the decay. A flagged or inverted end allows the 5′ T or 3′ A fit to search starts through 3, including the minimum allowed start if later, and rates 2, 5 and 10 in addition to the initial rate. The 5′ G/A artifact screen can move that minimum inwards. We keep the largest $\Delta$ and count skipped prefix positions as background. The 3′ T comparison stays at start 1. The joint search omits the extra rates when the spike amplitude reaches 0.10 and its $\Delta$ exceeds the 5′ T value.

We add scores across channels, using background wherever a term is absent. A shared fit replaces both separate terms. The following names help us read the output.

| Candidate | Terms above background |
|---|---|
| `M_bias` | None |
| `M_DS_symm` | Shared 5′ T and 3′ A decay |
| `M_DS_spike` | 3′ A spike alone |
| `M_DS_symm_art` | Shared decay and spike |
| `M_SS_comp` | 3′ A decay and spike |
| `M_SS_orig` | 5′ and 3′ T decays |
| `M_SS_asym` | 5′ T decay and spike |

The symmetric DS candidate needs $\Delta_{A3}>\log 2$ and positive 5′ evidence to win the call. Its version with a spike requires the spike amplitude to be no larger than the 5′ T amplitude or a flagged 3′ first base. `M_SS_orig` requires positive 3′ T evidence. A spike of at least 0.10 counts on the SS side and admits `M_SS_asym` unless channel B is quantifiable with amplitude above 0.10. The full SS and asymmetric DS fits also appear in diagnostics. A raw winner can therefore differ from the eligible winner.

Lower scores win. The margin is second minus first. For the seven candidate slots, excluded candidates get a very large score. The relative weights are

$$
v_m=\exp\{\max(-80,(B_{\min}-B_m)/2)\},\qquad w_m=\frac{v_m}{\sum_r v_r}.
$$

A gap of 2 gives the second model about 0.37 times the weight of the first. The `p_*` fields pool weights by class. The spike can change class. A bias winner, missing fits, conflicting end patterns, depleted purines or a winning weight below 0.60 without a rescue can leave the call unknown. Protocol tags, symmetry and stop-context checks can also change the call. Inspect `library_bic_override_reason`. These weights describe competing models of the reads. We cannot use them as the probability that a particular protocol was used.

When we know the preparation we give `profile` and `split` the same `--library-type ss` or `--library-type ds`. An empty bulk fit retains an explicit declaration in the exported model. Otherwise an unresolved preparation stays unresolved.

### How much of the excess can we attribute to damage?

Let's go back to our 0.12 excess. Only the C part of the background can convert to T. If conversion alone accounts for the excess we would need $0.12/(1-0.48)\simeq0.231$ of those C bases to change. In general the raw rate is

$$
d_j=\max\left(0,\frac{f_j-b}{1-b}\right).
$$

For 5′ T and 3′ A, the implementation sets this to zero when $1-b\le0.1$. The SS 3′ calculation uses the interior T ratio with the 0.001 addition, requires a positive denominator and bounds the result to $[0,1]$. The end estimate normally uses offset zero. With a first-base artifact, inversion or a masked first position in the overhang fit we use the largest rate at 1–5.

The validation fit asks how much of the 5′ shift we could explain by composition alone. It uses three 5′ counts at each offset. We count T among C and T, A among G and A as a control, and TAA, TAG and TGA among those triplets and their CAA, CAG and CGA precursors. We omit a flagged offset zero. Both base channels need at least ten populated positions, at least 100 observations per populated position and at least 1,000 interior C or T observations for the T channel. The triplet channel drops out with 100 or fewer interior opportunities.

Let $r_j=e^{-\lambda j}$, let $a$ be a shared composition shift and let $\delta$ be the conversion amplitude. From the corresponding interior rates form $h_{Xj}=b_X+a r_j$, clipped to $[0.01,0.99]$ for bases and $[0.001,0.999]$ for stops. The fitted probabilities are

$$
p_{Tj}=h_{Tj}+(1-h_{Tj})\delta r_j,\qquad
p_{Aj}=h_{Aj},\qquad
p_{Sj}=[h_{Sj}+(1-h_{Sj})\delta r_j]_{0.001}^{0.999}.
$$

We sum the binomial log likelihoods across channels and positions. The grid uses ten rates from 0.05 to 0.50 in steps of 0.05 and 101 amplitudes from 0 to 0.60 in steps of 0.006. At each pair a 30-step golden-section search fits $a$ between −0.3 and 0.3. For $N$ total trials, compare the maximum with the best fit at $\delta=0$.

$$
\Delta_J=2(\ell_{\rm full}-\ell_{\delta=0})-\log N,\qquad
P_J=\frac{1}{1+\exp(-[\Delta_J/2]_{-80}^{80})}.
$$

A valid fit validates damage if $P_J>0.95$, $\Delta_J>10$ or the corresponding Bayes factor is infinite. Weak support ($P_J<0.05$ or $\Delta_J<-10$) with $a>0.02$ can flag an artifact and zero the amplitudes. A validated fit normally uses a valid GC-stratified weighted estimate or the joint $\delta$. With one inverted end it can use the other end alone. A valid but unvalidated fit with $P_J>0.5$ also prefers the GC or joint estimate. At lower support SS can retain the larger end and DS can lose the signal. Without a valid fit the fallback takes the mean, or with high asymmetry the larger end for SS and smaller for other calls. High asymmetry requires $d_5+d_3>0.04$ and $2|d_5-d_3|/(d_5+d_3)>0.5$. Check the source of the combined amplitude before treating it as an average.

### Does the result depend on fragment length?

For the length trend we need at least 50 damage-channel opportunities at every one of the 15 positions on both ends and 500 interior opportunities in a bin. Let $l$ index retained bins in order of increasing length, $e$ the end and $c=0,1$ the damage and control channels. The model fits a background for the bin, a positional effect and a possible first-base shift.

$$
h_{lejc}=\operatorname{logit}^{-1}
 \left(\beta_{lc}+a_{cej}+\mathbf{1}_{c=0,j=0}s_{le}\right),\qquad
p_{lejc}=h_{lejc}+\mathbf{1}_{c=0}(1-h_{lejc})\delta_l r_j.
$$

For $j\ge1$, $r_j=e^{-\lambda j}$ with $\lambda$ between 0.05 and 0.60 per base. At zero the weight is 1 for SS with the first-base overhang enabled and 0 otherwise. The fit pools adjacent bins that violate $0.60\ge\delta_1\ge\cdots\ge\delta_{\rm last}=0$. This last constraint fixes the reference. If the longest supported fragments also carry damage, the contrast with shorter fragments can underestimate absolute damage.

### Mask computation

Read the `mask` column as a proposal. At least one end with $n_j\ge100$ must exceed its background by **more** than `--mask-threshold`. At the default 0.05, excesses 0.12, 0.03 and 0.08 give `1 0 1` if only 5′ contributes.

The TSV uses the 3′ A channel for a DS or unknown call. For SS it uses $u_T/(u_T+u_C+10^{-9})$. [Automatic grouping](Damage-Aware-Deduplication.md#from-terminal-frequencies-to-a-mask) excludes an unknown 3′ channel or an unsupported SS background and checks activation separately.

## Output

### TSV output (`--tsv`)

`pos` pairs the two ends at the same offset. `freq5` and `freq3` go with `cov5` and `cov3`. `freq5_gt` measures T among G and T with its own `cov5_gt`. To keep only covered 5′ observations we can use

```bash
awk 'NR == 1 || $8 >= 100' profile.tsv
```

### Damage-context profile (JSON only)

```bash
jq '.characterization.damage_context' profile.json
```

In schema 11, start with `dominant_process`. Compare `interpretation` with `evidence`, including the first-base and fit-offset fields above. The seven scores cover terminal deamination, CpG context, dipyrimidines, oxidative context, purine enrichment at fragment ends (`purine_endpoint_context_score`), fragmentation and library artifacts. They range from zero to one and can be `null`. Several can be high together.

### Damage-type channels (JSON only)

In `characterization.damage_types` the eight channels share observations. Channel A sets `detected` if either end amplitude exceeds 0.02. Read `joint_model_validated` separately. For D the SS contrast must have absolute magnitude above 0.01.

| Channel | JSON name | Observation | Fields to inspect |
|---|---|---|---|
| A | `cytosine_deamination` | Terminal deamination pattern | `d_max_5prime`, `d_max_3prime`, `joint_model_validated` |
| B | `stop_codon_conversion` | CAA/CAG/CGA to TAA/TAG/TGA | `lrt_5prime`, `d_max_estimate` |
| C | `8_oxog_top_strand` | G→T in GAA/GAG/GGA contexts | `baseline_rate`, `terminal_rate`, `uniformity_ratio` |
| D | `chargaff_gt_asymmetry` | G→T versus C→A asymmetry, applicable to SS | `D`, `s_gt` |
| E | `purine_enrichment` | A and G enrichment at fragment ends | `enrichment_5prime`, `enrichment_3prime` |
| F | `8_oxog_complement` | C→A in TCA/TCG/TAC/TGC | `baseline_rate`, `terminal_rate`, `z_score` |
| G | `cg_stop_enrichment` | C→G in TCA/TAC | `baseline_rate`, `terminal_rate`, `z_score` |
| H | `at_stop_enrichment` | A→T in AAA/AAG/AGA | `z_score`, `z_score_p2plus` |

## Ancient fraction estimation (JSON only)

Could the same curve come from a few heavily damaged molecules or many lightly damaged ones? Suppose a fraction $\pi$ has a mean excess $A$ and the remaining reads have zero excess. Then

$$
E_{\rm library}=\pi A,\qquad 0.03=0.30\times0.10=0.60\times0.05.
$$

We need another observation. Let's ask whether the two ends of the **same** fragment carry an excess together.

### JSON fields

```bash
jq '.characterization.verdict.damaged_fraction,
    .channels.deamination.pi_cooccurrence,
    .channels.mixture_model' profile.json
```

Start with the state. `DETECTED` and `TRACE` give a point estimate. For `ABSTAIN` or `BELOW_FLOOR` leave the fraction unquantified. In particular we cannot subtract this number from one to estimate contamination. An ancient molecule can have no susceptible bases near its ends.

### Estimating the fraction from co-occurrence

For the merged-read calculation take lengths 30–512, with bin boundaries at 40, 55, 75, 100 and 140 bases. In libtaph `151c0564` we pool the 5′ T counts and the 3′ product counts over offsets 0–4. The finalizer uses A at 3′ for DS and replaces both the terminal and control counts with their T equivalents for SS. The control draws ten distinct indices from the whole fragment by a deterministic shuffle. Count T in the first five and the appropriate 3′ product in the next five. This control can include terminal bases. It differs from the middle-third background above.

For each bin with at least 200 observations in each set, let $X,Y$ be the two counts. For terminal ($T$) and shuffled ($I$) observations separately calculate

$$
g_i=(X_i-\bar X)(Y_i-\bar Y),\quad C=\overline g,\quad
V=\frac{\max(0,\overline{g^2}-C^2)}{n}.
$$

With $d_5=\bar X_T-\bar X_I$ and $d_3=\bar Y_T-\bar Y_I$ form

$$
x=d_5d_3,\quad v=V_T+V_I,\qquad
y=\begin{cases}
C_T-C_I & \text{SS},\\
C_T-\max(0,C_I) & \text{otherwise}.
\end{cases}
$$

Keep finite contrasts with positive variance. For the slope we further require both mean excesses positive, $x\ge10^{-4}$, $y>0$ and, outside SS, $C_T>0$. In a two-component mixture with independent residuals, the product of the mean shifts scales as $\pi^2$ and the extra covariance as $\pi(1-\pi)$. Fitting through zero with inverse variance weights gives

$$
S=\sum_l x_l^2/v_l,\quad \alpha=\frac{\sum_l x_ly_l/v_l}{S},\quad
\hat\pi=\frac{1}{1+\alpha},\quad
\operatorname{SE}(\hat\pi)=\frac{1}{(1+\alpha)^2\sqrt S}.
$$

We need an admitted bin, positive $S$, positive weighted end excesses and positive slope. The evidence check $\sum y_l/\sqrt{\sum v_l}\ge3$ uses **all** usable bins before selecting positive contrasts. The interval is $\hat\pi\pm1.96\operatorname{SE}$ clipped to $[0,1]$. A lower bound above 0.005 gives `DETECTED`. Otherwise an upper bound reaching 0.005 gives `TRACE`. Below that we get `BELOW_FLOOR`. A flagged 5′ overcall in SS can suppress the result. Inspect `estimate`, `ci_lo` and `ci_hi` together. Shared ancestry, population structure and estimation of $x$ can all affect this approximate interval.

### Which fraction are we looking at?

The component fit in `channels.mixture_model` needs at least 10,000 hard assignments and summed soft weight at least 10. Check `valid`. Within `damaged`, `n_reads` counts positive scores, `rate_5prime` gives 15 observed fractions and `lambda_5prime` is a fitted decay rate per base. Let $D$ be the bulk 5′ amplitude, $F$ the component's `d_max_5prime_fit` and $N_+$ the number with positive scores among $N$ reads.

$$
\pi_{\rm component}=
\begin{cases}
[D/F]_{0.01}^{1}& F\text{ finite},\ F>0.02,\ F\ge D,\ D>0.005,\\
N_+/N & \text{otherwise}.
\end{cases}
$$

The writer stores this as `fraction`. It divides each bulk end amplitude by the positive fraction and clips to $[0,1]$ for `d_max_5prime` and `d_max_3prime`. Below 0.10 a positive fraction amplifies noise enough that `identity_amplified` suppresses those derived values. A failed `d_max_3prime_fit` can be `null`. Compare with `non_damaged` and keep the [split prior](Split.md#model-files) separate.

## Oxidative damage channels (F, G, H)

If F and G are elevated while H is weak, let's compare the contexts with the extraction controls. F is compatible with complementary-strand 8-oxoG. G and H describe enrichment. None of the three identifies when a substitution arose.

Look at `applicable` and `detected` in `characterization.damage_types`. These channels are inapplicable to SS. We need at least 200 stop plus precursor observations over offsets 0–14 and more than 50 each in the terminal and comparison windows. The terminal window is 0–4, starting at 1 for a flagged first base. With fewer than 50 distant interior observations the pooled comparison uses offsets 5–14.

For a raw rate divide stops by stops plus precursors. For the test use the actual numerators $k$ and denominators $n$ from `--count-table-json`, including the shadow counts where specified. Write $t$ for terminal and $i$ for interior.

$$
p=\frac{k_t+k_i}{n_t+n_i},\quad
V=p(1-p)(1/n_t+1/n_i),\quad
z=\frac{k_t/n_t-k_i/n_i}{\sqrt V}.
$$

The pooled score is unavailable with either denominator below 10 or $V<10^{-12}$. Reported scores are capped at ±12. We also check the direction of the Mantel–Haenszel contrast. Within each context let $a,b$ count terminal stops and alternatives and $c,d$ their interior counterparts. For $N=a+b+c+d\ge8$, put $R=ad/N$, $S=bc/N$, $P=(a+d)/N$ and $Q=(b+c)/N$. Summing across contexts gives

$$
V_M=\frac{\sum PR}{2(\sum R)^2}+
\frac{\sum(PS+QR)}{2\sum R\sum S}+
\frac{\sum QS}{2(\sum S)^2},\qquad
z_M=\frac{\log(\sum R/\sum S)}{\sqrt{V_M}}.
$$

Both sums must be positive and $V_M>10^{-15}$. Detection requires a valid measurement, $z>3$ and a finite stratified score with the same sign (zero counts on the positive side). The scores in `diagnostics.complement_asymmetry` are descriptive.

### Channel H detection note

For H we repeat the calculation using only offsets 2–4. Both `channel_h_z` and `channel_h_z_p2plus` must exceed 3. With 4.1 and 2.8 we would leave H undetected and examine the first two positions.

### Interpreting F/G/H in context

Compare the terminal and interior counts within each context before pooling libraries. For the library call read `characterization.verdict.oxidation`. This uses the paired G→T minus C→A contrast and reports `is_ancient_specific` as false. We cannot date an oxidation event from these counts.

## Context-resolved damage blocks (JSON only)

### `deam_context_spectrum` — 16-channel trinucleotide C→T spectrum

Let's hold the two flanking bases fixed. In `channels.deam_context_spectrum.channels` we have 16 C-centred contexts from ACA to TCT. Use that order for `ct_5prime_excess`, `ct_3prime_excess` and `ga_3prime_rc_excess`. Each entry subtracts the interior rate from the terminal rate. Reverse complementation puts the 3′ G→A measurements in the same order.

For `primary_arm`, SS takes `ct_3prime` and DS takes `ct_5prime_ga_3prime_mean`, the mean of the 5′ C→T and reverse-complemented 3′ G→A excesses. For context $c$ with primary excess $E_c$, `sum_positive_excess` is $S=\sum_c\max(0,E_c)$. When $S>0$ the normalized contribution is $\max(0,E_c)/S$. Compare ACG, CCG, GCG and TCG with the other twelve contexts to look for CpG enrichment. Inferring methylation requires independent evidence about the source and preparation.

### Comparing deamination strata

In `diagnostics.strata_summary.bins` we can compare `deamination_ct`, `oxidation_gt` and `oxidation_ca`. To keep the 5′ measurement out of the grouping step, we group on the larger of the two 3′ excesses, G→A and C→T.

| Bin | 3′ excess |
|---|---|
| 0 | At most 0 |
| 1 | Above 0 through 0.08 |
| 2 | Above 0.08 through 0.20 |
| 3 | Above 0.20 through 0.40 |
| 4 | Above 0.40 |

A read in bin 0 can still carry 5′ damage. Report the bin numbers when comparing samples.

### Trinucleotide rates

In `diagnostics.trinuc_damage_rates` compare `ct_5prime` with `gt_5prime`. Read the terminal and interior denominators alongside each excess. A change of one count in a rare context can move the rate considerably.

### `damage_channel_stats` — per-channel terminal/interior summary

`diagnostics.damage_channel_stats` covers all 12 substitution directions at each end. For G→T the field `coupled_balance` asks whether we lost as much G as we gained T.

$$
B=\frac{f_{G,\rm interior}-f_{G,\rm terminal}}
        {f_{T,\rm terminal}-f_{T,\rm interior}}.
$$

A drop of 0.04 and rise of 0.02 give 2. Both changes must be positive and both regions observed. Even a balance of one cannot tell us whether oxidation occurred during preparation.

### `tetranuc_damage_rates` — 4-mer C→T and G→T context rates

Compare ACGT with AGGT in `diagnostics.tetranuc_damage_rates`. The second base is C for `ct_5prime` and G for `gt_5prime`. Look at `terminal_n` and `interior_n` before comparing `terminal_rate`, `interior_rate` and `excess`. A missing denominator gives a rate of `-1`.

Now compare `ct_5prime_by_deam` and `gt_5prime_by_deam` across the five bins. A rising G→T excess suggests an association with 3′ damage. Uniform oxidation across bins could give a flat profile. Neither a trend nor enrichment next to another G tells us the cause.

[Split by damage evidence](Split.md) · [Choose a masking policy](Damage-Aware-Deduplication.md) · [Return to the tutorial](Shotgun-and-capture.md#check-the-profile)
