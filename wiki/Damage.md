# fqdup profile

Profile one physical library at a time. Start with the [Yuka mammoth shotgun reads](Shotgun-and-capture.md) from SRR18349585.

```bash
fqdup profile -i paired/merged.fq -p 3 -o preview
```

Open `preview/profile.html`. Of 567,391 merged fragments, 114,705 were shorter than 30 bp. The [bulk fit](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_update.cpp#L127-L163) used **452,686**. Short reads remain available to [derep](Derep.md).

`preview/profile.json` holds the estimates. `preview/report.json` previews [split](Split.md) on the same input. Use a fresh directory. For per-position counts, name the exports separately.

```bash
fqdup profile -i paired/merged.fq --json profile.json --tsv profile.tsv
column -t profile.tsv
```

[Terminal curve](#reading-a-terminal-curve) · [Library call](#library-type-detection) · [Paired inputs](#paired-end-mode) · [Damaged fraction](#ancient-fraction-estimation-json-only) · [Context tables](#context-resolved-damage-blocks-json-only) · [Output fields](#output)

## Options

With `-i` alone the summary goes to the terminal. Use `-o DIR` for reports on single or merged reads. Paired input and individual exports omit `-o`. [Split options](Split.md) also apply to the directory preview.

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

The adapter scan samples a prefix. For sorted files consider `--adapter-scan-reads 0`. Matching stubs may be clipped for profiling. The [directory command](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/profile.cpp#L321-L379) preserves ends when all merge tags record intact full spans or with `--preserve-ends`. Both split model exports need replayable single-end input.

A positive `--min-length` below 30 enables [separate short-fragment counts](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_update.cpp#L90-L147) from $\max(16,\text{min-length})$ through 29 bp. The bulk cutoff stays at 30.

## Reading a terminal curve

For length $L$, [terminal counts](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_update.cpp#L149-L203) use indices $j$ and $L-1-j$ for $j=0,\ldots,14$. The 3′ product depends on the preparation, double-stranded (DS) or single-stranded (SS).

$$
f_{5j}=\frac{T_{5j}}{C_{5j}+T_{5j}},\qquad
f_{3j}^{DS}=\frac{A_{3j}}{G_{3j}+A_{3j}},\qquad
f_{3j}^{SS}=\frac{T_{3j}}{C_{3j}+T_{3j}}.
$$

Coverage $n_j$ counts only bases in the denominator. For example, 90 C or T calls among 150 reads give 5′ coverage 90. Exclude the TSV sentinel `-1` for coverage below 100.

The [interior window](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_update.cpp#L300-L330) on a merged fragment is

$$
\left[\max(15,\lfloor L/3\rfloor),\ \min(L-15,\lfloor 2L/3\rfloor)\right).
$$

A 60-base fragment supplies indices 20–39. A 30-base fragment supplies none. With [pooled interior proportions](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize_init.cpp#L216-L230) $u_X$ and clipping $[x]_a^b=\min(b,\max(a,x))$, the initial backgrounds are

$$
b_T=\left[\frac{u_T}{u_T+u_C+0.001}\right]_{0.001}^{0.999},
\qquad
b_A=\left[\frac{u_A}{u_A+u_G+0.001}\right]_{0.001}^{0.999}.
$$

### Fitting the decrease towards the interior

The [decay fit](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize_helpers.hpp#L70-L156) uses [5′ T and 3′ A](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize_decay.cpp#L5-L19), with a [separate 3′ T fit](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize.cpp#L113-L135) for SS. The half-distance follows from the rate $\lambda$ per base.

$$
\hat f_j=b+A e^{-\lambda j},\qquad j_{1/2}=\frac{\log 2}{\lambda}.
$$

**Example.** With 60 T, 40 C and $b_T=0.48$, the observed excess is 0.12. A curve with $A=0.12$ and half-distance two predicts 0.54 at offset 2.

Start at $\lambda=0.2$ and $A=\max(0,f_1-b)$ if $n_1\ge100$, else $A=0$. Fewer than five covered offsets among 1–9 returns these values and error 1. For $A\gt0.01$, regress $y_j=\log(f_j-b)$ at offsets 1–9 with $n_j\ge100$ and excess above 0.005. Bars denote means weighted by $w_j=n_j$.

$$
s=\frac{\sum_j w_j(j-\bar j)(y_j-\bar y)}
        {\sum_j w_j(j-\bar j)^2},\qquad a=\bar y-s\bar j.
$$

Fit only if the slope denominator times $\sum w_j$ exceeds $10^{-6}$. Set $\lambda=[-s]_{0.05}^{0.5}$. Replace $A$ by $e^a$ only for $0\lt e^a\lt1-b$, then clip to $[0,1-b-0.001]$. Covered offsets 1–14 give

$$
\mathrm{RMSE}=\sqrt{\frac{\sum_j n_j(f_j-\hat f_j)^2}{\sum_j n_j}}.
$$

The [first-base check](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize_init.cpp#L31-L138) uses unsmoothed excesses $E_j$. It flags $E_0\lt-0.005$ with $E_1\gt0.01$, or $E_1\gt0.02$ with $E_1-E_0\gt0.03$. A 5′ G excess above 0.07 or a 3′ A fraction among A/G more than 0.05 above offsets 1–4 also flags that end.

### Paired-end mode

```bash
fqdup profile -1 R1.fq.gz -2 R2.fq.gz \
    --json paired.json --html paired.html
```

[Paired profiling](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_update.cpp#L2099-L2237) uses the start and middle of R1 for 5′ and background, and complements the start of R2 for 3′. Both mates need 30 bases. For each insert length $m$ from 15 through the shorter mate length, compare the first 15 R2 bases with reverse-complemented R1 indices $[m-15,m)$. An N counts as a mismatch. At most three mismatches at any length excludes possible read-through (`library_call.bic.pe_short_insert_skipped`).

### Library-type detection

```bash
jq '.library_call.bic' profile.json
```

For SRR18349585, `M_DS_symm` scored 9,635,000.62 and `M_DS_symm_art` scored 9,635,012.88. Lower BIC wins. The [runner-up minus winner](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize_libtype.cpp#L745-L777) gives a **12.26** margin. The inferred preparation was **ds**. If the preparation is known, give `profile` and `split` the same `--library-type`.

[Channel fits](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize_helpers.hpp#L177-L317) compare 5′ T, 3′ A and 3′ T decays plus a 3′ A spike at zero. Start at $s=1$, end at 10 and use $x_j=e^{-\lambda(j-s)}$ with the initial 5′ rate. A decay needs three offsets with $n_j\ge100$, the spike only offset zero. The symmetric DS fit pools 5′ T and 3′ A with separate backgrounds and support on both sides.

$$
A_s=\left[\frac{\sum n_j x_j(f_j-b)}{\sum n_j x_j^2}\right]_0^{1-\max(b)-0.001},
\qquad p_j=[b+A_s x_j]_{0.001}^{0.999}.
$$

Use the larger background for the shared cap. For $k_j=n_jf_j$ and $N=\sum n_j$, positive $\Delta$ favours signal.

$$
\ell(p)=\sum_j\lbrace k_j\log p_j+(n_j-k_j)\log(1-p_j)\rbrace,
$$

$$
B_0=-2\ell(b),\qquad B_1=-2\ell(p)+\log N,\qquad \Delta=B_0-B_1.
$$

For flagged or inverted ends the [offset search](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize_helpers.hpp#L322-L397) tries starts through 3 (or the later minimum) and extra rates 2, 5 and 10. Skipped positions contribute background. The [channel rules](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize_libtype.cpp#L233-L292) keep 3′ T at start 1 and omit extra joint rates for a spike of at least 0.10 with stronger evidence than 5′ T.

[Candidate scores](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize_libtype.cpp#L358-L415) sum the listed fits and background scores for omitted terms.

| Candidate | Terms above background |
|---|---|
| `M_bias` | None |
| `M_DS_symm` | Shared 5′ T and 3′ A decay |
| `M_DS_spike` | 3′ A spike alone |
| `M_DS_symm_art` | Shared decay and spike |
| `M_SS_comp` | 3′ A decay and spike |
| `M_SS_orig` | 5′ and 3′ T decays |
| `M_SS_asym` | 5′ T decay and spike |

[Selection](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize_libtype.cpp#L457-L511) requires $\Delta_{A3}\gt\log 2$ and positive 5′ evidence for `M_DS_symm`. Its spike variant requires a spike no larger than the 5′ amplitude or a flagged 3′ first base. `M_SS_orig` needs positive 3′ T evidence. A spike of at least 0.10 counts toward SS and admits `M_SS_asym` unless quantifiable channel B exceeds 0.10. `M_SS_full` and `M_DS_asym_art` are diagnostic only.

[Model weights](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize_libtype.cpp#L689-L739) pool by class, with excluded candidates assigned a large score.

$$
v_m=\exp\lbrace\max(-80,(B_{\min}-B_m)/2)\rbrace,\qquad w_m=\frac{v_m}{\sum_r v_r}.
$$

A positive winning class weight below [0.60](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/sample_damage_profile.hpp#L650-L654) without rescue leaves the call unknown. [Ambiguity checks and overrides](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize_libtype.cpp#L865-L1000) can change the final call or leave it unknown. Inspect `library_bic_override_reason`.

<a id="how-much-of-the-excess-can-we-attribute-to-damage"></a>
### Conversion and joint validation

The [raw conversion rate](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize_context.cpp#L401-L418) scales excess by the susceptible fraction. In the example, $0.12/(1-0.48)\simeq0.231$.

$$
d_j=\max\left(0,\frac{f_j-b}{1-b}\right).
$$

5′ T and 3′ A give zero for $1-b\le0.1$. [SS 3′ T and peak selection](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize_dmax.cpp#L13-L53) use a positive denominator and clip SS rates to $[0,1]$. Each end uses offset zero unless flagged, inverted or masked in the overhang fit, then the maximum at 1–5.

The [joint fit](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/joint_damage_model.hpp#L87-L161) separates conversion from a shared composition shift. At 5′ it counts T among C/T, control A among G/A and stops TAA/TAG/TGA among stops and CAA/CAG/CGA precursors. [Input counts](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize_init.cpp#L233-L297) omit a flagged offset zero. Each base channel needs ten populated offsets with at least 100 observations per populated offset. Interior minima are 1,000 C/T and, to include stops, over 100 triplet opportunities.

For $r_j=e^{-\lambda j}$, composition shift $a$ and conversion amplitude $\delta$, clip $h_{Xj}=b_X+a r_j$ to $[0.01,0.99]$ for bases and $[0.001,0.999]$ for stops.

$$
p_{Tj}=h_{Tj}+(1-h_{Tj})\delta r_j,\qquad
p_{Aj}=h_{Aj},\qquad
p_{Sj}=[h_{Sj}+(1-h_{Sj})\delta r_j]_{0.001}^{0.999}.
$$

The [likelihood search](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/joint_damage_model.hpp#L171-L287) sums binomial log likelihoods over channels and positions. It tries $\lambda=0.05,0.10,\ldots,0.50$ and $\delta=0,0.006,\ldots,0.60$, optimizing $a$ on $[-0.3,0.3]$ by 30 golden-section steps. For $N$ trials,

$$
\Delta_J=2(\ell_{\rm full}-\ell_{\delta=0})-\log N,\qquad
P_J=\frac{1}{1+\exp(-[\Delta_J/2]_{-80}^{80})}.
$$

[Validation](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize_init.cpp#L311-L335) requires a valid fit and $P_J\gt0.95$, $\Delta_J\gt10$ or an infinite Bayes factor. Weak support ($P_J\lt0.05$ or $\Delta_J\lt-10$) with $a\gt0.02$ can flag an artifact.

The [combined amplitude](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize_dmax.cpp#L356-L475) normally uses the GC-weighted estimate if valid, otherwise joint $\delta$, for $P_J\gt0.5$. One inverted end can leave the other end alone. Weak support may retain the larger SS end or suppress DS signal. Without a valid fit, use the mean unless $d_5+d_3\gt0.04$ and $2|d_5-d_3|/(d_5+d_3)\gt0.5$. Then SS takes the larger end and other calls the smaller.

<a id="does-the-result-depend-on-fragment-length"></a>
### Fragment length

[Supported bins](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/bulk_damage_model.hpp#L97-L103) need 50 damage opportunities at each of 15 positions on both ends and 500 interior opportunities. The [length model](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/bulk_damage_model.hpp#L361-L389) uses increasing length bin $l$, end $e$, and damage ($c=0$) or control ($c=1$) channel. Before probability clipping,

$$
h_{lejc}=\mathrm{logit}^{-1}
 \left(\beta_{lc}+a_{cej}+\mathbf{1}_{c=0,j=0}s_{le}\right),\qquad
p_{lejc}=h_{lejc}+\mathbf{1}_{c=0}(1-h_{lejc})\delta_l r_j.
$$

For $j\ge1$, $r_j=e^{-\lambda j}$ with $\lambda$ in $[0.05,0.60]$. At zero the weight is 1 only for SS with first-base overhang enabled. [Pooling adjacent bins](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/bulk_damage_model.cpp#L295-L358) enforces $0.60\ge\delta_1\ge\cdots\ge\delta_{\rm last}=0$. Damage in the longest bin can reduce the apparent contrast.

### Mask computation

The [TSV mask](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/library_interpretation_scores.cpp#L362-L389) marks an offset if either end has $n_j\ge100$ and excess strictly above `--mask-threshold`. At 3′ it uses A for DS or unknown and T with background $u_T/(u_T+u_C+10^{-9})$ for SS. [Automatic grouping](Damage-Aware-Deduplication.md#from-terminal-frequencies-to-a-mask) excludes unknown 3′ evidence and checks activation separately.

## Output

### TSV output (`--tsv`)

In the [TSV](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/library_profile.cpp#L1158-L1180), `pos` pairs the ends. `freq5`, `freq3` and `freq5_gt` (T among G/T) use `cov5`, `cov3` and `cov5_gt`. Filter on 5′ coverage with

```bash
awk 'NR == 1 || $8 >= 100' profile.tsv
```

### Damage-context profile (JSON only)

```bash
jq '.characterization.damage_context' profile.json
```

Read [`dominant_process` and `evidence`](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/profile_json.cpp#L3177-L3227) together. The seven context scores range from zero to one or `null`. Several can be high together.

### Damage-type channels (JSON only)

[`characterization.damage_types`](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/profile_json.cpp#L3767-L3969) reports overlapping observations. A is detected if either amplitude exceeds 0.02. Check `joint_model_validated` separately. D requires SS and absolute contrast above 0.01.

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

**Mixture example.** If a fraction $\pi$ has mean excess $A$ and other fragments have zero excess, the same library mean permits different fractions.

$$
E_{\rm library}=\pi A,\qquad 0.03=0.30\times0.10=0.60\times0.05.
$$

### JSON fields

```bash
jq '.characterization.verdict.damaged_fraction,
    .channels.deamination.pi_cooccurrence,
    .channels.mixture_model' profile.json
```

In the mammoth preview `damaged_fraction` is `ABSTAIN` despite the DS call. [Report a point estimate](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/profile_json.cpp#L819-L858) for `DETECTED` or `TRACE` only. `ABSTAIN` and `BELOW_FLOOR` leave the fraction unquantified. Its complement cannot estimate contamination.

### Estimating the fraction from co-occurrence

[Paired counts and controls](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_update.cpp#L204-L297) use merged reads of 30–512 bp with [bin boundaries](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/include/taph/sample_damage_profile.hpp#L436-L443) at 40, 55, 75, 100 and 140. Count 5′ T and 3′ A (T for SS) at offsets 0–4. A deterministic shuffle draws ten distinct indices anywhere on the same read, including the ends. Count T in the first five and the 3′ product in the next five.

For bins with at least 200 of each, compute [covariance and variance](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/read_ancient_llr.cpp#L281-L395) separately for terminal ($T$) and shuffled ($I$) count pairs $(X,Y)$.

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

Keep finite contrasts with $v\gt0$. The [slope fit](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/read_ancient_llr.cpp#L395-L459) also requires positive end excesses, $x\ge10^{-4}$, $y\gt0$ and, outside SS, $C_T\gt0$.

**Derivation.** With independent residuals in a two-component mixture, $x$ scales as $\pi^2$ and extra covariance as $\pi(1-\pi)$. Inverse-variance regression through zero gives

$$
S=\sum_l x_l^2/v_l,\quad \alpha=\frac{\sum_l x_ly_l/v_l}{S},\quad
\hat\pi=\frac{1}{1+\alpha},\quad
\mathrm{SE}(\hat\pi)=\frac{1}{(1+\alpha)^2\sqrt S}.
$$

Require an admitted bin, positive $S$, weighted end excesses and slope. The test $\sum y_l/\sqrt{\sum v_l}\ge3$ uses **all** usable bins. Clip $\hat\pi\pm1.96\mathrm{SE}$ to $[0,1]$. A lower bound above 0.005 gives `DETECTED`, otherwise an upper bound reaching 0.005 gives `TRACE`. Lower intervals give `BELOW_FLOOR`. A [flagged SS 5′ overcall](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/read_ancient_llr.cpp#L598-L603) can suppress reporting. The interval ignores uncertainty in $x$.

<a id="which-fraction-are-we-looking-at"></a>
### Component fraction

[`channels.mixture_model`](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/ancient_fraction.cpp#L9-L48) needs 10,000 hard assignments and soft weight at least 10. Check `valid`. With bulk 5′ amplitude $D$, component `d_max_5prime_fit` $F$ and $N_+$ positive scores among $N$ reads, the [component estimate](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/ancient_fraction.cpp#L266-L299) is

$$
\pi_{\rm component}=
\begin{cases}
[D/F]_{0.01}^{1}& F\text{ finite},\ F\gt0.02,\ F\ge D,\ D\gt0.005,\\
N_+/N & \text{otherwise}.
\end{cases}
$$

The [writer](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/profile_json.cpp#L2759-L2785) reports `fraction` and bulk end amplitudes divided by that fraction, clipped to $[0,1]$. For $0\lt\pi_{\rm component}\lt0.10$, `identity_amplified` suppresses these derived amplitudes. The [split prior](Split.md#model-files) is separate.

## Oxidative damage channels (F, G, H)

These channels exclude SS. [Window counts](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize_oxidation.cpp#L261-L319) need at least 200 stops plus precursors over offsets 0–14 and over 50 observations per comparison window. Terminal offsets are 0–4, starting at 1 for a flagged first base. With fewer than 50 distant interior observations, offsets 5–14 supply the pooled comparison.

For terminal $t$ and interior $i$, use the `--count-table-json` numerators $k$ and denominators $n$, including applicable shadow counts. The [pooled score](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_detail.hpp#L20-L35) is

$$
p=\frac{k_t+k_i}{n_t+n_i},\quad
V=p(1-p)(1/n_t+1/n_i),\quad
z=\frac{k_t/n_t-k_i/n_i}{\sqrt V}.
$$

Either denominator below 10 or $V\lt10^{-12}$ leaves the score unavailable. Reported scores cap at ±12. For the [Mantel–Haenszel check](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize_oxidation.cpp#L325-L364), let $a,b$ count terminal stops and alternatives and $c,d$ their interior counterparts. Within contexts with $N=a+b+c+d\ge8$, set $R=ad/N$, $S=bc/N$, $P=(a+d)/N$, $Q=(b+c)/N$.

$$
V_M=\frac{\sum PR}{2(\sum R)^2}+
\frac{\sum(PS+QR)}{2\sum R\sum S}+
\frac{\sum QS}{2(\sum S)^2},\qquad
z_M=\frac{\log(\sum R/\sum S)}{\sqrt{V_M}}.
$$

Both $\sum R,\sum S$ must be positive and $V_M\gt10^{-15}$. [Detection](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/profile_json.cpp#L3767-L3792) requires a valid measurement, $z\gt3$ and finite $z_M$ with matching sign (zero counts as positive).

### Channel H detection note

H also [repeats the test at offsets 2–4](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_finalize_oxidation.cpp#L452-L481). Both `channel_h_z` and `channel_h_z_p2plus` must exceed 3.

### Interpreting F/G/H in context

Compare contexts with extraction controls. F is compatible with complementary-strand 8-oxoG. G and H describe enrichment. None dates a substitution.

## Context-resolved damage blocks (JSON only)

### `deam_context_spectrum` — 16-channel trinucleotide C→T spectrum

The [16 C-centred contexts](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/profile_json.cpp#L2638-L2728) run from ACA to TCT. Each excess subtracts the interior rate from the terminal rate. SS uses 3′ C→T, DS the mean of 5′ C→T and reverse-complemented 3′ G→A. For primary excess $E_c$, `sum_positive_excess` is $S=\sum_c\max(0,E_c)$. If $S\gt0$, the normalized contribution is $\max(0,E_c)/S$.

### Comparing deamination strata

[Strata](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/damage_estimation_update.cpp#L372-L403) use the larger 3′ G→A or C→T excess. Compare 5′ measurements across these bins in `diagnostics.strata_summary.bins`.

| Bin | 3′ excess |
|---|---|
| 0 | At most 0 |
| 1 | Above 0 through 0.08 |
| 2 | Above 0.08 through 0.20 |
| 3 | Above 0.20 through 0.40 |
| 4 | Above 0.40 |

### Trinucleotide rates

Check both denominators in [`diagnostics.trinuc_damage_rates`](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/profile_json.cpp#L2400-L2451) before comparing `ct_5prime` with `gt_5prime`.

### `damage_channel_stats` — per-channel terminal/interior summary

For G→T, [`coupled_balance`](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/profile_json.cpp#L2204-L2245) compares G loss with T gain. Both changes must be positive and both regions observed.

$$
B=\frac{f_{G,\rm interior}-f_{G,\rm terminal}}
        {f_{T,\rm terminal}-f_{T,\rm interior}}.
$$

### `tetranuc_damage_rates` — 4-mer C→T and G→T context rates

In [`diagnostics.tetranuc_damage_rates`](https://github.com/genomewalker/libtaph/blob/151c0564f34621c37c35951d426de1ce6ce39fad/src/profile_json.cpp#L2455-L2526) the second base is C for `ct_5prime` or G for `gt_5prime`. Missing denominators give `-1`. Compare `ct_5prime_by_deam` and `gt_5prime_by_deam` across the five strata to assess association with 3′ damage.

[Split by damage evidence](Split.md) · [Choose a masking policy](Damage-Aware-Deduplication.md) · [Return to the tutorial](Shotgun-and-capture.md#check-the-profile)
