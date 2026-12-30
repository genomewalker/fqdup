# fqdup profile

`fqdup profile` measures how base frequencies change from the ends of the reads toward the interior. Run it on one physical library at a time. A terminal excess of T can support a damage model even when the original base of any individual read is unknown.

```bash
fqdup profile -i merged.fq.gz -o preview
```

Open `preview/profile.html` to inspect the curves. The estimates are in `preview/profile.json`. Read `preview/report.json` to see how [split](Split.md) would partition these reads. Use a fresh directory for each run.

For a table of counts and frequencies, name the output files explicitly. This interface also accepts [unmerged pairs](#paired-end-mode).

```bash
fqdup profile -i merged.fq.gz \
    --json profile.json \
    --tsv profile.tsv
```

[Terminal curve](#reading-a-terminal-curve) · [Library call](#library-type-detection) · [Paired inputs](#paired-end-mode) · [Damaged fraction](#ancient-fraction-estimation-json-only) · [Context tables](#context-resolved-damage-blocks-json-only) · [Output fields](#output)

## Options

Use `-o DIR` with `-i` for a directory containing the profile and split preview. For paired input or individual exports, omit `-o` and supply the file paths you need.

| Flag | Use | Default |
|---|---|---|
| `-i FILE` | Single-end or merged FASTQ, plain or gzip | Required for directory output |
| `-1 FILE -2 FILE` | Unmerged R1 and R2 FASTQ files | — |
| `-p N` | Worker threads | Available hardware threads, capped at 8 for the simple command |
| `--library-type auto\|ds\|ss` | Interpret the 3′ end according to the preparation | `auto` |
| `--mask-threshold FLOAT` | Minimum excess for masking, strictly between 0 and 1 | 0.05 |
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
| `--no-oxog` | Disable the additional 8-oxoG analysis on merged input | On for merged input |

## Reading a terminal curve

Count inward from the terminal base at $\mathrm{j=0}$. Let $\mathrm{T_j}$ and $\mathrm{C_j}$ count observations of T and C at that offset from the 5′ end. The observed fraction is

$$
\mathrm{f_5(j)=\frac{T_j}{C_j+T_j}.}
$$

With 60 T and 40 C observations, $\mathrm{f_5(0)=0.60}$. Against a background of 0.48, the excess is 0.12, or 12 percentage points. The FASTQ records tell us which bases were sequenced. They cannot tell us how many of those 60 T bases were originally C.

An exponential curve describes how that excess can fade. Let $\mathrm{b}$ be the background frequency, $\mathrm{A}$ the initial excess and $\mathrm{\text{λ}}$ the positive decay rate per base. Here $\mathrm{A=f(0)-b}$ is the excess on the frequency scale. A fitted amplitude can differ from the observed excess at offset zero, especially when the fit excludes the outermost base. The half-distance is the number of bases over which the excess halves.

$$
\mathrm{f(j)=b+A \cdot \exp(-\text{λ} j),\qquad j_{1/2}=\frac{\ln 2}{\text{λ}}.}
$$

With $\mathrm{A=0.12}$ and a half-distance of two bases, the predicted excess at $\mathrm{j=2}$ is 0.06. The predicted frequency is therefore 0.54. Check the denominator at each offset. When short fragments drop out, the reads contributing to the curve can change with distance.

### Paired-end mode

```bash
fqdup profile -1 R1.fq.gz -2 R2.fq.gz \
    --json paired.json --html paired.html
```

R1 contributes the 5′ end. Complementing R2 places the other end in the same fragment orientation. Running the mates separately would treat both starts as 5′ observations. Check `library_call.bic.pe_short_insert_skipped` for pairs excluded because a short insert allowed adapter read-through.

### Library-type detection

At the 3′ end, a double-stranded preparation (DS) is assessed through G→A enrichment and a single-stranded preparation (SS) through C→T enrichment. The profiler compares candidate patterns, including a model without damage. For $\mathrm{k}$ fitted parameters, sample size $\mathrm{n}$ and fitted log likelihood $\mathrm{\ell}$, the Bayesian information criterion is

$$
\mathrm{\mathrm{BIC}=k \cdot \log(n)-2\ell.}
$$

Lower values favor a model after accounting for its additional parameters. In `library_call.bic` compare `library_bic_winner_model` with `library_bic_second_model` and check `library_bic_margin`. A small gap gives little separation. If the preparation is documented, pass the same `--library-type` to profiling and splitting.

### Mask computation

At each offset, the profiler compares each sufficiently covered end with
its background. The TSV `mask` is 1 if either excess is strictly above
`--mask-threshold`. At the default threshold, 0.05 alone fails and 0.06 passes.

Suppose the 5′ excesses at offsets 0, 1 and 2 are 0.12, 0.03 and 0.08,
and the 3′ end never exceeds the threshold. The TSV shows `1 0 1`.
When `derep --damage collapse` estimates the mask from these reads, it
fills the single gap and uses `1 1 1`. See [how masking changes a family](Damage-Aware-Deduplication.md#what-changes-in-a-family).

## Output

### TSV output (`--tsv`)

Each row pairs the two ends at the same zero-based offset. At 5′, `freq5` is T/(C+T). At 3′, `freq3` is A/(A+G) for DS and T/(C+T) for SS. The corresponding denominators are `cov5` and `cov3`. The separate `freq5_gt` column uses T/(G+T) and `cov5_gt`.

A frequency of `-1` means fewer than 100 eligible observations. Exclude that value from plots and averages. For example, 150 reads may cover an offset while only 90 have C or T there. The profiler leaves `freq5` unavailable in that row.

### Damage-context profile (JSON only)

The paths below use `schema_version` 11. In `characterization.damage_context`, start with `dominant_process` and read `interpretation` alongside the underlying `evidence`. For a strong terminal signal, check `evidence.position_0_artifact_5prime` and `evidence.fit_offset_5prime` before comparing the fitted amplitude with the outermost observed frequency.

The seven scores cover terminal deamination, CpG context, dipyrimidines, oxidative context, purine enrichment at fragment ends, fragmentation and library artifacts. The purine score is `purine_endpoint_context_score`. Each ranges from 0 to 1 or is `null` when unavailable. Several can be high in the same library. The following query extracts the scores and the observations behind them.

```bash
jq '.characterization.damage_context' profile.json
```

### Damage-type channels (JSON only)

`characterization.damage_types` contains eight entries. They use overlapping observations and different detection rules. For example, channel A sets `detected` when either terminal amplitude exceeds 0.02. Its separate `joint_model_validated` field records the joint model decision.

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

How much of the library carries a detectable damage signal? A simple mixture explains why the height of a terminal curve alone cannot answer this question. Suppose a fraction $\mathrm{\text{π}}$ of reads has expected terminal excess $\mathrm{A}$ and the rest has zero excess. Then

$$
\mathrm{E_{\mathrm{library}}=\text{π}\times A.}
$$

An excess of 0.03 fits both $\mathrm{0.30\times0.10}$ and $\mathrm{0.60\times0.05}$. The profiler also looks at whether signals occur together within reads. Even when that information supports a fraction estimate, the estimate describes damage. An ancient fragment can lack an informative terminal base, so subtracting the estimate from one does not give a contamination fraction.

### JSON fields

```bash
jq '.characterization.verdict.damaged_fraction,
    .channels.deamination.pi_cooccurrence,
    .channels.mixture_model' profile.json
```

Read `characterization.verdict.damaged_fraction.state` before quoting `pi`. The estimate uses within-read co-occurrence and is reported for `DETECTED` and `TRACE`. A `null` value means the fraction could not be quantified. Report the state and leave the fraction unknown. `channels.deamination.pi_cooccurrence` gives `estimate` and the interval bounds `ci_lo` and `ci_hi`.

The separate `channels.mixture_model` describes the fitted `damaged` and `non_damaged` components. Check `valid` before using it. The following fields are relative to `channels.mixture_model.damaged`.

| Field | Interpretation |
|---|---|
| `fraction` | Ratio of bulk to fitted damaged-component 5′ amplitude when the fit qualifies, otherwise the fraction of hard calls |
| `n_reads` | Count of reads with a positive log likelihood ratio |
| `d_max_5prime` | Bulk 5′ amplitude divided by the component fraction, bounded to [0, 1] |
| `d_max_5prime_fit` | Amplitude fitted to the component’s 5′ curve |
| `lambda_5prime` | Fitted decay rate per base |
| `rate_5prime` | Fifteen observed T/(C+T) fractions, starting at offset 0 |

The ratio requires a finite fitted amplitude above 0.02, at least as large as the bulk amplitude, and a bulk amplitude above 0.005. The ratio is bounded to [0.01, 1]. For a positive component fraction below 0.10, division amplifies noise and the writer sets `identity_amplified` on the mixture and suppresses the derived amplitudes. A failed 3′ fit can give `d_max_3prime_fit` of `null`. Keep that distinct from an observed zero.

## Oxidative damage channels (F, G, H)

These channels compare terminal and interior stop-context frequencies. F measures a C→A pattern compatible with complementary-strand 8-oxoG. G and H describe observed enrichment. The substitutions alone do not identify a particular oxidation product.

Read `applicable` and `detected` in `characterization.damage_types`. F, G and H are inapplicable to SS libraries. For DS, each requires a valid measurement, a pooled score above 3 and agreement in sign with the context-stratified Mantel–Haenszel score. The scores in `diagnostics.complement_asymmetry` are descriptive. Treat the threshold as a decision rule.

### Channel H detection note

`channel_h_z` uses terminal positions 0–4, starting at 1 if position 0 is excluded. `channel_h_z_p2plus` uses only positions 2–4. **Both must exceed 3.** A full-window score of 4.1 and a restricted score of 2.8 leave H undetected. Inspect the first two positions to see where the excess is concentrated.

### Interpreting F/G/H in context

If F and G are elevated while H is weak, compare the terminal and interior counts within each context and examine extraction controls. The pattern alone cannot identify a contaminant or date the damage. For the library’s oxidation call, read `characterization.verdict.oxidation`, which uses the paired G→T and C→A contrast and reports `is_ancient_specific` as false.

## Context-resolved damage blocks (JSON only)

### `deam_context_spectrum` — 16-channel trinucleotide C→T spectrum

`channels.deam_context_spectrum.channels` gives the order of the 16 C-centred contexts from ACA to TCT. Use that array to label `ct_5prime_excess`, `ct_3prime_excess` and `ga_3prime_rc_excess`. Each excess is the terminal rate minus the interior rate. Reverse complementation puts the 3′ G→A observations in the same context order.

`primary_arm` identifies the comparison used for each context. SS uses `ct_3prime`. DS uses `ct_5prime_ga_3prime_mean`, the mean of the 5′ C→T and reverse-complemented 3′ G→A excesses. `sum_positive_excess` sums the positive entries of that comparison before normalization.

ACG, CCG, GCG and TCG have G immediately after C. Comparing them with the other twelve contexts can reveal CpG enrichment. Inferring methylation requires independent evidence about the source and preparation.

### Comparing deamination strata

For a pooled comparison across five bins, use `diagnostics.strata_summary.bins`. Each bin reports `deamination_ct`, `oxidation_gt` and `oxidation_ca`. The 5′ measurements are grouped by the larger of the 3′ G→A and C→T excesses. This keeps the 5′ observation out of the bin assignment.

| Bin | 3′ excess |
|---|---|
| 0 | At most 0 |
| 1 | Above 0 through 0.08 |
| 2 | Above 0.08 through 0.20 |
| 3 | Above 0.20 through 0.40 |
| 4 | Above 0.40 |

A read in bin 0 may still carry 5′ damage. Use the bin numbers when reporting results, since neither extreme establishes the age of a fragment.

### Trinucleotide rates

`diagnostics.trinuc_damage_rates` gives terminal and interior rates by context. Compare `ct_5prime` with `gt_5prime` using the corresponding denominators. An apparently large excess supported by a handful of observations warrants checking the counts before comparing libraries.

### `damage_channel_stats` — per-channel terminal/interior summary

`diagnostics.damage_channel_stats` summarizes the 12 substitution directions at each end. For G→T, `coupled_balance` divides the decrease in G frequency from interior to terminus by the increase in T frequency at that same end. A drop of 0.04 and a rise of 0.02 give a balance of 2. The ratio is undefined if either change is nonpositive or either region lacks observations. It cannot distinguish oxidation during preparation from earlier damage.

### `tetranuc_damage_rates` — 4-mer C→T and G→T context rates

In `diagnostics.tetranuc_damage_rates`, the second base is C in `ct_5prime` and G in `gt_5prime`. For example, compare ACGT with AGGT to keep the flanking bases fixed. Each entry gives `terminal_rate`, `interior_rate`, `excess`, `terminal_n` and `interior_n`. Check both counts before interpreting an excess. A missing denominator produces a rate of `-1`.

The arrays `ct_5prime_by_deam` and `gt_5prime_by_deam` use the five cross-end bins above. A rising G→T excess across bins suggests an association with 3′ damage. A flat profile can still occur when oxidation affects reads across all bins. Neither the trend nor enrichment next to another G establishes when or how oxidation occurred.

[Split by damage evidence](Split.md) · [Choose a masking policy](Damage-Aware-Deduplication.md) · [Return to the tutorial](Shotgun-and-capture.md#check-the-profile)
