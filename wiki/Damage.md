# fqdup profile

`fqdup profile` measures terminal composition without a reference genome. Run it on one physical library. Compare the ends to the interior before interpreting a high terminal T frequency as evidence of damage.

```bash
fqdup profile -i merged.fq.gz -o preview
```

Open `preview/profile.html` for the plots. Use `preview/profile.json` for estimates and `preview/report.json` for the [split](Split.md) preview. To export selected tables instead, use explicit destinations.

```bash
fqdup profile -i merged.fq.gz \
    --json profile.json \
    --tsv profile.tsv
```

[Interpret a curve](#reading-a-terminal-curve) · [Paired inputs](#paired-end-mode) · [Ancient fraction](#ancient-fraction-estimation-json-only) · [Context tables](#context-resolved-damage-blocks-json-only)

## Options


| Flag | Description | Default |
|------|-------------|---------|
| `-i FILE` | Single-end / merged input FASTQ (.gz or plain) | - |
| `-1 FILE -2 FILE` | Paired-end raw (un-merged) reads; R1 contributes 5' counters, complement-mapped R2 contributes 3' counters | - |
| `-p N` | Worker threads | all cores |
| `--library-type auto\|ds\|ss` | Library type for 3'-end interpretation | auto |
| `--mask-threshold FLOAT` | Mask positions where excess P(deam) > T | 0.05 |
| `--tsv FILE` | Write per-position frequency table as TSV | - |
| `--json FILE` | Write the full damage profile as JSON | - |
| `--json-level summary\|standard\|full` | JSON output verbosity | standard |
| `--html FILE` | Write an interactive damage report as self-contained HTML | - |
| `--count-table-json FILE` | Write Layer-0 stop-channel count tables as JSONL | - |
| `--length-bins SPEC` | Length-stratified damage: `auto`, `N` (quantile bins), or `e1,e2,...` (explicit edges) | off |
| `--adapter-scan-reads N` | Reads sampled (single-threaded) for adapter-stub detection | 1000000 (0=all) |
| `--damage-json-out FILE` | Write the scalar damage model for `fqdup split --damage-json` | - |
| `--model-bin-out FILE` | Write the full split model (binary) for `fqdup split --model-bin` | - |
| `--subst-in FILE` | Load an external `.bsubst` count file (repeatable) | - |
| `--no-oxog` | Disable the 8-oxoG oxidative-damage channel (merged/`-i` input only) | oxoG on |

---

## Reading a terminal curve

Let $\mathrm{j=0}$ denote the terminal base and count inward. Among reads covering the position, the 5′ statistic is

$$
\mathrm{f_5(j)=\frac{T_j}{C_j+T_j}.}
$$

If there are 60 T and 40 C observations, $\mathrm{f_5=0.60}$. A background frequency of 0.48 leaves an excess of 0.12. This is a difference of 12 percentage points. The true precursor base is unknown, so 60% is not the fraction of cytosines that deaminated.

An exponential curve describes how a terminal excess fades with distance. With background $\mathrm{b}$, initial amplitude $\mathrm{A}$ and positive decay rate $\mathrm{\text{λ}}$,

$$
\mathrm{f(j)=b+A\exp(-\text{λ} j),\qquad j_{1/2}=\frac{\log 2}{\text{λ}}.}
$$

An amplitude of 0.12 and a half-distance of two bases predict an excess of 0.06 at $\mathrm{j=2}$. Inspect the counts as well as the curve. Unequal read lengths, very low coverage or a recurrent terminal adapter can all change the observed fractions.

### Paired-end mode

```bash
fqdup profile -1 R1.fq.gz -2 R2.fq.gz \
    -o paired-preview
```

R1 contributes the 5′ end. Complemented R2 contributes the 3′ end of the same fragment. Profiling each mate separately would treat both ends as 5′ observations. Check `pe_short_insert_skipped` for pairs excluded because adapter read-through could distort the end counts.

### Library-type detection

The profiler compares candidate end patterns, including a no-damage model. To interpret the reported Bayesian information criterion, let $\mathrm{k}$ count fitted parameters, $\mathrm{n}$ denote the sample size and $\mathrm{\ell}$ the fitted log likelihood.

$$
\mathrm{\mathrm{BIC}=k\log n-2\ell}
$$

Lower values favor a model after accounting for its additional parameters. A small gap gives little separation. Use preparation metadata where available. See [terminal masking](Damage-Aware-Deduplication.md) for the downstream effect of the 3′ channel.

### Mask computation

The mask records positions whose excess exceeds `--mask-threshold`. Inspect the per-position counts in the TSV before enabling collapse in `derep`.

## Output

### TSV output (`--tsv`)

Each row describes the two ends at the same offset. For example, a row at position 0 with `freq5` of 0.2194 and `freq3` of 0.0521 gives the two observed fractions at the outermost base. Check `cov5` and `cov3` before comparing them. The `mask` column records the masking decision.

`freq` values are −1 when coverage at that position is below 100 reads.

### Damage-context profile (JSON only)

The `--json` output includes a `damage_context` block: a training-free, reference-free, alignment-free summary computed by libtaph. Six scores in `[0, 1]` (or `null` when not evaluable) plus a deterministic `dominant_process` string:

```json
"damage_context": {
  "method": "training_free",
  "reference_required": false,
  "alignment_required": false,
  "dominant_process": "cytosine_deamination",
  "interpretation": "terminal C->T / G->A enrichment consistent with post-mortem cytosine deamination",
  "terminal_deamination_score": 0.87,
  "cpg_context_score": 0.42,
  "dipyrimidine_context_score": 0.06,
  "oxidative_context_score": 0.03,
  "fragmentation_context_score": 0.31,
  "library_artifact_score": 0.04,
  "evidence": {
    "d_max_5": 0.193, "d_max_3": 0.040, "lambda_5": 0.246,
    "log2_cpg_ratio": 0.38, "dipyr_contrast": 0.004,
    "ox_gt_asymmetry": 0.012, "s_oxog_mean": 0.003,
    "purine_enrichment_5prime": 0.021, "hex_shift_z": 1.2,
    "adapter_clipped": false, "flag_hex_artifact": false,
    "n_reads": 5582073
  }
}
```

`dominant_process` is one of: `cytosine_deamination`, `cpg_enriched_deamination`, `dipyrimidine_biased`, `oxidative_like`, `fragmentation_bias`, `library_artifact_likely`, `low_damage`, or `none` (insufficient coverage).

### Damage-type channels (JSON only)

The `--json` output also includes a `damage_types` array with one entry per channel (A through H). Each entry describes an independent damage mechanism detected reference-free from terminal trinucleotide context:

| Channel | Name | Mechanism | Key fields |
|---------|------|-----------|------------|
| A | `cytosine_deamination` | Post-mortem C→T at terminal positions | `d_max_5prime`, `d_max_3prime`, `validated` |
| B | `stop_codon_conversion` | CAA/CAG/CGA→TAA/TAG/TGA; reference-free deamination validator | `lrt_5prime`, `d_max_estimate` |
| C | `8_oxog_top_strand` | G→T stop codons (GAA/GAG/GGA); top-strand 8-oxoguanine | `baseline_rate`, `terminal_rate`, `uniformity_ratio` |
| D | `chargaff_gt_asymmetry` | Strand-asymmetric G→T / C→A excess; 8-oxoG cross-check | `D`, `s_gt` |
| E | `purine_enrichment` | A/G enrichment at 5' read starts; depurination or fragmentation bias | `enrichment_5prime`, `enrichment_3prime` |
| F | `8_oxog_complement` | C→A stop codons (TCA/TCG/TAC/TGC); bottom-strand 8-oxoguanine | `baseline_rate`, `terminal_rate`, `z_score` |
| G | `hydantoin_oxidation` | C→G stop codons; spiroiminodihydantoin / guanidinohydantoin products | `baseline_rate`, `terminal_rate`, `z_score` |
| H | `adenine_oxidation` | A→T stop codons (AAA/AAG/AGA); adenine oxidation or trans-lesion synthesis | `baseline_rate`, `terminal_rate`, `z_score`, `z_score_p2plus` |

`detected: true` fires when the channel's z-score exceeds 3.0 (one-sided; depletion is not flagged). All eight entries are always present regardless of whether damage is detected.

---

## Ancient fraction estimation (JSON only)

The estimate is conditional on the assumed damage in the damaged component. If its expected excess is $\mathrm{d}$ and the remaining component has no excess, the mixture gives

$$
\mathrm{E_{\mathrm{library}}=\text{π} d.}
$$

A measured excess of 0.03 is compatible with a fraction of 0.30 at $\mathrm{d=0.10}$ or 0.60 at $\mathrm{d=0.05}$. The observed excess alone cannot distinguish the two explanations. Interpret the estimate alongside preparation, read length, uncertainty and independent controls. Do not equate it with an independently measured contamination fraction.

### JSON fields

```json
"ancient_fraction": {
  "valid": true,
  "ancient": {
    "fraction": 0.850,
    "n_reads": 28249793,
    "d_max_5prime": 0.128,
    "d_max_5prime_fit": 0.267,
    "lambda_5prime": 0.475,
    "d_max_3prime": 0.125,
    "d_max_3prime_fit": 0.0,
    "lambda_3prime": 0.0,
    "rate_5prime": [...],
    "rate_3prime": [...]
  },
  "modern": { ... }
}
```

| Field | Description |
|-------|-------------|
| `fraction` | Soft-EM π (posterior-weighted damaged fraction) |
| `n_reads` | Hard-call read count (LLR > 0) |
| `d_max_5prime` | Soft-EM d_max at 5′ terminus |
| `d_max_5prime_fit` | WLS+IRLS exponential fit d_max on per-position rates |
| `lambda_5prime` | Decay constant from per-fraction exponential fit |
| `rate_5prime[15]` | Per-position T/(T+C) for reads in this fraction |

`d_max_3prime_fit = 0` when the 3′ fit cannot converge (e.g. DS libraries with
pos-0 artifact and insufficient gradient across positions 1–7).

---

## Oxidative damage channels (F, G, H)

`fqdup profile --json` reports three additional oxidative channels via
libtaph's `complement_asymmetry` block. These are distinct from the
deamination-based Channel A and the 8-oxoG uniformity check (Channel C/D):

| Channel | Substitution | Chemistry | Key JSON field |
|---------|-------------|-----------|----------------|
| F | C→A | 8-oxoG on the opposite strand read as C→A | `channel_f_z` |
| G | C→G | Further-oxidized guanine products (Gh, Sp) | `channel_g_z` |
| H | A→T | Empirical terminal A→T enrichment (mechanism uncertain) | `channel_h_z`, `channel_h_z_p2plus` |

Each channel computes a **binomial z-score** comparing the terminal
trinucleotide-context rate (positions 0–4) to a far-interior baseline
(pos ≥ 30; mid-read fallback). Detection threshold: `z > 3.0` (one-sided; depletion is not a damage signal).

### Channel H detection note

Channel H provides two scores:

- `channel_h_z` — full terminal window (positions p0–4, where p0 = 1 if a
  position-0 composition artifact is flagged, else 0).
- `channel_h_z_p2plus` — restricted to positions 2–4 only; more robust
  because position 0 carries a lower background A→T rate that dilutes the
  signal when included.

Detection fires when **either** score exceeds the threshold.

### Interpreting F/G/H in context

Genuine ancient oxidative damage typically co-elevates all three channels.
A pattern of F+/G+ with H near zero is more consistent with GC-rich
bacterial contamination (e.g. *Burkholderia*, *Pseudomonas*) driving
trinucleotide composition asymmetry: high-GC reads carry a higher density
of C-context trinucleotides at read termini relative to the interior,
inflating z-scores for channels F and G without affecting A/T-context
channel H. Extraction negative controls showing this pattern should be
checked for known lab contaminant taxa before interpreting F/G elevation
as oxidative aDNA signal.

---

## Context-resolved damage blocks (JSON only)

These blocks provide finer-grained, context-specific views of damage beyond
the scalar channel statistics above. All are computed reference-free from raw
FASTQ and are present in every `--json` output.

### `deam_context_spectrum` — 16-channel trinucleotide C→T spectrum

Reports the C→T terminal excess (terminal rate − interior rate) for each of
the 16 N[C→T]N contexts. Channel order: `ACA ACC ACG ACT CCA CCC CCG CCT GCA GCC GCG GCT TCA TCC TCG TCT`.

| Field | Description |
|-------|-------------|
| `channels` | Channel labels (string[16]) in the order used by all arrays |
| `ct_5prime_excess[16]` | 5′ terminal C→T excess per context |
| `ct_3prime_excess[16]` | 3′ terminal C→T excess per context |
| `ga_3prime_rc_excess[16]` | 3′ G→A reverse-complement excess (independent check) |
| `primary_arm` | `"5prime"` or `"3prime"` — which terminus dominates |
| `sum_positive_excess` | Scalar sum of positive 5′ entries |

The four CpG channels (next = G: ACG, CCG, GCG, TCG) are driven by
5-methylcytosine deamination; the twelve non-CpG channels reflect unmethylated
hydrolytic C→T. Comparing CpG vs non-CpG excess indicates methylation state
of the source.

### `deam_stratified_channels` — ancient vs modern damage strata

Summarises methylation and depurination signals per deamination stratum.

| Stratum | Reads selected |
|---------|----------------|
| `modern` | No terminal C→T at either end (stratum 0) |
| `bulk` | All reads |
| `ancient` | Maximum terminal C→T at both ends (stratum 4) |

Per stratum: `n_reads`, `methylation_next_cond_logodds` (log-odds CpG-context
enrichment among terminal C→T events; positive = methylated source),
`depurination_index` (terminal A+G enrichment, Channel E, restricted to stratum).

### `trinuc_spectrum_by_deam` — raw trinucleotide counts per stratum

Raw context counts underlying `deam_context_spectrum`, split by deamination
stratum. Shape: `[n_strata][64]` (64 = all trinucleotide contexts, indexed as
`prev×16 + mid×4 + next`). Four arrays: `tri_5prime_terminal`,
`tri_5prime_interior`, `tri_3prime_terminal`, `tri_3prime_interior`. Used to
compute per-stratum excess rates for any context without EM.

### `damage_channel_stats` — per-channel terminal/interior summary

Reports terminal excess, interior fraction, exponential decay constant, and
strand-balance (`coupled_balance`) for all 12 substitution channels at both
5′ and 3′ ends. Useful for detecting terminal G→T enrichment relative to C→T:
a `coupled_balance` ≫ 1 for the GT channel indicates a strand-asymmetric OxoG
library-prep artefact (Costello 2013); values near 1 support in-situ oxidation.

### `tetranuc_damage_rates` — 4-mer C→T and G→T context rates

Extends to 4-mer resolution (prev + central + next1 + next2). Four keys:
`ct_5prime`, `gt_5prime`, `ct_5prime_by_deam[5]`, `gt_5prime_by_deam[5]`.
Context keys are 4-character strings `PGNN`. Per-context fields:
`terminal_rate`, `interior_rate`, `excess`, `terminal_n`, `interior_n`.

**Stratum-monotonicity test for G→T authenticity.** The `gt_5prime_by_deam`
array (strata 0–4, where 4 = most damaged reads) should show monotonically
increasing pool-weighted G→T excess if the signal is genuine ancient oxidation —
because oxidised molecules co-occur with deaminated molecules in the ancient
fraction. An OxoG library-prep artefact introduced during sonication produces
G→T that is uncorrelated with deamination stratum and therefore gives a flat
or non-monotone stratum profile.

**GG-adjacent enrichment** (G→T elevated for 4-mer keys where prev = G or
next1 = G) is the chemical fingerprint of one-electron guanine oxidation
via oxidative hole-transport along the DNA helix, as distinct from diffuse
free-radical damage which elevates all contexts uniformly.
