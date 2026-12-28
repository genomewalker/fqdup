# fqdup profile

## Purpose

`fqdup profile` profiles ancient DNA deamination damage and computes the
per-position mask that would be applied by `fqdup extend` and `fqdup derep
--damage collapse`. It is a standalone diagnostic command, run it before the
full pipeline to inspect the damage profile, verify that library-type
auto-detection is correct, and decide whether `--damage collapse` is warranted.

---

## Usage

```bash
fqdup profile (-i FILE | -1 R1.fq -2 R2.fq) [options]
```

`-i` and `-1`/`-2` can be combined: the merged stream carries both termini and
the raw pairs add extra 5'/3' depth, finalized as separate accumulators (not
pooled). At least one input mode is required.

### Options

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

## Algorithm

`fqdup profile` is a fully multi-threaded single-pass profiler. The producer
streams the FASTQ into batches of 8,192 sequences; N worker threads each
own their own `SampleDamageProfile` (no locking). After all reads are
processed, the per-thread profiles are merged and finalized in a single call.

The profiling and finalization logic is provided by
[libtaph](https://github.com/genomewalker/libtaph). It measures
four biological channels per position:

- **5' C→T**, T/(T+C) at positions 0–14 from the 5' end
- **3' G→A decay**, A/(A+G) at positions 0–14 from the 3' end
- **3' G→A spike**, amplitude at 3' position 0 (ligation-site signal in SS libraries)
- **3' C→T**, T/(T+C) at 3' positions 0–14 (SS-original reads only)

Background rates are **tail-anchored**: estimated from positions 20..49 of
the terminal accumulator (denom ≥ 100), where the exponential damage
component has decayed by 1–2 orders of magnitude. This avoids the bias of a
global-mean baseline, which leaks deamination signal into `b` and collapses
`d_max` in damaged libraries.

Alongside `d_max` libtaph reports a per-channel **area-excess** statistic
(sum of `rate − bg` over the first 10 positions) and a likelihood-ratio
score against the bg-only null. These are non-parametric companions used by
the classifier when the exponential fit is noisy.

### Paired-end mode

When `fqdup profile` is given `-1/-2`, the profiler runs in native PE mode:
`R1[i]` maps to top-strand 5'-end position `i` and the complement of `R2[i]`
maps to top-strand 3'-end position `i` of the **same fragment**. Running SE
on each mate separately would attribute R2's 5'-end signal to a non-existent
second 5' damage process and would pollute ct5 with bottom-strand G→A.

Pairs whose insert length is shorter than the read length read into the
sequencing adapter; their bases would otherwise imprint adapter composition
onto the terminal channels (the failure mode that produced the
`LV7001884491` v8 SS_orig misclassification of a DS library). libtaph
detects short-insert pairs by R1/R2 overlap (15 bp window, ≤3 mismatches)
and skips them. The skip count is reported as `pe_short_insert_skipped`.

### Library-type detection

A 7-model BIC competition determines whether the library is double-stranded
(DS) or single-stranded (SS, complement-only or original-strand). The models
jointly evaluate which combination of channels explains the data better than
the null (no damage). The winning model is reported along with individual BIC
scores and channel amplitudes.

See [[Damage-Aware-Deduplication]] for a full description of the classifier.

### Mask computation

After finalization, positions where the observed excess deamination rate
exceeds `--mask-threshold` are flagged for masking. The mask is reported in
the human-readable output and, if `--tsv` is specified, in the per-position
table.

---

## Output

### Human-readable report

```
=== fqdup damage ===
Input:   merged.fq.gz
Threads: 16
Reads:   5,582,073 scanned
Length:  min=30  mean=91.2  max=150

Library: DS (auto-detected)
  BIC  bias=0.0  DS=125432.1  SS=42.0  SS_full=89.3
  winner=DS  second=SS_full  margin=125342.8
  post p_ds=1.000  p_ss=0.000  p_bias=0.000  p_winner=1.000
  fit  CT5_amp=0.1928  ΔBIC=125432.1  GA3_amp=0.0403  ΔBIC=1248.7  GA0_amp=0.0201  ΔBIC=22.3  CT3_amp=0.0012  ΔBIC=0.1
  5' terminal shift: +0.0193  (z=18.4)
  3' terminal shift: +0.0040  (z=3.9)

5'-end   d_max=0.1928  lambda=0.246  bg=0.4872
3'-end   d_max=0.0403  lambda=0.069  bg=0.5091
combined d_max=0.1928  (source=5prime) [validated]

Mask threshold: 0.05 → 1 position masked (pos 0)

pos  5'_CT   5'_GA   3'_GA
---  ------  ------  ------
  0  0.2194  0.4895  0.0521  *
  1  0.1571  0.4888  0.0458
  2  0.1048  0.4891  0.0432
  ...
```

The banner reads `=== fqdup damage ===` regardless of the `profile` subcommand
name — a leftover from the tool's pre-rename internals, not a typo in your
invocation.

Fields:

- **Library**, DS or SS, auto-detected or forced. Composition-bias warnings are printed if the read-end base composition makes library-type detection unreliable.
- **BIC**, BIC scores for the null model (bias), DS, SS, and SS-full (diagnostic). Higher means better fit.
- **winner / second / margin**, The two best-scoring models by BIC and the gap between them; `[artifact-contaminated: ...]` is appended when the library-artifact checks flag the winner.
- **post p\_ds / p\_ss / p\_bias / p\_winner**, Posterior model probabilities; `[low confidence]` when `p_winner` is below the classifier's confidence threshold.
- **fit**, Amplitude and ΔBIC for each of the four biological channels.
- **terminal shift / z-score**, Observed minus background T/(T+C) or A/(A+G) at the terminal positions; the z-score indicates significance.
- **d_max / lambda / bg**, Exponential decay parameters for each end, and the combined d_max (the larger of the two, used as the aggregate damage indicator).
- **\[validated\] / \[mixture\] / \[ARTIFACT\]**, Additional flags from the libtaph classifier. `[ARTIFACT]` signals the damage pattern is inconsistent with genuine ancient DNA.
- **Mask threshold**, Which positions exceed the threshold and would be masked in `fqdup extend` / `fqdup derep --damage collapse`.
- **Per-position table**, Observed T/(T+C) and A/(A+G) frequencies at each of the first 15 positions; `*` marks masked positions.
- **adapter stubs** (when detected), Per-end read fraction over all reads:
  `adapter stubs: 5'=CTCTTC (1.2% of reads) 3'=TTTCCC (1.6% of reads)`.
  If stubs are present at > ~0.5% run `fqdup trim` before `fqdup extend` to
  remove them. The same fractions appear in `--json` as
  `adapter_stub5_read_fraction`, `adapter_stub3_read_fraction`, and
  `adapter_stub_reads_checked`. Stubs are a **DS-only** phenomenon; SS
  libraries have no P5 adapter at the 5′ end and will never show a 5′ stub.

- **`NOTE: adapter artifact — 5' fit start=posN  3' fit start=posN (d_max corrected to peak of pos1-5)`** (when present), printed when base-composition at the ligation junction suppresses the expected damage signal at position 0. This is **not** an untrimmed adapter stub. The adapter's terminal bases set the nucleotide composition at the first (5′) or last (3′) sequenced position of a read, creating a systematic deviation from the interior baseline that is unrelated to deamination chemistry.

  Two patterns trigger the 5′ flag:
  - *Classic*: pos-0 C→T rate is below the interior baseline while pos-1 is above — the adapter's terminal base is predominantly not a C, suppressing T at pos-0.
  - *Jump*: pos-1 is clearly elevated (> 2%) and the pos-0 → pos-1 jump exceeds 3 percentage points — the ligation composition masks the depletion against an elevated baseline.

  For the 3′ end, two patterns set `position_0_artifact_3prime`:
  - *SS ligation spike*: pos-0 A/(A+G) is more than 5 percentage points above
    the pos-1–4 mean — the CircLigase ligation junction elevates A at the
    terminal position unrelated to deamination.
  - *DS blunting gap*: pos-0 G→A is depleted (shift < −0.005 vs interior)
    while pos-1 is clearly elevated (shift > 0.01) and the pos-0 → pos-1 jump
    exceeds 3 percentage points — adapter-mediated blunting suppresses the
    terminal G→A signal in DS libraries. Only detectable by comparing pos-0
    to pos-1 directly; averaging pos-1–4 dilutes the signal below threshold.

  When flagged, libtaph searches for the BIC-optimal decay start position (1–10) and `d_max` is set to the peak damage rate over positions 1–5. The `fit start=posN` value is the position where the exponential decay fit begins. Reported d_max values remain biologically meaningful; only the fit anchor shifts.

### TSV output (`--tsv`)

```
pos	end5	freq5	end3	freq3	mask	cov5	cov3
0	5prime	0.219400	3prime	0.052100	1	5582073	5582073
1	5prime	0.157100	3prime	0.045800	0	5581842	5581842
...
```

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

`fqdup profile --json` includes an `ancient_fraction` block when bulk d_max > 0.01.
It decomposes reads into a damaged and non-damaged class using
a soft-EM approach rather than a hard LLR threshold.

### Method

A per-read log-odds score (LLR) is computed from the per-position C→T and G→A
rates. Instead of hard-classifying reads at LLR > 0, each read contributes to
the fraction accumulators with a **posterior weight**:

```
P(damaged | read) = sigmoid(LLR + log(π / (1 − π)))
```

where π is a prior estimate derived from the ratio of bulk d_max to the
per-fraction LSD d_max. This weighting is applied over the first `N_SOFT_POS`
terminal positions for both 5′ and 3′ accumulators.

The result is that at **high endogenous fractions** (high PPV), soft-EM and
hard-call estimates agree closely. At **low endogenous fractions** where the
hard-call damaged pool is dominated by false positives, soft-EM yields a
lower, more accurate π and d_max.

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

## Typical workflow

Run `fqdup profile` first to inspect the profile before committing to
`--damage collapse`:

```bash
fqdup profile -i merged.fq.gz --tsv damage_profile.tsv
```

Then use the output to decide:

1. **d_max_5 < 0.02 and d_max_3 < 0.02**, no meaningful damage; skip
   `--damage collapse` in `fqdup derep` entirely.

2. **Library type looks wrong**, override with `--library-type ds|ss` in
   `fqdup profile` first to confirm, then pass the same flag to `fqdup extend`
   and `fqdup derep`.

3. **mask-threshold produces too many / too few masked positions**, adjust
   `--mask-threshold` and re-run `fqdup profile` until the masked zone matches
   the damage plot. Then pass the same threshold to `fqdup extend` and
   `fqdup derep`.

4. **Supply manual parameters**, use the printed d_max and lambda values
   directly:

```bash
fqdup derep \
  -i nonext.deduped.fq.gz -o nonext.final.fq.gz \
  --min-length 30 --damage collapse \
  --damage-dmax5 0.193 --damage-lambda5 0.246 \
  --damage-dmax3 0.040 --damage-lambda3 0.069 \
  --mask-threshold 0.05
```

This skips Pass 0 in `fqdup derep` and uses the pre-computed parameters.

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
