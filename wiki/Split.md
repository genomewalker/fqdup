# fqdup split

[Profile the library](Damage.md) · [Joint evidence](#joint-evidence) · [Model files](#model-files)

`fqdup split` partitions reads by evidence of terminal damage. An ancient fragment can have no informative bases at either end. Keep the unresolved reads so you can report how much of the library the classifier could evaluate.

## Preview and separate

Run `profile` first and inspect `preview/report.json` before writing any FASTQ files. If the preparation is known, give both commands the same `--library-type ds` or `--library-type ss`. Use the same input and fresh output directories.

```bash
fqdup profile -i dedup.fq.gz -o preview
fqdup split -i dedup.fq.gz -o separated
```

| File in `separated/` | What it contains |
|---|---|
| `selected.fq.gz` | Reads that satisfied the selection rule |
| `remainder.fq.gz` | Reads assigned to the remainder by that rule |
| `unresolved.fq.gz` | Reads for which the method abstained |
| `report.json` | The decision and counts for this run |

Check that the three FASTQ counts sum to the input count. If 120 of 1,000 reads are selected and 400 are unresolved, the selected reads account for 12% of the input and 20% of the 600 classified reads. State which denominator you used. Neither percentage estimates the age of the remaining molecules. If the preparation cannot be resolved, all reads can be unresolved and the second percentage is undefined.

## Joint evidence

For merged, deduplicated fragments with a known preparation, `--joint-split` uses overlaps with other reads to infer the base before a possible substitution. For example, a terminal T in the query is more informative when every qualifying overlapping read carries C at that site. These supporting reads are called witnesses.

```bash
fqdup profile -i dedup.fq.gz -o joint-preview --joint-split --library-type ds
fqdup split -i dedup.fq.gz -o joint --joint-split --library-type ds
```

The input limit is 1,000,000 query fragments and 100,000,000 query bases. The model scores eligible fragments of 30–1,000 bases. It divides the data into five folds. For each held-out fold, two other folds estimate interior frequencies and two fit the end patterns.

The joint method measures how often a read differs from a precursor base
inferred from overlapping reads. It fits its own end pattern. The
[profile curve](Damage.md#reading-a-terminal-curve) measures a different
quantity, such as the fraction of T among C and T at each offset.

1. **Find an overlap.** Count inward from zero. The terminal test covers offsets 0–4 and uses one exact 16-base seed at offsets 5–20. The internal control covers 9–13 with its seed at 14–29. Seed bases require Q20 or better. A seed is excluded if it has more than 64 query occurrences or more than 64 witness occurrences.
2. **Check the site.** Require at least 19 usable positions including the tested site. Both query and witness bases there must reach Q30. Qualifying witnesses must agree on the precursor. In the shared interior, one mismatch is allowed only with at least 31 exact matches.
3. **Check each end.** The terminal mismatch rate must exceed the internal rate by at least four pooled standard errors. The fitted curve averaged across folds must have a positive peak at offset 0 and fall to at most half that peak by offset 4.
4. **Evaluate the mismatch.** Use the fit for the query’s held-out fold to obtain the local intensity $\mathrm{q}$ and its end-specific peak $\mathrm{q_{\max}}$. The control rate $\mathrm{c}$ depends on the end and whether at least 24 positions outside the site support the match. Each group’s rate is smoothed toward the pooled rate for that end.

$$
\mathrm{q\geq\max\left(\frac{q_{\max}}{4}, 4\times(1-q)\times c\right).}
$$

With $\mathrm{c=0.01}$, the second condition gives $\mathrm{q\geq 0.04/1.04}$, about 0.0385. A peak of 0.20 raises the requirement to 0.05. A local intensity of 0.04 therefore fails even though it clears the control-rate condition.

One qualifying mismatch selects the read. Assignment to the remainder requires both ends to pass the library checks and either no candidate product bases or witness agreement with every such base. Other reads stay unresolved.

### Recovery with additional witnesses

Use `--witness-fastq other.fq.gz` when you have additional merged reads from the same specimen, extract, treatment and preparation. Supply the option to both commands. The extra reads supply evidence only. They never enter the fitted model or output FASTQ files.

The second pass can recover an unresolved query with two qualifying sites, or one qualifying outermost site supported by at least two records at different inward offsets. Count `recovered.fq.gz` as a fourth partition of the original queries. Keep the primary selections separate so you can see how much the extra evidence contributed. The [joint split specification](https://github.com/genomewalker/fqdup/blob/v2.3.0/JOINT_SPLIT.md) gives the witness limits and filtering rules.

## Model files

Use `-o DIR` to reproduce the profile preview. Naming `--out-damaged`, `--out-undamaged` and `--out-unresolved` invokes the legacy classifier, which can make different assignments. Supply an unresolved destination so the run can preserve reads if the fraction cannot be estimated.

To reuse a fit with that classifier, pass **one** model input. `--model-bin` reads the full model from `profile --model-bin-out`. `--damage-json` reads the scalar model from `profile --damage-json-out`. Keep the originating read set with the model. By default, split checks the input digest and rejects a mismatch.

For a read $\mathrm{x}$, the likelihood ratio measures how strongly its sequence favors the damaged model over background. Let $\mathrm{\text{π}}$ be the prior damaged fraction used for scoring and $\mathrm{\text{τ}}$ the posterior log-odds threshold set by `--split-threshold`. The rule is

$$
\mathrm{\log\frac{P(x\mid\mathrm{damaged})}{P(x\mid\mathrm{background})}
\geq \text{τ}-\log\frac{\text{π}}{1-\text{π}}.}
$$

At the default $\mathrm{\text{τ}=0}$, a prior of 0.10 requires a likelihood ratio of at least 9. At a prior of 0.50, a ratio of 1 suffices.

For `LOW_ABUNDANCE`, the classifier ranks the $\mathrm{N}$ eligible reads by score and selects the top $\mathrm{\lfloor\text{π}\times N\rfloor}$. Ties at the cutoff are resolved in input order. A nonzero `--split-threshold` is incompatible with this rule.

[Return to the tutorial](Shotgun-and-capture.md) · [All commands](Usage.md)
