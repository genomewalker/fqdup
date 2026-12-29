# fqdup split

[Profile the library](Damage.md) · [Joint evidence](#joint-evidence) · [Model files](#model-files)

`fqdup split` partitions reads by evidence of terminal damage. A read from an ancient molecule can have no informative terminal bases. Keep the unresolved records when estimating how much of the library the classifier could evaluate.

## Preview and separate

Run both commands on the same input. Choose fresh output directories.

```bash
fqdup profile -i dedup.fq.gz -o preview
fqdup split -i dedup.fq.gz -o separated
```

Read `preview/report.json` first. If you know the preparation, supply the same `--library-type ds` or `--library-type ss` to both commands. The library type determines which patterns the classifier looks for at each end.

| File in `separated/` | Meaning |
|---|---|
| `selected.fq.gz` | Reads satisfying the selection rule |
| `remainder.fq.gz` | Reads evaluated and retained outside the selected set |
| `unresolved.fq.gz` | Reads for which the method abstained |
| `report.json` | Decision and counts for the run |

The three FASTQ counts should add up to the input count. If the library cannot be classified, all reads can be unresolved. Report that count separately. Treating every unselected read as modern would bias the estimate.

## Joint evidence

For merged, deduplicated fragments with a known preparation, the optional joint method looks for other fragments that establish the precursor base. The following example uses a double-stranded library.

```bash
fqdup split -i dedup.fq.gz -o joint --joint-split --library-type ds
```

The implementation accepts up to one million query fragments and 100 million query bases. It fits the signal in five folds so a query does not determine its own calibration.

1. For a test in the first five terminal positions, look immediately inward for an exact 16-base seed with qualities of at least Q20. Discard overly repetitive seeds with more than 64 occurrences.
2. Check the surrounding sequence. Require 19 usable positions including the tested site and unanimous precursor support from compatible witnesses at Q30 or better at that site.
3. Estimate background mismatches at internal offsets 9–13. The pooled end excess must reach four standard errors. At the fifth position, the signal must have fallen to at most half the positive peak.
4. Compare the fold-averaged local intensity $\mathrm{q}$ with the peak $\mathrm{q_{\max}}$ and the smoothed control mismatch rate $\mathrm{b}$.

$$
\mathrm{q\geq\max\left(\frac{q_{\max}}4,\ 4(1-q)b\right).}
$$

For $\mathrm{b=0.01}$, the second term requires $\mathrm{q\geq 0.04/1.04}$, or about 3.85%. A peak of 20% raises the actual requirement to 5%. An informative site must clear both conditions.

A separate `--witness-fastq` supplies additional evidence for recovery. Account for `recovered.fq.gz` separately when using this mode. See the [joint split specification](https://github.com/genomewalker/fqdup/blob/v2.3.0/JOINT_SPLIT.md) for the controls and output accounting.

## Model files

The explicit-output interface supports `--out-damaged`, `--out-undamaged` and `--out-unresolved`. Use `--model-bin` when reusing a fitted model and keep its corresponding `--damage-json` and input provenance together. Check the model and library match before interpreting the calls.

In the detected-signal likelihood path, the log likelihood ratio compares the read under damaged and background models. With prior damaged fraction $\mathrm{\text{π}}$, a posterior log-odds threshold $\mathrm{\text{τ}}$ implies

$$
\mathrm{\log\frac{P(x\mid\mathrm{damaged})}{P(x\mid\mathrm{background})}
\geq \text{τ}-\log\frac{\text{π}}{1-\text{π}}.}
$$

Lower prior abundance requires stronger read evidence. The low-abundance ranking path instead selects from the upper tail of the score distribution. A rank in that tail is specific to the fitted library.

[Return to the tutorial](Shotgun-and-capture.md) · [All commands](Usage.md)
