# fqdup trim

Use `fqdup trim` to remove residual adapter fragments from merged reads or to process single-end reads. For raw paired reads, start with [merge](Merge.md) so the overlap can inform clipping.

## Residual stubs in merged reads

```bash
fqdup trim -i merged.fq.gz -o cleaned.fq.gz
```

Run this before [sorting](Sort.md) if you are starting from a merged FASTQ. Do not trim reads between `merge --derep-evidence` and `derep --evidence`. Evidence belongs to the original merged records.

The detector compares the frequency of each six-base word $\mathrm{w}$ at a read end and in the interior. For positive frequencies, the enrichment criterion is

$$
\mathrm{\log_2\frac{f_{\mathrm{end}}(w)}{f_{\mathrm{interior}}(w)}>3.}
$$

A word at 1% at the end and 0.1% inside passes the eightfold threshold. A word at exactly 0.8% with the same background does not. The detector excludes 5′ words starting in T and 3′ words ending in A because deamination can enrich those bases. It looks for 3′ stubs only when it finds 5′ stubs and retains up to five words per end.

The clipper removes one matching word at the start, then repeatedly removes matching words at the end. It trims the quality string by the same amounts. A 24-base read losing one six-base word at each end has 12 bases left and fails the default length filter.

| Option | Effect |
|---|---|
| `--scan-reads N` | Sample the first million reads by default. Zero scans all reads and increases buffering. |
| `--stub5 SEQ` or `--stub3 SEQ` | Supply a literal six-base word and bypass detection. |
| `--min-length N` | Keep at least this many bases after clipping. The default is 15. |

## Raw single-end reads

```bash
fqdup trim --single-end -i raw.fq.gz -o cleaned.fq.gz \
    --min-length 30 --quality-trim ends --min-phred 10
```

This example removes low-quality ends and then filters by retained length. A low-quality interior base alone will not shorten the read.

When providing adapters, set `--adapter-min-overlap` explicitly. Fixed end clips come first. At the 5′ end the matcher looks for the longest adapter suffix matching the start of the read. At the 3′ end it finds the first full match or a terminal prefix long enough to qualify. Matches are exact. Quality trimming follows the adapter cuts.

[Check end composition](Damage.md) · [Choose a deduplication route](Derep.md#choose-an-input)
