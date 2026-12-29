# fqdup trim

Use `fqdup trim` to remove residual adapter fragments from merged reads or to process single-end reads. For raw paired reads, start with [merge](Merge.md) so the overlap can inform clipping.

## Residual stubs in merged reads

```bash
fqdup trim -i merged.fq.gz -o cleaned.fq.gz
```

Run this before [sorting](Sort.md) if you are starting from a merged FASTQ. Do not trim reads between `merge --derep-evidence` and `derep --evidence`. Evidence belongs to the original merged records.

The detector compares each six-base word $\mathrm{w}$ at a read end and in the interior. It requires at least 20 occurrences in each sample. Divide each count by the total number of words sampled in that region to obtain the two frequencies. A candidate must satisfy

$$
\mathrm{\log_2\frac{f_{\mathrm{end}}(w)+10^{-12}}{f_{\mathrm{interior}}(w)+10^{-12}}>3.}
$$

For example, 100 occurrences in 10,000 end words and 20 in 20,000 interior words give frequencies of 1% and 0.1%. This passes the enrichment test. With only 80 end occurrences the ratio before smoothing is exactly eight, which falls short of the strict cutoff.

Deamination can enrich T at the 5′ end and A at the 3′ end. If the most enriched qualifying 5′ word starts with T, the detector calls no stubs at either end. Otherwise it keeps up to five qualifying 5′ words that start with another base. Only then does it look for 3′ stubs, keeping up to five qualifying words that end in a base other than A.

The clipper removes one matching word at the start, then repeatedly removes matching words at the end. It trims the quality string by the same amounts. A 24-base read losing one six-base word at each end has 12 bases left and fails the default length filter.

| Option | Effect |
|---|---|
| `--scan-reads N` | Sample the first million reads by default. Zero scans all reads and increases buffering. |
| `--stub5 SEQ` or `--stub3 SEQ` | Supply a literal six-base word. Either option disables automatic detection at both ends. |
| `--min-length N` | Keep at least this many bases after clipping. The default is 15. |

## Raw single-end reads

```bash
fqdup trim --single-end -i raw.fq.gz -o cleaned.fq.gz \
    --min-length 30 --quality-trim ends --min-phred 10
```

Single-end mode requires an explicit `--min-length`. The example trims bases below Phred 10 from either end, then keeps reads with at least 30 bases. A low-quality interior base alone will not shorten a read. The default `ends` policy requires `--min-phred`. To keep all qualities, use `--quality-trim none` and omit `--min-phred`.

Supply adapters with `--adapter5` or `--adapter3` and set `--adapter-min-overlap` explicitly. After fixed end clips, the matcher looks for the longest 5′ adapter suffix matching the start of the read. At the 3′ end it finds the first full match or a terminal prefix long enough to qualify. Matches are exact. Quality trimming follows the adapter cuts.

[Check end composition](Damage.md) · [Choose a deduplication route](Derep.md#choose-an-input)
