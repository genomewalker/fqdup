# fqdup extend

Two copies of a fragment can differ in length because clipping removed different numbers of bases. Use `fqdup extend` to infer flanking sequence for grouping. Keep the original FASTQ alongside the extension file so `derep` can select a representative with observed bases and qualities.

```bash
fqdup extend -i sorted.fq.gz -o extended.sorted.fq.gz
fqdup derep -i sorted.fq.gz --extended extended.sorted.fq.gz -o dedup.fq.gz
```

Keep the files in the same order. For a single run, `fqdup derep --extend` can perform the extension internally. If you have original mate evidence, use the [paired workflow](Shotgun-and-capture.md#deduplicate-with-mate-support) instead.

## Algorithm

### Choose interior words

The first pass estimates which terminal positions to exclude from the graph. Use `--damage-sample` to set the sample size. If you already know how many bases to exclude, supply both `--mask-5` and `--mask-3`. These overrides skip estimation. Use `--no-damage` to skip estimation and leave the ends unmasked.

### Build the graph

A vertex represents an observed word of $\mathrm{k}$ bases. Adjacent words share $\mathrm{k-1}$ bases. A read of length $\mathrm{L}$ yields at most $\mathrm{\max(0,L-k+1)}$ words before masking and filtering. For example, a 30-base read yields 14 overlapping words at the default $\mathrm{k=17}$. Two bits per base fit a 31-base word into 62 bits. Each word and its reverse complement share a table entry with separate edge counts for the two orientations.

### Walk only unambiguous edges

Count only edges with at least `--min-count` observations. To add a base beyond the read boundary, the walk from $\mathrm{u}$ to $\mathrm{v}$ needs one supported successor of $\mathrm{u}$ and one supported predecessor of $\mathrm{v}$.

$$
\mathrm{\deg^{+}(u)=1,\qquad \deg^{-}(v)=1.}
$$

Suppose `AACGT` can continue only to `ACGTA`. If `TACGT` also leads to `ACGTA`, the reverse check stops the walk because two histories lead to the same word. The CLI accepts odd word lengths from 5 to 31.

The search tries anchors from each end inward. An interior anchor must first retrace the distance to the original boundary. Only steps beyond that boundary contribute new bases. If an anchor yields no extension, the search tries another farther in.

During retracing alone, an enabled damage model can resolve a fork between C and T or between G and A. Let $\mathrm{D}$ count support for the potentially damaged base (T or A), $\mathrm{U}$ support for the other base and $\mathrm{p}$ the modelled damage probability at that distance, including background. The walk chooses the other base and skips the reverse check for that step when

$$
\mathrm{\frac{D}{U+D}\leq\min(0.25,p+0.05)\quad\text{and}\quad U\geq 2\times D.}
$$

For example, with 18 observations of C and 2 of T, the T fraction is 0.10. A model probability of 0.08 gives a cutoff of 0.13, so retracing can follow C. The same fork beyond the boundary stops extension.

## Output format

The output uses four-line FASTQ records in input order. Headers and original qualities are preserved. Added bases at either end receive `#` (Phred 2). A `.gz` suffix selects compressed output.

**Use this file only for grouping.** When the fitted profile masks terminal positions, the writer can replace 5′ C/T with byte `0x01` and 3′ G/A with byte `0x02` inside the original sequence. This can happen even when no bases were added. Supply this file to `--extended` and keep the original reads as `-i`. Compare [group counts](cluster-format.md) before interpreting a fall in the number of distinct sequences.

---

## CLI reference

```
fqdup extend -i INPUT -o OUTPUT [options]

Required files
  -i FILE                     Input merged FASTQ (.gz or plain)
  -o FILE                     Output extended FASTQ

K-mer graph
  -k INT                      K-mer size, odd, 5-31 (default 17)
  --min-count INT             Minimum edge support (default 2)
  --max-extend INT            Maximum bases added per side, 1-255 (default 100)
  --min-qual INT              Exclude bases below this Phred quality (default 20)
  --threads INT               Worker threads (default 1)
  --bbhash                    Use a BBHash minimal perfect hash for word lookup
                              (default is binary search)

Damage handling
  --library-type auto|ds|ss   Library type for damage model (default auto)
  --no-damage                 Skip damage estimation and terminal masking
  --mask-5 N                  Exclude N bases at the 5′ end when building the graph
  --mask-3 N                  Exclude N bases at the 3′ end. Supply both masks.
  --mask-threshold F          Excess damage threshold for masking (default 0.05)
  --damage-sample INT         Reads to sample for damage estimation (default 1000000, 0 samples all reads)
  --no-damage-qc              Disable the adapter-stub/hexamer QC pass
  --damage-qc-scan-reads INT  Reads sampled for adapter-stub detection (default 1000000, 0 samples all reads)
  --damage-clip-pass MODE     off|report|refit (default is report)
                              report flags detected adapter stubs
                              refit excludes affected positions and repeats the fit
```

An even-length word can equal its reverse complement, making the edge orientation ambiguous. This is why `k` must be odd. Supply a file path because the graph and extension passes reread the input. Standard input cannot be rewound.

---

[Memory planning](Performance.md#memory) · [Deduplication](Derep.md)
