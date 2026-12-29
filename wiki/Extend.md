# fqdup extend

Use `fqdup extend` when different clipping boundaries may have left two copies of a fragment at different lengths. The extension supplies a grouping key. The original read supplies the observed bases.

```bash
fqdup extend -i sorted.fq.gz -o extended.sorted.fq.gz
fqdup derep -i sorted.fq.gz --extended extended.sorted.fq.gz -o dedup.fq.gz
```

Keep the files in the same order. For a single run, `fqdup derep --extend` can perform the extension internally. If you have original mate evidence, use the [paired workflow](Shotgun-and-capture.md#deduplicate-with-mate-support) instead.

## Algorithm

### Choose interior words

The first pass estimates which ends to exclude when building the graph. Use `--damage-sample` to set the sample size. Explicit masks or `--no-damage` bypass estimation.

### Build the graph

A vertex represents an observed word of $\mathrm{k}$ bases. Adjacent words share $\mathrm{k-1}$ bases. A read of length $\mathrm{L}$ yields at most $\mathrm{\max(0,L-k+1)}$ words before masking and filtering. Two bits per base fit a 31-base word into 62 bits. Storing both orientations lets a left extension use the same search on the reverse complement.

### Walk only unambiguous edges

A step from $\mathrm{u}$ to $\mathrm{v}$ requires a unique successor for $\mathrm{u}$ and a unique predecessor for $\mathrm{v}$.

$$
\mathrm{\deg^{+}(u)=1,\qquad \deg^{-}(v)=1.}
$$

Suppose `ACG` can continue only to `CGT`. If `TCG` also enters `CGT`, walking forward would join two possible histories. The reverse check stops that walk.

The worker starts from the outermost clean anchor at each end. It traverses the bases between the anchor and the original boundary before adding new bases. It stops at a branch or the extension limit. Reads without a clean anchor pass through unchanged.

The writer preserves input order. Added bases have Phred 2. Original qualities stay unchanged. Compare the [group counts](cluster-format.md) before interpreting a decrease in distinct sequences as evidence of more duplicates.

## Output format

`fqdup extend` produces a standard FASTQ file. The FASTQ header lines and
original sequence/quality are preserved; added bases are appended with quality
`#`. The output can be `.gz` (auto-detected from file extension) or plain text.

---

## CLI reference

```
fqdup extend -i INPUT -o OUTPUT [options]

Required:
  -i FILE                     Input merged FASTQ (.gz or plain)
  -o FILE                     Output extended FASTQ

K-mer graph:
  -k INT                      K-mer size, odd, 5-31 (default: 17)
  --min-count INT             Minimum edge support (default: 2)
  --max-extend INT            Maximum bases added per side, 1-255 (default: 100)
  --min-qual INT              Exclude bases below this Phred quality (default: 20)
  --threads INT               Worker threads (default: 1)
  --bbhash                    Use BBHash MPHF for k-mer lookup instead of binary
                              search; saves ~6 GB RAM at DS4 scale but is slower
                              for most datasets (default: off)

Damage handling:
  --library-type auto|ds|ss   Library type for damage model (default: auto)
  --no-damage                 Skip damage estimation; no terminal masking
  --mask-5 N                  Manually mask N bp at 5' end (skips Pass 0; requires --mask-3)
  --mask-3 N                  Manually mask N bp at 3' end (skips Pass 0; requires --mask-5)
  --mask-threshold F          Excess damage threshold for masking (default: 0.05)
  --damage-sample INT         Reads to sample for damage estimation (default: 1000000; 0=all)
  --no-damage-qc              Disable the adapter-stub/hexamer QC pass
  --damage-qc-scan-reads INT  Reads sampled for adapter-stub detection (default: 1000000; 0=all)
  --damage-clip-pass MODE     off|report|refit (default: report). `report` only flags
                              detected adapter stubs; `refit` re-runs the damage fit
                              with the stub-contaminated positions excluded.
```

`k` must be odd — an even k allows self-reverse-complement (palindromic)
k-mers that corrupt the canonical fwd/rev edge orientation. `fqdup extend`
does not read from stdin: the 3-pass algorithm needs to re-read the input file.

---

[Memory planning](Performance.md#memory) · [Deduplication](Derep.md)
