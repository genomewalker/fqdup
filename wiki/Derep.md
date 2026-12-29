# fqdup derep

[Choose an input](#choose-an-input) · [Family models and mate evidence](Family-models.md) · [Standard correction](PCR-Error-Correction.md)

## Purpose

`fqdup derep` selects one original FASTQ record per sequence cluster. Identical
sequences can come from different molecules. Without molecular tags, the
number of clusters estimates library complexity and cannot establish the
origin of each read. Use `--no-error-correct` to group by sequence alone
with the selected strand and damage settings.

## Choose an input

The [Shotgun and capture tutorial](Shotgun-and-capture.md) walks through both input routes. Target enrichment alone does not require the experimental `capture` model.

| Available data | Input order | Options |
|---|---|---|
| Merged reads alone | Sort by read ID | Standard model by default |
| `merged.fq` and `evidence.bin` from one merge | Keep the exact merge output order | `--evidence` |
| Full, ungapped inserts and both original mates | Sort all three files by matching ID | `--mate1` and `--mate2` |

### Protecting rare changes with the original reads

To save mate support, add `--derep-evidence` when you [merge](Merge.md).
Pass the resulting files to `derep` without sorting, trimming or filtering.

```bash
fqdup merge -1 R1.fq.gz -2 R2.fq.gz -o merged --derep-evidence
fqdup derep -i merged/merged.fq -o guarded.fq.gz --evidence merged/evidence.bin
```

`evidence.bin` uses one byte per merged base plus 16 bytes per file. Each
byte records support from both mates, support from a single covering mate,
or no support. If the final consensus introduces a base absent from both
mates, it receives zero support. A checksum covers the headers, sequences,
qualities and support bytes in order. Keep the raw data for reanalysis.

Both `--evidence` and the raw pair of options below select `guarded`.
Choose one source. Without either source the default is `standard`. Use a
single library with error correction enabled and without extensions, prior
counts or damage masking.

If you already have merged reads and no evidence file, use sorted raw mates.

```bash
fqdup derep -i merged.sorted.fq.gz -o guarded.fq.gz --damage off \
    --mate1 R1.sorted.fq.gz --mate2 R2.sorted.fq.gz
```

The guard checks each proposed `oriented` join, including singleton rescue.
Within the overlap, two agreeing mates can protect a base change. Outside
the overlap, repeated sequences or linked changes can protect an insert.
A single change seen once by one mate cannot split a family.

When two singleton sequences differ at just one singly covered position,
the guard can choose the better supported read. It compares raw qualities
at that position and checks other fragments in the same library for
corroborating or competing bases. Strong competing evidence preserves
the original choice. The tie-break changes only which original FASTQ record
represents the family.

Use full, ungapped inserts with the original 5′ ends. R1 starts at the left
end and R2 starts at the right end on the opposite strand. A trimmed end,
an indel or a consensus that introduces a third base can break this mapping.
Supply uppercase DNA and Phred+33.

The following requirements apply only to the raw mate join. A consensus
A, C, G or T absent from both mates fails this join because the source
pairing cannot be verified. Use the same ID in all three files,
in strictly increasing byte order. The first header token identifies each
record. A trailing `/1` or `/2` is ignored for matching. Remove any prefix
added only to the merged ID, such as AdapterRemoval’s `M_`, before sorting.
The two raw files must contain the same IDs in lockstep. Extra raw pairs
are fine. No molecular tags or reference are needed.

Agreement across mates supports the base on the sequenced fragment. An
inherited PCR change can have exactly the same support as a genuine allele.
This option favors marker retention at the expense of duplicate recovery
in that case.

### Other family models

In plain mode, the experimental
`--family-model capture` protects repeated sequences. Pool lanes from the
same library before sorting. Keep different physical libraries separate.

```bash
fqdup derep -i sorted.fq.gz -o capture.fq.gz \
    --family-model capture --capture-evidence support.tsv
```

`--capture-evidence` is optional. It reports competing bases in local
sequence neighborhoods and leaves the chosen representatives unchanged.
`anchor_row` is a one-based output FASTQ record number. `position` is a
one-based offset in that record. For a minus-strand witness, reverse
complement its output sequence before checking the base. The quality
and PCR scores test alternative explanations for the observed calls.
Copies can descend from a single amplification error. A supported pair
alone cannot establish two original molecules or a genotype.

For collapsed capture reads that retain their original orientation,
`--family-model oriented` also groups repeated sequences that differ by
substitutions. It keeps reverse complements distinct. The method separates
variants when both have repeated 21-base contexts at two other read
lengths, or when both recur here and at another length. For reads of at
least 30 bases, an isolated single copy can join a family if all repeated
sequences within three substitutions point to one unprotected component.
A variant observed at only one length can still be lost.
Use `capture` for the more conservative treatment of rare variants.

```bash
fqdup derep -i sorted.fq.gz -o oriented.fq.gz --damage off --family-model oriented
```

This experimental mode chooses the most abundant sequence in each group,
using the first occurrence to break ties. It ignores base qualities. Links
in the cluster file describe differences from the representative, not
inferred PCR ancestry.

## Standard deduplication

Pick one of three modes for a library sorted by read ID.

```bash
fqdup derep -i sorted.fq.gz -o plain.fq.gz
fqdup derep -i sorted.fq.gz -o auto.fq.gz --extend
fqdup derep -i sorted.fq.gz -o supplied.fq.gz --extended extended.sorted.fq.gz
```

### Extension handling

Plain mode works directly on the original reads. The other modes first group
reads by extended sequence, choosing the longest original per group and the
first occurrence on ties. The final pass works on those originals and carries
their group counts into PCR correction. The output contains no extension bases.
The selected representative for each group is subject to the final length filters.

Use `--extend` to build extensions with the built-in graph. Use `-e` or
`--extended FILE` for precomputed extensions in exactly the same order as
the originals. Matching read IDs are required. R2 is not an extension file.
Use regular files and keep them unchanged for the duration of the run.
Extension modes use a private temporary directory under `TMPDIR` or the
system temporary directory. Allow space for the original representatives and,
in automatic mode, the uncompressed extensions. Only plain mode accepts
`--prior-fqcl`. Keep the FASTQ and the matching `.fqcl` together.

### Reuse existing counts

```bash
fqdup derep -i sorted.fq.gz -o first.fq.gz --cluster-format first.fqcl
fqdup derep -i first.fq.gz -o second.fq.gz --prior-fqcl first.fqcl -c counts.tsv.gz
```

Every representative must match exactly once, including rows later excluded
by length. The versioned fingerprint covers the whole header, sequence and
quality. Reordering the records preserves the association, but can change
which tied original is emitted. Regenerate older files without fingerprints
from the originals. Replay restores weights. A new genealogy describes the
current run only. The prior has no strand histogram, so a replayed group
inherits its representative's strand.

Each record must have four lines, a nonempty sequence and one quality byte
per base. After length filtering the maximum supported length is 65,535.
Use separate input and output paths. Regular outputs are staged beside
their destinations. A failed rename triggers rollback of earlier replacements.
This cannot guarantee crash recovery across filesystems.

## Algorithm

`fqdup derep` runs in up to four stages:

**Pass 0: damage estimation** (runs unless `--damage off`)
In the default `--damage report` mode, indexing and QC share one read of
the input. The first five million records form the sample, including reads
excluded by dereplication length filters. Reads shorter than 30 bases use
a sample slot but do not enter the fit. The adapter scan uses the first
million eligible reads in that sample. Both calculations use the original
read orientation.

The [terminal deamination model](Damage-Aware-Deduplication.md) supplies the
QC report and cluster metadata. Only `--damage collapse` uses the fitted
mask for indexing, so it runs the fit first. A manual `--damage-dmax`
override requires collapse mode and replaces the fitted parameters after
QC. An explicit adapter refit also keeps its separate scan.

**Pass 1: index construction**
Streams all reads and builds a hash index. With damage masking active, masked
terminal positions are replaced by neutral bytes before hashing. The canonical
hash `min(XXH3_128(seq), XXH3_128(revcomp(seq)))` ensures forward and
reverse-complement reads land in the same cluster. The representative kept per
cluster is normally the first occurrence. In collapse mode, a stronger
terminal damage signal can select a later representative of that same
masked group. A PCR absorption preserves the winning parent representative.

**Phase 3: PCR error correction**
After Pass 1, the search groups unmasked interiors by their pattern of
A/T and C/G bases. Every substitution allowed in this step preserves
that pattern. The verifier then checks for one or two differences in the
original bases. See [PCR error correction](PCR-Error-Correction.md) for the search proof.

A parent needs more original
copies than the child. These comparisons protect C↔T, G↔A, G↔T and C↔A.
A↔T and C↔G are eligible unless `--protect-transversions` is set. Both
substitutions must qualify for a two-edit candidate, and its child may
have at most two copies.

The default correction tests each candidate with a fitted score and
safeguards for high-quality differences and repeated alternate bases.
A mismatch at Phred 25 or higher blocks ordinary correction. So does
support from two or more reads for the same alternate at the same
position among a parent's candidate children. Repeated copies of an
error can therefore remain separate. Conversely, an isolated low-quality
variant may look exactly like a copying error. Use `--no-error-correct`
to keep the sequence groups from Pass 1.

Parents are considered in descending order of original copy count.
When several parents at the same count pass, `derep` compares how well
each explains the child's observed bases. At mismatch $\mathrm{i}$ let
$\mathrm{p_i = \min(0.75,10^{-Q_i/10})}$, where $\mathrm{Q_i}$ is the child's Phred score.
Relative to a perfect match the likelihood is

$$
\mathrm{L = \prod_{i \in \mathrm{mismatches}} \frac{p_i}{3(1-p_i)}.}
$$

This assumes independent calls and equally likely alternative bases.
A random call contributes a factor of one. With two mismatches at Q5
the factor is about 0.024, versus 0.0013 for one at Q24. The two-edit
parent wins in this example. If the best likelihood is tied, the child
stays separate for this substitution pass, even if a weaker parent
would pass. This comparison ranks eligible parents only. It cannot
establish that two molecules share an origin. The optional damage and
gap correction paths have separate rules.

**Pass 2: output**
Streams reads again, writing one representative per cluster. When
`--out-damaged` / `--out-undamaged` are given, each read is also scored by
the damage split model (see [Damaged/undamaged split](#damagedundamaged-split))
and routed to the appropriate output file.

---

## CLI reference

```
fqdup derep -i INPUT -o OUTPUT [options]

Required:
  -i FILE              FASTQ sorted by ID, or unchanged merged.fq with --evidence
  -o FILE              Output FASTQ

Optional:
  --evidence FILE      Support saved alongside merged.fq by merge
  --mate1 FILE         Sorted original R1, used with --mate2
  --mate2 FILE         Sorted original R2, used with --mate1
  --family-model MODE  standard, guarded, auto, capture or oriented
  --capture-evidence FILE  Local support TSV for the capture model
  --extend             Build extensions for grouping
  -e, --extended FILE  Use extensions in the same read order
  --min-length N       Drop reads shorter than N bases (default 16, 0 disables)
  --max-length N       Drop reads longer than N bp at ingestion (0 = off; must be >= --min-length)
  -c FILE              Cluster statistics (gzipped TSV)
  --cluster-format FILE   Write .fqcl genealogy (requires substitution-only error correction).
  --prior-fqcl FILE       Load existing counts for plain mode only
  --no-revcomp         Disable reverse-complement collapsing (default: enabled)
```

### Damage variant collapsing (default: `report` — fit + QC, no clustering use)

| Flag | Description | Default |
|------|-------------|---------|
| `--damage MODE` | `off` \| `report` \| `collapse` | `report` |
| `--damage-dmax FLOAT[,FLOAT]` | Manual d_max override, skips the fit for masking (`"5',3'"` or one value for both) | - |
| `--damage-dmax5 FLOAT` | d_max for 5' end | - |
| `--damage-dmax3 FLOAT` | 3′ amplitude. If given alone, the 5′ amplitude is zero | - |
| `--damage-lambda FLOAT` | Decay constant for both ends | - |
| `--damage-lambda5 FLOAT` | Decay constant for 5' end | 0.5 |
| `--damage-lambda3 FLOAT` | Decay constant for 3' end | 0.5 |
| `--damage-bg FLOAT` | Background substitution rate | 0.02 |
| `--mask-threshold FLOAT` | Mask when excess P(deam) > T | 0.05 |
| `--library-type auto\|ds\|ss` | Override library-type detection | auto |
| `--damage-clip-pass off\|report\|refit` | Adapter-clip QC handling | report |
| `--damage-scan N` | Reads of at least 30 bases in the QC sample to scan for adapters (0 = all eligible) | 1000000 |
| `--damage-deam-sample N` | Reads sampled for the deamination fit (0 = all) | 5000000 |

`--damage off` skips Pass 0 entirely. `report` (default) runs the fit and QC
for header/logging purposes only. `collapse` additionally uses the fitted
(or manually overridden) d_max/lambda to mask terminal positions in Pass 1.

Run `fqdup profile -i FILE` first to inspect d_max and which positions would
be masked before committing to `--damage collapse`. See [Damage](Damage.md).

### Damaged/undamaged split

After deduplication, `derep` can route each representative read to one of two output
files based on its per-read LLR ancient/modern score:

```bash
fqdup derep -i sorted.fq.gz -o dedup.fq.gz \
    --min-length 30 \
    --out-damaged   ancient.fq.gz \
    --out-undamaged modern.fq.gz \
    --damage collapse
```

`-o` is optional when both split outputs are given (defaults to `/dev/null`).

| Flag | Description | Default |
|------|-------------|---------|
| `--out-damaged FILE` | Write reads with LLR ≥ threshold here | - |
| `--out-undamaged FILE` | Write reads with LLR < threshold here | - |
| `--split-threshold F` | LLR decision boundary | 0.0 |
| `--split-model MODE` | `auto` \| `bulk` \| `empirical` | `auto` |

#### Split score

All three `--split-model` spellings use the same libtaph sample log-likelihood
ratio as `profile`. The historical per-length fit was unused by this classifier.
Derep no longer scans the library to build it. A read goes to the damaged file
when its score is at least the effective threshold. When both the fitted
5′ amplitude and the ancient-component amplitude exceed 0.01, the threshold
includes a prevalence adjustment.

$$
\mathrm{\text{π} = \mathrm{clamp}(d_5/d_{\mathrm{anc}},10^{-6},1-10^{-6}),
\qquad \text{τ}_{\mathrm{eff}} = \text{τ}-\log\frac{\text{π}}{1-\text{π}}.}
$$

Otherwise the threshold is `--split-threshold` without adjustment. The
adapter scan counts the first eligible reads in input order. Reads shorter
than 30 bases do not consume its budget.

### PCR error correction (default: on)

| Flag | Description | Default |
|------|-------------|---------|
| `--error-correct` | Enable Phase 3 | **default** |
| `--no-error-correct` | Disable Phase 3 | - |
| `--errcor-snp-threshold FLOAT` | SNP veto: sig/parent_count threshold | 0.20 |
| `--errcor-snp-min-count INT` | SNP veto: min absolute sig_count | 1 |
| `--errcor-snp-cutoff INT` | Low-coverage cutoff for the SNP-veto multiplier | 10 |
| `--errcor-snp-factor FLOAT` | Low-coverage SNP-veto multiplier | 1.75 |
| `--errcor-bucket-cap INT` | Pair-key bucket size cap (0 = unlimited) | 0 |
| `--protect-transversions` | Protect A↔T / C↔G (Channels H/G) from absorption | off |
| `--errcor-rescue-indels` | Recover pure gaps only (edit distance ≤2). Incompatible with genealogy output | off |
| `--pcr-cycles INT` | PCR cycles for D_eff log estimate | 0 (auto) |
| `--pcr-efficiency FLOAT` | Amplification efficiency per cycle | 1.0 |
| `--pcr-error-rate FLOAT` | Substitutions per base per doubling (log only) | 5.3e-7 |

`fqdup derep --help-advanced` lists further Phase 3 / indel-rescue tuning
knobs not covered here (`--b1-*`, `--rescue-*`, `--b3-*`, `--errcor-adj-len`,
`--errcor-empirical` / `--errcor-legacy-veto`).

**Short interiors.** Ordinary one- and two-substitution correction
requires at least 20 unmasked bases. Shorter interiors retain their
Pass 1 grouping. With so few bases, many unrelated groups share the
same short index keys.

---

## Output

### Reads

Standard FASTQ, one representative per surviving cluster, in original record order.

### Cluster statistics (`-c FILE.tsv.gz`)

Gzipped TSV, one row per cluster:

| Column | Description |
|--------|-------------|
| `hash` | 128-bit XXH3 canonical hash (32 hex chars) |
| `seq_len` | Sequence length of the representative |
| `count` | Number of reads in the cluster |

---

## Historical benchmarks

On sample `a88af16f35`, 5.58 M reads in, 91 bp mean length,
`d_max_5 ≈ 0.193`:

| Mode | Unique clusters | Wall time |
|------|----------------|-----------|
| Standard (exact hash, EC on) | 3,531,821 | ~22 s |
| `--damage collapse` only | 3,511,607 | ~31 s |
| `--damage collapse --error-correct` | 3,510,151 | ~33 s |

Across 31 ancient DNA libraries (2.97 B reads total) run in the full paired
pipeline, `fqdup derep` absorbed a further 8.6% of reads beyond what
extension grouping kept.

See [Performance](Performance.md) for full benchmarks and memory usage.
