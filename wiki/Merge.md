# fqdup merge

[Merge algorithm](Merge-algorithm.md) · [Mate consensus](Consensus.md) · [Benchmarks](Merge-benchmarks.md)

Run once per paired-end library. Keep lanes from the same preparation together and the mates in the same order.

## Run one library

Check the installed merger and record its version. fqdup 3.0.0 ships
[Balanced Ends](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/README.md#L5-L6) `0dcc24c3782147a0`.

```bash
fqdup merge --check
fqdup merge --version

fqdup merge -1 library_R1.fastq.gz -2 library_R2.fastq.gz -o new_library \
  --derep-evidence --debug
```

Keep `--derep-evidence` for [guarded deduplication](Derep.md#protecting-rare-changes-with-the-original-reads).
Omit it to skip the extra pass over the reads. Keep `--debug` for
[pair counts](#read-the-output) and timings. Check the R2 adapter
message on standard error.

### Input and options

Supply two nonempty four-line FASTQ files, plain or gzip, with uppercase
`ACGTN`, one Phred+33 character per base and Unix newlines through the
last record. The first token after `@` ends at a space or tab. Names
must match after removing optional `/1` on R1 and `/2` on R2. Filter
mates together, especially when names repeat.

| Option | Use |
|---|---|
| `-1, --read1 FILE` | Required first mates |
| `-2, --read2 FILE` | Required second mates in matching order |
| `-o, --output DIR` | Required new directory. `--output-dir` is an alias |
| `--adapter2 DNA` | Supply the R2 adapter as read, at least 12 A/C/G/T bases. Default is automatic selection |
| `--preserve-alleles` | Retain calls supported by both mates in the final copy vote |
| `--copy-consensus` | Apply all qualifying proposals in that vote |
| `--derep-evidence` | Save original mate support in `evidence.bin` |
| `--debug` | Save one decision per pair and print stage timings |
| `--scratch-dir DIR` | Existing writable temporary directory. Default is beside the output |
| `--check` | Check the installed merger and processor support |
| `-V, --version` | Show the merger version |
| `-h, --help`, `--help-advanced` | Print usage or include the adapter and trimming assumptions |

Use named paths and an existing writable output parent. Run `--check`
and `--version` separately. Choose at most one override for the
[default copy vote](#recover-disputed-calls).

## Choose adapters

The merger assumes [standard R1](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/native/native.cpp#L213) `AGATCGGAAGAGCACACGTCTGAACTCCAG`.
The two R2 forms share a sequence shifted by five bases.

| R2 form | Sequence in R2 orientation |
|---|---|
| Standard | `AGATCGGAAGAGCGTCGTGTAGGGAAAGAG` |
| Shortened | `GGAAGAGCGTCGTGTAGGGAAAGAGTGTA` |

The [launcher](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/launch#L175-L188) runs `libexec/detect.pl` in the
[runtime archive](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/vendor/fqdup-balanced-named.tar.gz) (lines 23–54).
For the first $\min(N,2048)$ of $N$ pairs, it looks for exactly one
`AGATCGGAAGAG` in R1 at zero-based offsets $j\ge11$. With at least
$j+12$ bases in R2, form $a$ scores a hit if $R_2[j:j+12]=a[0:12]$.
For example, an R1 start at base 36 tests R2 bases 36–47 as read.

| Sample result | What happens |
|---|---|
| Only standard hits | Use standard R2 |
| Only shortened hits | Use shortened R2 |
| Both counts zero | Report the lack of matches and fall back to standard R2 |
| Both counts positive | Stop, even if one form has many more hits |

Little read-through can leave both counts at zero. For mixed hits,
check the preparation records and split mixed libraries. A known
`--adapter2` bypasses selection but keeps input checks and standard R1.

```bash
fqdup merge --read1 library_R1.fastq.gz --read2 library_R2.fastq.gz \
  --adapter2 GGAAGAGCGTCGTGTAGGGAAAGAGTGTA --output short_r2
```

## What happens to a pair?

[Merge](Merge-algorithm.md) tests overlaps before quality trimming. Each accepted pair yields one [consensus](Consensus.md) in R1 orientation. For separate mates, the [trimming model](Merge-algorithm.md#trim-mates-that-remain-separate) selects the retained interval in each read. For adapter stubs in an existing merged FASTQ, see [trim](Trim.md#residual-stubs-in-merged-reads).

## Recover disputed calls


If both mates support A and two unlabelled pairs support G, the final vote keeps A. Look for proposals that conflict with both mates in `alleles.tsv`.

```bash
sed -n '1,6p' new_library/alleles.tsv
awk -F '\t' 'NR > 1 {n[$NF]++}
  END {print "applied", n["applied"]+0, "retained", n["retained"]+0}' \
  new_library/alleles.tsv
```

### When can the other copies change A?

For unlabelled pairs the final vote protects transitions, including A→G, C→T and G→A. A transversion such as A→C may pass if all donors agree and meet the [copy and diversity tests](Merge-algorithm.md#when-both-mates-support-the-original-base). Use `--preserve-alleles` to keep private calls supported by both mates.

With calibrated molecule labels, give both mates the same field after the read name, for example `FQL:Z:mol42:35`. The [label test](Merge-algorithm.md#with-molecule-labels) uses the probability of assigning a pair to the wrong molecule. A shared barcode alone doesn't supply that probability.

### Read the allele table


[alleles.tsv](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/guard.cpp#L780-L799) always has a header. Rows cover only final
proposals opposed by both raw mates. Earlier calls and mate disagreements
fall outside the table.

| Column | How to read it |
|---|---|
| `sequence_offset` | Zero-based byte offset of the first sequence character in uncompressed `merged.fq`. Distinguishes repeated names |
| `read_id` | First header token without `@` |
| `length`, `position` | Fragment length in bases and one-based site in merged orientation |
| `observed`, `observed_q` | Base and merged Phred score before this edit |
| `proposed`, `proposed_q` | Replacement and the smaller of the original score and Q20 |
| `r1_q`, `r2_q` | Raw Phred scores with R2 indexed from the opposite end |
| `donors` | Other eligible pairs in the vote, possibly from the same molecule |
| `action` | `applied` writes the replacement, `retained` keeps the observed call |

Use `--preserve-alleles` to retain every disputed call or
`--copy-consensus` to apply every recorded proposal, even with conflicting
labels. To compare both policies, keep `merged.fq` and `alleles.tsv`
together. From the repository root, run the [restore script](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/scripts/restore-alleles.pl#L31-L55).

```bash
perl scripts/restore-alleles.pl --input-dir new_library --output retained.fq
perl scripts/restore-alleles.pl --input-dir new_library --output voted.fq --copy-consensus
```

This changes only recorded bases and qualities. For matching evidence,
rerun `merge` with the chosen policy and `--derep-evidence`.

## Read the output

Any of the four uncompressed FASTQ files can be empty.

| File | Unit |
|---|---|
| `merged.fq` | One fragment per merged pair |
| `r1.fq` and `r2.fq` | One record in each file per surviving unmerged pair, in matching order |
| `orphan.fq` | One surviving mate, suitable for single-end processing |
| `alleles.tsv` | One row per [disputed site](#recover-disputed-calls) in the final vote |
| `evidence.bin` | Original support for merged bases with `--derep-evidence` |
| `outcomes.jsonl` | Both headers and final outcome per input pair in input order with `--debug` |

With `--debug`, count one [outcome](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/trim/trim.cpp#L508-L544) per input pair.
Count surviving pairs once and check that both mate files agree.

```bash
(
  set -eu
  cd new_library
  records() {
    awk 'END {
      if (NR % 4) exit 1
      print NR / 4
    }' "$1"
  }
  pairs=$(wc -l < outcomes.jsonl)
  merged=$(records merged.fq)
  paired=$(records r1.fq)
  test "$paired" -eq "$(records r2.fq)"
  single=$(records orphan.fq)
  absent=$((pairs - merged - paired - single))
  test "$absent" -ge 0
  printf 'input=%d merged=%d paired=%d singleton=%d no_output=%d\n' \
    "$pairs" "$merged" "$paired" "$single" "$absent"
)
```

These shell counts give the following checks for $N$ input pairs,
$M$ merges, $P$ surviving pairs and $S$ singletons.

$$
N_{\mathrm{lost}}=N-M-P-S,\qquad f_{\mathrm{merged}}=\frac{M}{N}.
$$

Include lost pairs in the denominator. Check retained terminal bases
and the [damage profile](Shotgun-and-capture.md#check-the-profile)
alongside the merged fraction.

## Continue with merged fragments

Use the matching evidence before sorting, filtering or trimming.

```bash
fqdup derep -i new_library/merged.fq -o dedup.fq.gz --evidence new_library/evidence.bin
```

With only the merged FASTQ, use the [ID sort](Sort.md) first.

```bash
fqdup sort -i new_library/merged.fq -o sorted.fq.gz --max-memory 1G
fqdup derep -i sorted.fq.gz -o dedup.fq.gz
```

### What the evidence file contains

The [writer](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/evidence.cpp#L130-L166) matches final fragments to the original
mates, reusing decompressed inputs. Ambiguous repeated R1 headers stop
the run. For $L\lt n_1+n_2$, [site](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_evidence.hpp#L56-L74) $0\le j\lt L$
uses R1 index $j$ and complemented R2 index $L-1-j$ where present.
For raw Phred scores 0–93, the [error table](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/phred.hpp#L7-L12)
and [support scores](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_evidence.hpp#L26-L51) assume symmetric errors.

$$
e(Q)=\min(0.75,10^{-Q/10}),\qquad R(Q)=\frac{3(1-e(Q))}{e(Q)}.
$$

$R$ compares the call with one specified alternative. Each byte stores
whole bits of support.

* If both mates match the merged call and both errors are below
  0.75, store $\lfloor\log_2(R(Q_1)R(Q_2))\rfloor$.
* If only one mate covers the site and it matches, store
  $128+\lfloor\log_2 R(Q)\rfloor$. The 128 flags single coverage.
* Otherwise store zero. This includes a disagreement in the overlap
  and a corrected call absent from both mates.

**Example.** Two agreeing Q20 calls give $\lfloor\log_2(297^2)\rfloor=16$.
One matching Q20 call outside the overlap gives $128+8=136$. Read the
flag first. Agreement supports the sequenced base, which may carry damage.

For fragment lengths $L_i$, the [file format](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/derep_detail/mate_evidence.hpp#L76-L94)
takes $16+\sum_i L_i$ bytes. The [writer](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/balanced/evidence.cpp#L209-L246) adds an
eight-byte `FQME0001` header and an eight-byte checksum covering merged
headers, sequences, qualities, support and record order.

## Plan scratch space

Set `TMPDIR` to an existing writable local directory.

```bash
fqdup merge -1 library_R1.fastq.gz -2 library_R2.fastq.gz \
  -o local_work_result --scratch-dir "${TMPDIR:?Set TMPDIR to local scratch}"
```

Allow scratch space for decompressed inputs, intermediates and results.
The output parent also needs room for the complete result. Include
tmpfs files in the job memory budget even when process RSS is low.

## If a run fails

| Symptom | What to check |
|---|---|
| Runtime check or helper launch fails | Keep the installed `bin/` together. Check [installation](Installation.md), Linux x86-64, AVX2 and POPCNT. Run `fqdup merge --check` |
| Output already exists | Choose a new directory under a writable parent |
| Mate names or counts differ | Check lane order, mate suffixes and paired filtering against the original inputs |
| Repeated R1 header prevents evidence assignment | Disambiguate names consistently on both mates before rerunning |
| Invalid or truncated record | Check gzip integrity, final newline, alphabet and quality length |
| Scratch or publication fails | Check free space and write permissions on both filesystems. Check exit status before using results |
