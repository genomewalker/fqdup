# fqdup merge

We have `library_R1.fastq.gz` and `library_R2.fastq.gz` from one
library. We want to count the fragments we can reconstruct. Later,
when we find a C→T difference near the end of one fragment, we will
also want to know whether both mates supported it. What do we need
to save now?

## Run one library

Let's check the installed merger and record the version with our
results. These examples use Balanced Ends `0dcc24c3782147a0`.

```bash
fqdup merge --check
fqdup merge --version
```

Keep the lanes of one library together and the mates in corresponding
order. Other copies of a fragment can help us resolve a base. The
library also influences the trim boundaries of unmerged mates.
Splitting a library into independent runs or pooling different
libraries can change the sequences we get back.

```bash
fqdup merge -1 library_R1.fastq.gz -2 library_R2.fastq.gz -o new_library \
  --derep-evidence --debug
```

We asked for a record of every pair, including those we lose, and
for the original mate support needed by [guarded deduplication](Derep.md#protecting-rare-changes-with-the-original-reads).
Save the R2 adapter message on standard error. We will use it below.

For routine processing we can omit `--debug` and keep the evidence.

```bash
fqdup merge -1 library_R1.fastq.gz -2 library_R2.fastq.gz -o new_library \
  --derep-evidence
```

Choose **one** of these commands. The destination must be new and
its parent must exist and be writable. If we only need the FASTQ
files and the allele table, we can omit `--derep-evidence` too and
save the extra pass over the reads.

### Input and options

Use two nonempty four-line FASTQ files, plain or gzip. We need
uppercase `ACGTN`, one Phred+33 character per base and Unix line
endings, including the final newline. Compare the first token after
`@` up to a space or tab. The names must agree after removing an
optional trailing `/1` on R1 and `/2` on R2. Keep the two files
synchronized when filtering. Sorting them independently cannot
resolve repeated names.

| Option | What we supply or request |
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

Use named paths. Run the check and version options separately. By
default we get neither optional file and the merger uses the
[copy rules below](#recover-disputed-calls). Choose at most one
copy override.

## Choose adapters

The detector assumes the standard R1 sequence
`AGATCGGAAGAGCACACGTCTGAACTCCAG`. The two R2 sequences share a long
stretch of sequence shifted by five bases. We can distinguish them
if we know **where the insert ends**.

| R2 form | Sequence in R2 orientation |
|---|---|
| Standard | `AGATCGGAAGAGCGTCGTGTAGGGAAAGAG` |
| Shortened | `GGAAGAGCGTCGTGTAGGGAAAGAGTGTA` |

We examine the first $\min(N,2048)$ pairs of a library of $N$ pairs.
For each R1, look for `AGATCGGAAGAG` at zero-based offsets $j\ge11$
(starting at base 12). Require exactly one occurrence in that region
and at least $j+12$ bases in R2. Count a hit for R2 form $a$ if
$R_2[j:j+12]=a[0:12]$ at that same offset. These are exact matches
on the sequences as read.

For example, if the R1 word starts at base 36, inspect bases 36–47
of R2. A hit five bases away does not count. Let $S$ and $H$ count
the standard and shortened hits across sampled pairs.

| Sample result | What happens |
|---|---|
| Only standard hits | Use standard R2 |
| Only shortened hits | Use shortened R2 |
| Both counts zero | Report the lack of matches and fall back to standard R2 |
| Both counts positive | Stop, even if one form has many more hits |

A library with little read-through may have $S=H=0$. We learned
very little about its adapters from this sample. If both starts occur,
check the preparation records for mixed libraries. When we know
the R2 sequence we can supply it directly.

```bash
fqdup merge --read1 library_R1.fastq.gz --read2 library_R2.fastq.gz \
  --adapter2 GGAAGAGCGTCGTGTAGGGAAAGAGTGTA --output short_r2
```

This bypasses R2 selection. The input checks and the R1 assumption
still apply. Use the preparation record to establish library type
and UDG treatment before interpreting terminal damage.

## What happens to a pair?

Suppose both mates have 75 bases. In an ungapped placement with
insert length $L$, the number of fragment bases covered by both
mates of lengths $n_1,n_2$ is

$$
w=\max(0,\min(n_1,L)+\min(n_2,L)-L).
$$

For $L=110$ we have 40 bases of overlap. For $L=60$ we cover all
60 bases twice and can read 15 bases past each end. We need to
look for adapter sequence in those tails. For $L=145$ we have just
five shared bases. A short exact match can occur at several offsets.

1. **Place the mates.** We compare R1 with reverse-complemented R2
   before quality trimming. The overlap length alone cannot choose
   a placement. [Merge-algorithm](Merge-algorithm.md) derives the
   tests for competing placements, short overlaps and read-through.
2. **Call a fragment.** An accepted pair yields one sequence in R1
   orientation. Copies can inform uncertain calls. Each merged pair
   still contributes a record. See [Consensus](Consensus.md) and
   the [base-calling derivation](Merge-algorithm.md#call-bases-in-a-merged-fragment).
3. **Trim the remaining mates.** The initial Mott interval maximizes
   the sum of $0.01-10^{-Q_i/10}$ over a contiguous span of Phred
   scores $Q_i$. A Q20 base contributes zero. The paired model can
   move the 3′ end in either direction. Follow the [endpoint calculation](Merge-algorithm.md#trim-mates-that-remain-separate)
   to see why two mates, one mate or neither can survive.

For a separate file of merged reads with residual adapter stubs,
see [trim](Trim.md#residual-stubs-in-merged-reads).

## Recover disputed calls

Let's follow a site at which both mates support A in fragment
orientation. Two other pairs support G. Did we sequence a private
allele, or did one descendant acquire a copying error? The same
four donor reads can fit either explanation.

In ordinary unlabelled FASTQ, A→G is a transition. The default keeps
the A in this final vote and records a qualifying proposal for G in
`alleles.tsv`. The same protection covers C→T and G→A. We can look
at the first few proposals and count how often each action occurs.

```bash
sed -n '1,6p' new_library/alleles.tsv
awk -F '\t' 'NR > 1 {n[$NF]++}
  END {print "applied", n["applied"]+0, "retained", n["retained"]+0}' \
  new_library/alleles.tsv
```

A missing row tells us only that this site has no recorded dispute
in the final vote. Earlier consensus calls and equal-quality mate
disagreements fall outside the table.

### When can the other copies change A?

For each contributing pair $i$, take the two mate likelihoods for
the observed base and multiply them. Do the same for the proposed
base. Divide both products by the larger product to get $x_i$ and
$y_i$, respectively. With $q=0.01/3$, the copy score requires

$$
\begin{aligned}
K&=\prod_i((1-q)x_i+qy_i),\\
D&=\prod_i((1-q)y_i+qx_i),\\
D&\ge99(K+q^2).
\end{aligned}
$$

The 0.01 comes from the Q20 editing policy. One pair can favour
a proposal by a factor of at most $(1-q)/q=299$. Two completely
opposing pairs give $D\le q^2$ and block it. The guard abstains
above 128 eligible donors. Passing the score establishes sequence
support under this model. Related copies can share an error.

If the other pairs support **C** instead, A→C is a transversion.
For unlabelled pairs the default can apply it. The donor evidence
must be complete, each donor must favour C and even the weakest
two must suffice. Donor measurements must differ outside the site
at two or more cycles. Differences in qualities alone can count.
There are also strict limits by insert length and donor count.
A singleton gives us no opportunity to compare it with two other
copies. The [worked calculation](Merge-algorithm.md#when-both-mates-support-the-original-base)
shows how the available records limit the edits. Even an accepted
transversion can erase a private allele.

With calibrated assignments we can attach a field such as
`FQL:Z:mol42:35` after the name, separated by a space or tab.
Use one identical field on both mates. The molecule ID must refer
to one original molecule within this library. Use 1–64 ASCII letters,
digits, underscores or hyphens. The last field is an integer from
0 to 60 giving the assignment quality for that pair.

The labelled route requires the same molecule ID throughout and
assignment qualities $Q_i$ for the target and donors satisfying

$$
\sum_i 10^{-Q_i/10}<0.01.
$$

Three Q35 assignments sum to about 0.00095. One Q20 assignment
alone reaches 0.01 and fails. A labelled A→G proposal can pass
with a sufficiently strong copy score and trusted membership.
The bound assumes the assignments remain calibrated after donor
selection. A raw barcode, read name or shared endpoints cannot
supply this calibration. Labels can also resolve equal-quality
mate disagreements on longer overlaps.

### Read the allele table

There is a header even if no sites qualify. Each data row describes
a proposed edit opposed by both raw mates.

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

If singleton calls matter, use `--preserve-alleles` to keep both-mate
calls in this vote even when labels agree. With `--copy-consensus`
a passing proposal can change A to G even with missing or conflicting
labels. To compare the two choices after a run, keep the original
`merged.fq` and matching `alleles.tsv` together. From the repository
root, with `new_library` there, write two new files.

```bash
perl scripts/restore-alleles.pl --input-dir new_library --output retained.fq
perl scripts/restore-alleles.pl --input-dir new_library --output voted.fq --copy-consensus
```

The script replaces only recorded bases and qualities. It cannot
undo trimming or earlier calls. For evidence matching a different
policy, rerun `merge` with that policy and `--derep-evidence`.

## Read the output

After a successful run look in `new_library/`. All four FASTQ files
are uncompressed and any can be empty.

| File | Unit |
|---|---|
| `merged.fq` | One fragment per merged pair |
| `r1.fq` and `r2.fq` | One record in each file per surviving unmerged pair, in matching order |
| `orphan.fq` | One surviving mate, suitable for single-end processing |
| `alleles.tsv` | One row per [disputed site](#recover-disputed-calls) in the final vote |
| `evidence.bin` | Original support for merged bases with `--derep-evidence` |
| `outcomes.jsonl` | Both headers and final outcome per input pair in input order with `--debug` |

Let's answer our first question using the run with `--debug`. This
option leaves the FASTQ contents unchanged. Count one file of paired
survivors and check the other. Counting both would count each pair
twice.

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

Compare `input` with the original number of pairs $N$. With $M$
merged fragments, $P$ surviving pairs and $S$ singletons, we have

$$
N_{\mathrm{lost}}=N-M-P-S,\qquad f_{\mathrm{merged}}=\frac{M}{N}.
$$

We include pairs lost altogether in the denominator. The same
merged fraction can hide different terminal cuts. Check fragment
lengths, retained terminal bases and the [damage profile](Shotgun-and-capture.md#check-the-profile)
before changing the processing of a library.

## Continue with merged fragments

For our C→T question we kept the evidence. Use the original order
before any filtering, trimming or sorting.

```bash
fqdup derep -i new_library/merged.fq -o dedup.fq.gz --evidence new_library/evidence.bin
```

If we have only the merged FASTQ, use the [ID sort](Sort.md) first.

```bash
fqdup sort -i new_library/merged.fq -o sorted.fq.gz --max-memory 1G
fqdup derep -i sorted.fq.gz -o dedup.fq.gz
```

### What the evidence file contains

Before publishing the directory, the evidence writer walks the
finished consensus and the original mates together. It reuses the
decompressed inputs for gzip files. If repeated R1 headers make
the assignment ambiguous, the writer stops.

For a merged fragment of length $L<n_1+n_2$, a site $j$ in
$0,\ldots,L-1$ corresponds to R1 index $j$ and R2 index $L-1-j$
when those indices exist. We complement the R2 call. With raw
Phred scores $Q$ from 0 to 93 define

$$
e(Q)=\min(0.75,10^{-Q/10}),\qquad R(Q)=\frac{3(1-e(Q))}{e(Q)}.
$$

Here $R$ compares the called base to one specified alternative under
symmetric errors. The evidence byte uses whole bits of support.

* If both mates match the merged call and both errors are below
  0.75, store $\lfloor\log_2(R(Q_1)R(Q_2))\rfloor$.
* If only one mate covers the site and it matches, store
  $128+\lfloor\log_2 R(Q)\rfloor$. The 128 flags single coverage.
* Otherwise store zero. This includes a disagreement in the overlap
  and a corrected call absent from both mates.

Two agreeing Q20 calls give $\lfloor\log_2(297^2)\rfloor=16$.
One Q20 call outside the overlap gives $128+8=136$. We must read
the flag before comparing scores. Agreement can support a terminal
T in the sequenced fragment even when the original undamaged base
was C.

For merged lengths $L_i$, the file occupies $16+\sum_i L_i$ bytes.
The eight-byte `FQME0001` header and eight-byte checksum frame the
support bytes. The checksum covers headers, sequences, qualities,
support and record order. Keep the files together.

## Plan scratch space

We can place temporary files on a local disk while keeping the result
on network storage. Set `TMPDIR` to an existing writable directory.

```bash
fqdup merge -1 library_R1.fastq.gz -2 library_R2.fastq.gz \
  -o local_work_result --scratch-dir "${TMPDIR:?Set TMPDIR to local scratch}"
```

Allow space for decompressed inputs, intermediate files and results
in scratch. The destination parent needs room for the complete
result during publication. With RAM-backed scratch (tmpfs), include
the files in the job memory budget. Peak process RSS misses that cost.

## If a run fails

| Symptom | What to check |
|---|---|
| Runtime check or helper launch fails | Keep the installed `bin/` together. Check [installation](Installation.md), Linux x86-64, AVX2 and POPCNT. Run `fqdup merge --check` |
| Output already exists | Choose a new directory under a writable parent |
| Mate names or counts differ | Check lane order, mate suffixes and paired filtering against the original inputs |
| Repeated R1 header prevents evidence assignment | Disambiguate names consistently on both mates before rerunning |
| Invalid or truncated record | Check gzip integrity, final newline, alphabet and quality length |
| Scratch or publication fails | Check free space and write permissions on both filesystems. Check exit status before using results |

For a different build check `fqdup merge --help` on that installation.

[Merge derivations](Merge-algorithm.md) · [Consensus](Consensus.md) · [Compare programs](Merge-benchmarks.md)
