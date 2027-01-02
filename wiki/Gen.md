# fqdup gen

We have 10,000 simulated fragments of 60 bases. We set the 5′ C→T
probability to 0.18. Should we expect to see an 18% change at the
first base when we [profile the library](Damage.md)?

```bash
fqdup gen -o sim.fq.gz -n 10000 --seed 17
fqdup profile -i sim.fq.gz -o simulated
```

Before opening `simulated/profile.html`, let's count the two kinds of
reads we put in the file.

```bash
gzip -dc sim.fq.gz | awk -F: 'NR % 4 == 1 {n[$3]++}
  END {print "damaged", n["damaged"]+0, "undamaged", n["undamaged"]+0}'
```

With seed 17 we counted 6,986 reads labelled `damaged` and 3,014 labelled `undamaged`.
The last field in `@SYN:0:damaged` tells us which model generated read
zero. A read in this group can finish without a single change. A read
labelled `undamaged` can still have a background substitution. If we
want to evaluate a classifier, we need to decide whether we are asking
about class membership or the presence of a substitution. The headers
let us check the first question. They contain no ancestral sequence.

## Generating a read

For each read we draw $Z$ once, with $P(Z=1)=f$ (`--f-damaged`).
We call this class ancient. For $n>0$ independently generated reads
the number $K$ with the `damaged` label and the standard deviation of
their fraction are

$$
K\sim\mathrm{Binomial}(n,f),\qquad
\mathrm{SD}(K/n)=\sqrt{\frac{f(1-f)}{n}}.
$$

With the defaults we expect 7,000 of our 10,000 reads in this class,
with a standard deviation of about 46 reads. All positions within one
read share its class.

### Start with the sequence

Write $g$ for `--gc`. We draw $L$ independent bases with

$$
P(A)=P(T)=\frac{1-g}{2},\qquad P(C)=P(G)=\frac{g}{2}.
$$

The GC count before substitutions follows $\mathrm{Binomial}(L,g)$.
At $g=0.45$ and $L=60$ we expect 27 G or C bases per read. We can
change that composition in the following steps. The channel letters
refer to the [profile JSON](Damage.md#damage-type-channels-json-only).

### Enrich the first base in purines

At index zero only, an ancient C or T is replaced with probability
$p$ (`--depur`, channel E). Given replacement, we draw A with probability
$P(A)/(P(A)+P(G))=1-g$ and G with probability $g$. Half the starting
bases are pyrimidines in expectation. Immediately after this step,

$$
P(A\ \text{or}\ G\mid Z=1,i=0)=\frac{1+p}{2},\qquad
P(C\mid Z=1,i=0)=\frac{g}{2}(1-p).
$$

A newly drawn G can still change. This models enrichment at the first
sequenced base. We have no flanking reference sequence in this experiment.

### Work inwards from both ends

Number positions $i=0,\ldots,L-1$ in the printed sequence. Their
distances from the two ends are $i$ and $L-1-i$ bases. For channel A,
write $a$ for a terminal amplitude and $\lambda$ for its decay rate
per base. The conditional probabilities on an ancient read are

$$
\begin{aligned}
c_5(i)&=a_5\exp(-\lambda_5 i),\\
g_3(i)&=a_{3,GA}\exp(-\lambda_{3,GA}(L-1-i)),\\
c_3(i)&=\mathbf{1}_{\mathrm{ss}}\,a_{3,CT}\exp(-\lambda_{3,CT}(L-1-i)).
\end{aligned}
$$

The indicator is one for `ss` and zero for `ds`, even if we supply
a positive 3′ C→T amplitude for `ds`. Both library types have the
3′ G→A draw. A curve falls to half its amplitude after
$\log(2)/\lambda$ bases, about 1.98 bases at the default rate.

### Follow one C and one G

From here, C and G mean the bases **after** purine enrichment. Let
$b_C$ and $b_G$ be the two background rates and $o$ the `--oxog`
probability. At each position we try the background change first.
We move to the next position as soon as any change succeeds.

For C, we try C→T from the 5′ end and then, on single-stranded
libraries, from the 3′ end. For G, we try G→A from the 3′ end and
finally G→T (channel D). For class $z\in\{0,1\}$ this gives

$$
\begin{aligned}
P(T\mid C,i,z)&=1-(1-b_C)(1-zc_5(i))(1-zc_3(i)),\\
P(A\mid G,i,z)&=1-(1-b_G)(1-zg_3(i)),\\
P(T\mid G,i,z)&=(1-b_G)(1-zg_3(i))\,zo.
\end{aligned}
$$

The remaining probability leaves the base unchanged. A and T have
no further draws. For example, with $b_G=0$, $g_3(i)=0.2$ and $o=0.01$,
the G→T probability for an ancient G is $0.8\times0.01=0.008$.
Only the G bases that escaped both earlier draws can change to T.

### What should we see in our sample?

Our first command uses `ds` and no purine enrichment. At the first
position the class proportion among C bases is therefore $f$. Across
the mixture, the probability of changing an initial C is

$$
P(T\mid C,i=0)=b_C+(1-b_C)fa_5
=0.001+0.999\times0.70\times0.18=0.126874.
$$

We expect about $10000\times0.45/2=2250$ initial C bases and about
285 changes among them. Even if we knew all 2,250 starting bases,
the sampling standard deviation of that fraction would be about
$\sqrt{0.126874(1-0.126874)/2250}=0.0070$. Counting terminal T bases
in the FASTQ also counts bases that were T to begin with. The profile
estimates a signal from the observed sequences. We cannot read off
the number of conversions from that plot.

If we turn on `--depur`, the ancient fraction among surviving initial
C bases becomes $f(1-p)/(1-fp)$ when $g>0$ and $fp<1$. This is one
reason to vary one process at a time. Let's keep the same composition
and background and remove the ancient component.

```bash
fqdup gen -o background.fq.gz -n 10000 --seed 17 --f-damaged 0
fqdup profile -i background.fq.gz -o background
```

Compare the first few positions and the interior in the two reports.
If we see an apparent terminal excess in the background control too,
we should check sampling variation and the estimator before using
the simulated peak to choose a cutoff. Changing the model can change
how many random draws a read consumes. The same seed across these
two runs does not pair the ancestral sequences read by read.

## CLI flags

| Flag | What we set | Default |
|---|---|---|
| `-o, --output FILE` | FASTQ destination | Required |
| `-n, --reads N` | Number of reads | 1000000 |
| `--seed N` | Seed for `mt19937_64` | 1 |
| `--read-len N` | Bases per read, at least 1 | 60 |
| `--gc FLOAT` | Initial GC fraction | 0.45 |
| `--f-damaged FLOAT` | Probability of drawing the ancient class | 0.70 |
| `--lib-type TYPE` | `ds` or `double-stranded`, `ss` or `single-stranded` | `ds` |
| `--dmg5-max FLOAT` | 5′ C→T amplitude | 0.18 |
| `--dmg5-lambda FLOAT` | 5′ C→T decay per base | 0.35 |
| `--dmg3-ga-max FLOAT` | 3′ G→A amplitude | `--dmg5-max` |
| `--dmg3-ga-lambda FLOAT` | 3′ G→A decay per base | `--dmg5-lambda` |
| `--dmg3-ct-max FLOAT` | 3′ C→T amplitude | 0 for `ds`, `--dmg5-max` for `ss` |
| `--dmg3-ct-lambda FLOAT` | 3′ C→T decay per base | `--dmg5-lambda` |
| `--oxog FLOAT` | G→T probability for remaining ancient G bases | 0 |
| `--depur FLOAT` | Replacement probability for initial ancient C or T | 0 |
| `--bg-ct FLOAT` | Background C→T in both classes | 0.001 |
| `--bg-ga FLOAT` | Background G→A in both classes | 0.001 |
| `--q-score N` | Constant Phred label from 0 to 93 | 40 |
| `-h, --help` | Print usage | |

Use unsigned decimal integers for the count and seed. Write `1000000`,
as `1e6` fails integer parsing. Supply finite numbers. Probabilities
must lie in $[0,1]$. A negative 3′ amplitude or decay selects its
automatic default. After resolving defaults, all decay rates must be
positive, including rates for inactive channels.

## Input / output

We need no input file. Choose a fresh name. A `.gz` suffix selects
gzip level 6. Other file names give plain four-line FASTQ, starting
at index zero. Each quality character has ASCII value $33+Q$.
Changing `--q-score` changes the label only. The generator draws no
sequencing errors from it.

Standard output summarizes the requested mixture and some damage
parameters. Save the command and build with the results so we can
repeat the draw. There are no paired overlaps, shared PCR ancestors
or capture enrichment here. To evaluate those effects we need a
different control.

[Inspect a damage profile](Damage.md) · [Command reference](Usage.md)
