# fqdup gen

Simulate 10,000 independent 60-base reads and [profile](Damage.md) the
result. The default 5′ C→T amplitude is 18%. Across both read classes,
about 12.7% of initial C bases should change to T.

```bash
fqdup gen -o sim.fq.gz -n 10000 --seed 17
fqdup profile -i sim.fq.gz -o simulated
```

Count the [class labels](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/gen.cpp#L273-L280) in the FASTQ headers.

```bash
gzip -dc sim.fq.gz | awk -F: 'NR % 4 == 1 {n[$3]++}
  END {print "damaged", n["damaged"]+0, "undamaged", n["undamaged"]+0}'
```

The seed 17 example gave 6,986 `damaged` and 3,014 `undamaged` reads.
`@SYN:0:damaged` identifies the model for read zero. A `damaged` read
can escape all changes. Either class can have background substitutions.
The FASTQ omits the ancestral sequence.

## Generating a read

The [class draw](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/gen.cpp#L228-L235) sets $Z=1$ (ancient) with probability
$f$ (`--f-damaged`) once per read. For $n\gt0$ independent reads,
the resulting count $K$ and sampling variation follow

$$
K\sim\mathrm{Binomial}(n,f),\qquad
\mathrm{SD}(K/n)=\sqrt{\frac{f(1-f)}{n}}.
$$

At the default $f=0.70$, the expected count in 10,000 reads is 7,000
with a standard deviation of about 46 reads.

### Start with the sequence

With $g$ set by `--gc`, the [base probabilities](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/gen.cpp#L193-L198) for
$L$ [independent draws](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/gen.cpp#L238-L244) are

$$
P(A)=P(T)=\frac{1-g}{2},\qquad P(C)=P(G)=\frac{g}{2}.
$$

The initial GC count therefore follows $\mathrm{Binomial}(L,g)$,
with mean 27 at $g=0.45$ and $L=60$. Channel letters below follow
the [profile JSON](Damage.md#damage-type-channels-json-only).

### Enrich the first base in purines

At position zero, [channel E](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/gen.cpp#L247-L250) replaces an ancient C or T
with probability $p$ (`--depur`). The [replacement](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/gen.cpp#L193-L201) is A
with probability $P(A)/(P(A)+P(G))=1-g$ and G with probability $g$.
Since half the initial bases are pyrimidines in expectation, this gives

$$
P(A\ \text{or}\ G\mid Z=1,i=0)=\frac{1+p}{2},\qquad
P(C\mid Z=1,i=0)=\frac{g}{2}(1-p).
$$

A replacement G remains eligible for subsequent substitutions.

### Work inwards from both ends

For ancient reads, [channel A](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/gen.cpp#L253-L266) uses position
$i=0,\ldots,L-1$, terminal amplitude $a$ and decay rate $\lambda$ per
base. The three conditional probabilities are

$$
\begin{aligned}
c_5(i)&=a_5\exp(-\lambda_5 i),\\
g_3(i)&=a_{3,GA}\exp(-\lambda_{3,GA}(L-1-i)),\\
c_3(i)&=\mathbf{1}_{\mathrm{ss}}\thinspace a_{3,CT}\exp(-\lambda_{3,CT}(L-1-i)).
\end{aligned}
$$

Only `ss` enables 3′ C→T, regardless of amplitude. Both library types
allow 3′ G→A. The derived half-distance is $\log(2)/\lambda$ bases,
about 1.98 at the default rate.

### Follow one C and one G

After enrichment, [substitution trials](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/gen.cpp#L257-L269) stop at the first
success. Background rates $b_C,b_G$ apply first. An ancient C then
gets the 5′ and eligible 3′ trials. An ancient G gets the 3′ trial
before G→T (channel D, $o$ set by `--oxog`). Multiplying the probabilities
of surviving earlier trials gives, for class $z\in\lbrace0,1\rbrace$,

$$
\begin{aligned}
P(T\mid C,i,z)&=1-(1-b_C)(1-zc_5(i))(1-zc_3(i)),\\
P(A\mid G,i,z)&=1-(1-b_G)(1-zg_3(i)),\\
P(T\mid G,i,z)&=(1-b_G)(1-zg_3(i))\thinspace zo.
\end{aligned}
$$

For example, with $b_G=0$, $g_3(i)=0.2$ and $o=0.01$, an ancient G
changes to T with probability $0.8\times0.01=0.008$.

<a name="what-should-we-see-in-our-sample"></a>
### Expected changes in the example

With the [defaults](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/gen.cpp#L62-L78) (`ds`, no enrichment), the ancient
fraction among initial C bases is $f$. Averaging over both classes gives

$$
P(T\mid C,i=0)=b_C+(1-b_C)fa_5
=0.001+0.999\times0.70\times0.18=0.126874.
$$

Expect $10000\times0.45/2=2250$ initial C bases and about 285 changes.
Given 2,250 such bases, the fraction's sampling standard deviation is
$\sqrt{0.126874(1-0.126874)/2250}=0.0070$. Terminal T counts include
ancestral T bases, so the profile cannot directly count conversions.

With enrichment, the ancient fraction among remaining initial C bases
becomes $f(1-p)/(1-fp)$ for $g\gt0$ and $fp\lt1$.

For a background control, remove the ancient component.

```bash
fqdup gen -o background.fq.gz -n 10000 --seed 17 --f-damaged 0
fqdup profile -i background.fq.gz -o background
```

Compare the ends and interior in both reports. A terminal excess in the
control warrants checking sampling variation and the estimator. Changing
the model changes how many random draws a read can use, so a shared seed
doesn't guarantee matching ancestral sequences.

## CLI flags

| Flag | Meaning | Default |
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


Use unsigned decimal integers for count and seed (`1000000`, not `1e6`)
and finite numbers for all rates. [Validation and defaults](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/gen.cpp#L155-L190)
require probabilities in $[0,1]$. Negative 3′ amplitudes or decay rates
select automatic defaults. All resolved decay rates must be positive,
even for inactive channels.

## Input / output

No input file is required. Choose a fresh name. The [writer](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/src/gen.cpp#L203-L216)
uses gzip level 6 for [gzip paths](https://github.com/genomewalker/fqdup/blob/41d0f7899c8eca39d11ca1d3059a0b7240ae6b9b/include/fqdup/fastq_writer.hpp#L44-L54) such as `sim.fq.gz` and
plain FASTQ otherwise. Each quality character has ASCII value $33+Q$.
`--q-score` sets only the label. The model generates no quality-based
sequencing errors, paired overlaps or shared PCR ancestors.

Standard output summarizes selected parameters. Save the command and
build to repeat the example.

[Inspect a damage profile](Damage.md) · [Command reference](Usage.md)
