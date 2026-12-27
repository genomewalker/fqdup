# Mate evidence writer

One 16-core allocation runs the same double-stranded and single-stranded
libraries as the [December retest](../README.md). Each library contains
10 million pairs. Each arm gets a warm-up and three timed runs in rotating
order. We report the median elapsed time and largest sampled process-tree
PSS. PSS excludes the RAM-backed scratch files. The raw timing table also
records CPU seconds, RSS and scratch usage.

- Default runs Balanced Ends `fdffacffdcebf36f` without evidence.
- Serial runs `8becc7d63974b7e5` with `--derep-evidence`.
- Parallel runs `fdffacffdcebf36f` with `--derep-evidence`.

Use the input layout, runtime dependencies and RAM-backed scratch described
in the parent directory. Set `FQDUP` to the new binary and `PARENT` to
the serial package (`8becc7d63974b7e5`). Keep their runtime directories
beside the executables. Use a fresh output directory.

```bash
bash compare.sh "$REAL" "$OUT" /dev/shm
ruby report.rb "$OUT"
```

The driver compares all four FASTQ channels across the three arms after
warm-up. It checks the serial and parallel evidence checksums for both
input encodings and checks that gzip and plain results agree. The table
reports end-to-end times. Saved seconds compare the two evidence-enabled
medians. Small differences between separate runs include node variability.

To reproduce the published table from the checked-in measurements run

```bash
sha256sum --quiet -c SHA256SUMS
ruby report.rb | diff -u RESULTS.md -
```
