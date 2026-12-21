# fqdup joint split with optional recovery

The opt-in joint split separates reads by terminal mismatch evidence. Use a merged, deduplicated FASTQ library in its original orientation with Phred+33 qualities. Supply the actual preparation, ds for 5′ C→T and 3′ G→A or ss for C→T at both ends. Reversed SS is unsupported. Do not mix preparations.

    fqdup profile --joint-split --library-type ds -i reads.fq.gz -o preview
    fqdup split   --joint-split --library-type ds -i reads.fq.gz -o separated
    cmp preview/report.json separated/report.json

Use new directories for each command. FASTQ can be plain or gzip. The profile preview and split share the assignment logic. Each query record goes to one stream in input order within that stream. These are the standard outputs without supplemental reads.

| File | Meaning |
|---|---|
| selected.fq.gz | At least one terminal mismatch has direct support from another record and passes the fitted evidence rule for that end. |
| remainder.fq.gz | Both ends passed library checks. No target product was present in the tested window or every product there matched its witnesses. Other damage may be present. |
| unresolved.fq.gz | All other records, including unscored reads, uncertain matches and every nonselected read when only one end passed. |
| report.json | Counts, active ends ordered 5′ then 3′, fitted peaks, mismatches and trials at terminal and internal positions, background rates by overlap length and number of windows excluded for repetitive seeds. Site counts can exceed selected read counts. |

A selected read can reflect variation, repeated sequence, technical errors or genuine conversion. The output cannot identify molecular age. A failed gate does not establish absence of damage. Keep the unresolved stream. The default split without the option retains the prior scoring path.

## Additional reads from the same library

This is optional. When other merged reads from the same specimen, extract, treatment and preparation are available, supply them as a separate FASTQ. Do not mix specimens, treatments or sequencing controls. The program cannot verify these design properties. This is most useful when splitting a subset of a larger library. Keep the primary FASTQ dereplicated.

    fqdup profile --joint-split --library-type ds -i query.fq.gz --witness-fastq other.fq.gz -o preview
    fqdup split   --joint-split --library-type ds -i query.fq.gz --witness-fastq other.fq.gz -o separated
    cmp preview/report.json separated/report.json

The additional file contributes evidence only. It never trains the terminal model or supplies output records. The query model is fitted once. The normal three-way split runs first. With this option the tool writes a fourth stream, **recovered.fq.gz**, from the initially unresolved reads. The other unresolved records stay in unresolved.fq.gz. The selected and remainder memberships remain unchanged. No read is duplicated between streams. The top-level recovered count and witness_fastq appear only with this option.

The same overlap and terminal checks run again with the larger pool. Repetitive seeds and background estimates are recomputed. Recovery requires either two qualifying terminal sites in one record or a qualifying mismatch at the outermost base with at least two supporting records at different inward offsets. Two qualifying sites may share a supporting record. The test does not require both ends to be active. More opportunities to match can increase false calls. Keep the recovery file separate in downstream analysis.

The joint_split report describes the original assignments. witness_fastq reports the additional input count, length exclusions, exact or reverse-complement duplicates removed, unique records considered, active ends and windows excluded for repetitive seeds. The two_sites and replicated_first_base_only counts sum to recovered. The overlapping no_query_precursor_hit diagnostic counts recovered reads that lacked even one compatible precursor mismatch at a terminal product in the original query pool. It is not a test of genomic uniqueness.

The file must be a distinct regular FASTQ, plain or gzip, with A/C/G/T/N and Phred+33. Reads outside 30–1,000 bases are skipped. Full sequence identity is compared in both orientations against the query and earlier additional records. The first occurrence supplies the qualities. An empty usable set is an error. The extra pool is limited to two million distinct reads and 200 million bases. Keys for deduplication are stored in memory. An invalid input or exceeded limit fails the command rather than silently truncating the pool. Without extra reads the original command and three outputs remain available.

## How a selection is made

1. Fit libtaph 151c056 in five folds for the known preparation. All exposure fits in that direction must settle. Reads must pass the model's length and terminal quality rules. The whole library is kept in memory up to one million records and 100 million bases. Peak memory can reach several GB. Arbitrarily dividing a library changes the available overlaps.
2. Place a 16-base Q20 exact seed immediately inside the five tested positions. Do this for both ends and for internal controls at zero-based offsets 9–13. Each match must come from another scored record, in either orientation, with the witness base at least five positions inward. Keys with more than 64 queries or witness occurrences are excluded. This includes earlier matches to the same key. Dereplication remains the caller's responsibility.
3. Check the shared interior. At most one disagreement is allowed and it requires at least 31 exact bases in the seed and extension combined. In the five-base window, additional differences must follow the expected substitution direction. At least 19 positions including the tested position must be usable across window and interior. A qualifying site requires Q30 on both records and unanimous precursor support among compatible witnesses. The anchor excludes every tested base. The separate window compatibility check is directional.
4. An end passes when the terminal mismatch rate exceeds the corresponding internal rate by at least four pooled standard errors, and fitted intensity at position five is at most half the positive peak. The existing composition block still applies. These are working rules, not calibrated tests. Each end can pass independently.
5. For each end, estimate the background mismatch rate from the control window, with add-one smoothing. Split comparisons into shorter and longer matches at 24 supporting positions outside the tested site. Shrink each control rate toward the end's pooled rate with weight 100. For a terminal mismatch at offset k, q is the conversion intensity given a precursor from the read's held-out fold, averaged over that fold's exposure profiles. Require q to reach one quarter of that end's fitted fold peak and at least 4(1 − q)b where b is the corresponding background rate. Multiple qualifying mismatches still yield one selected record.

These rules improve recovery of nearby conversions and allow a single active end. They can still miss short, highly diverged, sparse and isolated molecules. One-sided library artifacts that generate the same substitutions give the same output. A read without another record supporting its mismatch cannot be selected.
