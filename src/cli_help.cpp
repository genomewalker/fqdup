#include "cli_help.hpp"
#include <string>

namespace fqdup {
namespace {
struct Help {
    std::ostream& out;
    void section(const char* title) const { out << '\n' << title << '\n'; }
    void row(std::string_view flag, std::string_view description) const {
        constexpr size_t width = 30;
        out << "  " << flag;
        if (flag.size() + 2 > width) out << '\n' << std::string(width + 2, ' ');
        else out << std::string(width - flag.size(), ' ');
        while (description.size() > 56) {
            const auto pos = description.rfind(' ', 56);
            if (pos == std::string_view::npos) break;
            out << description.substr(0, pos) << '\n' << std::string(width + 2, ' ');
            description.remove_prefix(pos + 1);
        }
        out << description << '\n';
    }
};
} // namespace


static void advanced_help(std::ostream& out, std::string_view cmd) {
    const Help h{out};
    h.section("Advanced options");
    if (cmd == "merge") {
        out << "  Repeat -1 and -2 or supply comma-separated files in matching lane order.\n";
        h.row("    --min-length N", "Minimum retained length in bases");
        h.row("    --min-overlap N", "Minimum overlapping bases");
        h.row("    --max-mm-rate F", "Maximum mismatch rate");
        h.row("    --outcomes MODE", "full (default), summary (outcomes.summary.tsv) or none");
        h.row("    --cutoff F", "Merge cutoff (default: 0.316). A library-specific minimum applies.");
        out << "  --cutoff auto is unavailable until an error budget is declared.\n"
               "  The repair boundary is at least 0.05 by default.\n";
        h.row("    --cutoffs FILE", "Read a list of cutoffs from a file");
        h.row("    --prior-fit MODE", "counts (default) or full");
        h.row("    --no-family", "Disable family correction. This can lower accuracy on duplicated libraries.");
        h.row("    --allow-sub-floor", "Allow cutoffs below the library minimum");
        h.row("    --timings", "Report stage timings");
        h.row("    --calibration", "Collect calibration diagnostics");
        h.row("    --debug-stages", "Report intermediate stages");
        h.row("    --repair-shadow", "Collect repair diagnostics");
        h.row("    --legacy-merge", "Use the earlier merger. See --legacy-merge --help.");
    } else if (cmd == "trim") {
        h.row("    --scan-reads N", "Collapsed reads to scan (default: 1000000, 0 for all)");
        h.row("    --stub5 DNA", "Specify the 5' stub on collapsed reads");
        h.row("    --stub3 DNA", "Specify the 3' stub on collapsed reads");
        h.section("Raw single-end reads");
        out << "  Supply --single-end and --min-length. Omit stub and scan options.\n"
               "  Use 1 to 64 threads. Exact adapter matches can also trim biological motifs.\n";
        h.row("    --clip5 N", "Remove a fixed number of bases from the 5' end");
        h.row("    --clip3 N", "Remove a fixed number of bases from the 3' end");
        h.row("    --adapter5 DNA", "Specify a 5' adapter");
        h.row("    --adapter3 DNA", "Specify a 3' adapter");
        h.row("    --adapter-min-overlap N", "Minimum matching bases, required with an adapter");
        h.row("    --quality-trim MODE", "none (default) or ends");
        h.row("    --min-phred N", "Quality cutoff from 0 to 93, required with ends");
        h.row("    --report FILE", "Write trimming statistics");
    } else if (cmd == "sort") {
        h.row("-N, --natural", "Sort numeric suffixes by value");
        out << "  Use the same ordering for originals and extensions.\n";
    } else if (cmd == "extend") {
        h.row("    --no-damage", "Skip damage estimation and masking");
        h.row("    --mask-5 N", "Override the 5' mask length. Also supply --mask-3.");
        h.row("    --mask-3 N", "Override the 3' mask length. Also supply --mask-5.");
        h.row("    --mask-threshold F", "Excess damage threshold (default: 0.05)");
        h.row("    --damage-sample N", "Reads for estimation (default: 1000000, 0 for all)");
        h.row("    --no-damage-qc", "Skip adapter and hexamer diagnostics");
        h.row("    --damage-qc-scan-reads N", "Reads to inspect (default: 1000000, 0 for all)");
        h.row("    --damage-clip-pass MODE", "off, report (default) or refit");
        h.row("    --min-qual N", "Minimum base quality (default: 20)");
        h.row("    --bbhash", "Use a lower-memory index");
    } else if (cmd == "view") {
        h.row("    --staircase N", "Show mismatches for cluster N");
        h.row("    --bundle", "Group clusters by terminal k-mers");
        h.row("    --end-k N", "Terminal k-mer length (default: 16)");
        h.row("    --bundle-staircase HEX", "Show mismatches across a bundle");
        h.row("    --min-bundle-size N", "Smallest bundle to show (default: 2)");
        h.row("    --top-edges N", "Rank clusters by edge count");
        h.row("    --dump-members", "Write membership as TSV or JSON Lines with --json");
        h.row("    --member-of FILE", "Match FASTQ sequences exactly. Unmatched reads get -1.");
    } else if (cmd == "profile") {
        out << "  Paired QC and custom exports run without a split preview. Omit -o.\n";
        h.row("-1, --read1 FILE", "First mates for paired QC");
        h.row("-2, --read2 FILE", "Second mates in the same order");
        h.row("    --subst-in FILE[,FILE]", "Base substitutions from merge");
        h.row("    --min-length N", "Minimum read length in bases");
        h.row("    --max-length N", "Maximum read length (0 disables)");
        h.row("    --length-bins SPEC", "auto, off, a quantile count or comma-separated edges");
        h.row("    --mask-threshold F", "Excess deamination threshold (default: 0.05)");
        h.row("    --adapter-scan-reads N", "Reads to inspect (default: 1000000, 0 for all)");
        h.row("    --no-oxog", "Skip oxidative damage channels");
        h.row("    --html FILE", "Write an interactive HTML report");
        h.row("    --json FILE", "Write a library profile");
        h.row("    --json-level LEVEL", "summary, standard (default) or full");
        h.row("    --tsv FILE", "Write per-position measurements");
        h.row("    --count-table-json FILE", "Write counts in JSON Lines format");
        h.row("    --damage-summary FILE", "Write a damage summary for DART");
        h.row("    --model-bin-out FILE", "Export a single-file fit for split --model-bin");
        h.row("    --damage-json-out FILE", "Export a scalar model for split --damage-json");
    } else if (cmd == "split") {
        out << "  Legacy outputs use a different classifier and can disagree with profile.\n"
               "  Use -o for preview parity. Otherwise choose at least one of the first two\n"
               "  outputs below and specify how to handle unresolved reads.\n";
        h.row("    --out-damaged FILE", "Write reads classified as damaged");
        h.row("    --out-undamaged FILE", "Write reads classified as undamaged");
        h.row("    --out-unresolved FILE", "Write eligible reads when the fit abstains");
        h.row("    --unresolved-as-undamaged", "Send abstentions to --out-undamaged");
        h.row("    --split-model MODEL", "auto (default), bulk or empirical");
        h.row("    --split-threshold F", "Log-odds threshold (default: 0)");
        h.row("    --min-length N", "Minimum length (default: 16, 0 disables)");
        h.row("    --max-length N", "Maximum length (default: no limit)");
        h.row("    --damage-deam-sample N", "Initial sample (default: 5000000, 0 for all)");
        h.row("    --model-bin FILE", "Read a model from profile --model-bin-out");
        h.row("    --damage-json FILE", "Read a scalar model from profile --damage-json-out");
        h.row("    --allow-model-mismatch", "Allow a different input digest (default: refuse)");
    } else if (cmd == "derep") {
        out << "  Choose at most one extension mode. Both keep the longest original in each group\n"
               "  and carry group counts into PCR correction. The temporary directory\n"
               "  defaults to the system location. Set TMPDIR to choose another disk.\n";
        h.row("    --prior-fqcl FILE", "Replay counts from the matching derep FASTQ and .fqcl");
        h.row("    --no-revcomp", "Disable reverse-complement matching");
        h.row("    --no-error-correct", "Skip PCR error correction and cluster history");
        h.row("    --max-mem GB", "Limit estimated memory for error correction (0 disables)");
        h.row("    --damage MODE", "off, report (default) or collapse. Collapse changes terminal damage estimates.");
        h.row("    --subst-in FILE", "Use substitutions and declared library type from merge");
        h.row("    --damage-clip-pass MODE", "off, report (default) or refit");
        h.row("    --damage-scan N", "Sample reads for QC (default: 1000000, 0 for all)");
        h.row("    --damage-deam-sample N", "Sample reads to fit damage (default: 5000000, 0 for all)");
        h.row("    --out-damaged FILE", "Legacy log-odds split, damaged output");
        h.row("    --out-undamaged FILE", "Legacy log-odds split, undamaged output");
        h.row("    --split-model MODE", "Sample LLR (auto, bulk and empirical use the same score)");
        h.row("    --split-threshold F", "Legacy log-odds threshold (default: 0)");
        h.row("    --errcor-rescue-indels", "Recover pure gaps only, incompatible with --cluster-format");
        h.section("Error correction");
        h.row("    --errcor-empirical", "Use empirical posterior odds (default)");
        h.row("    --errcor-legacy-veto", "Use the earlier SNP protection rule");
        h.row("    --no-b1-damage-adjust", "Protect transitions throughout the read");
        h.row("    --b1-kappa-min F", "Minimum interior transition ratio (default: 2)");
        h.row("    --b1-cs-min-total N", "Minimum child reads for cross-strand protection");
        h.row("    --errcor-snp-threshold F", "Protect variants above this frequency (default: 0.20)");
        h.row("    --errcor-snp-min-count N", "Minimum absolute variant count");
        h.row("    --errcor-snp-cutoff N", "Low coverage cutoff (default: 10)");
        h.row("    --errcor-snp-factor F", "Low coverage multiplier (default: 1.75)");
        h.row("    --errcor-bucket-cap N", "Limit pairs per bucket (0 disables)");
        h.row("    --errcor-bucket-cap-lowcomplexity", "Limit only low-complexity buckets");
        h.row("    --errcor-bucket-cap-complexity-frac F", "Distinct 4-mer fraction defining low complexity");
        h.row("    --protect-transversions", "Protect A/T and C/G transversions");
        h.row("    --errcor-adj-len", "Check clusters differing by one base in length");
        h.row("    --b3-disable", "Disable the multi-mismatch correction stage");
        h.row("    --b3-min-n-elig N", "Minimum eligible count for that stage");
        h.row("    --b3-min-mass F", "Minimum supporting mass");
        h.row("    --b3-deam-threshold F", "Deamination threshold");
        h.row("    --b3-max-hamming N", "Maximum number of mismatches");
        h.row("    --b3-count-ratio F", "Cluster count ratio threshold");
        h.section("Indel recovery");
        h.row("    --rescue-min-hits N", "Minimum shared syncmers");
        h.row("    --rescue-topk N", "Maximum candidate parents per child");
        h.row("    --rescue-bundle-hot N", "Skip bundles at or above this occupancy");
        h.row("    --rescue-hash-hot N", "Skip posting lists at or above this length");
        h.row("    --rescue-alpha-ins F", "Log-odds penalty per insertion");
        h.row("    --rescue-alpha-del F", "Log-odds penalty per deletion");
        h.row("    --rescue-mask-bonus F", "Bonus for an indel in a damage mask");
        h.section("Damage model and PCR");
        h.row("    --damage-dmax F", "Terminal amplitude with --damage collapse");
        h.row("    --damage-dmax5 F", "Override the 5' amplitude");
        h.row("    --damage-dmax3 F", "Override the 3' amplitude");
        h.row("    --damage-lambda F", "Decay rate for both ends");
        h.row("    --damage-lambda5 F", "Override the 5' decay rate");
        h.row("    --damage-lambda3 F", "Override the 3' decay rate");
        h.row("    --damage-bg F", "Background deamination rate");
        h.row("    --mask-threshold F", "Threshold for excess deamination");
        h.row("    --pcr-cycles N", "PCR cycles to record");
        h.row("    --pcr-efficiency F", "Amplification efficiency per cycle");
        h.row("    --pcr-error-rate F", "Substitutions per base per doubling");
    }
    if (cmd == "profile" || cmd == "split")
        out << "\n  For experimental DS evidence, run fqdup " << cmd << " --read-damage --help.\n";
}

void command_help(std::ostream& out, std::string_view cmd, bool advanced) {
    const Help h{out};
    const bool qc = cmd == "profile";
    const bool split = cmd == "split";
    const bool dir = cmd == "merge" || qc || split;
    const bool view = cmd == "view";
    const char* input = "Input FASTQ, plain or gzip (required)";
    const char* output = "Output FASTQ (required)";
    const char* threads = "Worker threads (default: automatic)";
    const char* syntax = "-i FILE -o FILE";
    const char* description = "";
    const char* example = "";
    const char* result = "";
    if (cmd == "merge") {
        syntax = "-1 FILE -2 FILE -o DIR";
        description = "Combine overlapping mates into single fragments.";
        output = "New directory for merged and unmerged reads (required)";
        threads = "Worker threads (default: 1)";
        result = "merged.fq, r1.fq, r2.fq, orphan.fq and outcomes.jsonl by default.";
        example = "merge -1 R1.fq.gz -2 R2.fq.gz -o merged";
    } else if (cmd == "trim") {
        description = "Remove residual adapter stubs from collapsed reads.";
        result = "One FASTQ containing the reads that pass the length filters.";
        example = "trim -i merged.fq.gz -o trimmed.fq.gz --min-length 30";
    } else if (cmd == "sort") {
        syntax = "-i FILE -o FILE --max-memory SIZE";
        description = "Sort FASTQ records by read ID before deduplication.";
        result = "One FASTQ sorted by read ID.";
        example = "sort -i reads.fq.gz -o sorted.fq.gz --max-memory 8G";
    } else if (cmd == "derep") {
        description = "Remove duplicates from sorted reads and correct PCR errors.";
        input = "FASTQ sorted by read ID (required)";
        result = "Original read representatives. Extension bases are never written to the output.";
        example = "derep -i sorted.fq.gz -o dedup.fq.gz";
    } else if (cmd == "extend") {
        description = "Extend merged reads to identify duplicates with different trimmed ends.";
        input = "Merged FASTQ (required)";
        threads = "Worker threads (default: 1)";
        result = "Extended sequences for matching. Retain the original reads for analysis.";
        example = "extend -i merged.fq.gz -o extended.fq.gz";
    } else if (qc || split) {
        syntax = "-i READS.fq[.gz]";
        description = qc ? "Check library quality and preview how split will group the reads."
                         : "Separate reads using the damage evidence shown by profile.";
        input = "Merged, deduplicated FASTQ, plain or gzip (required)";
        output = qc ? "New report directory (default: screen only)"
                    : "New directory (default: ./<sample>.split/)";
        threads = "Worker threads (default: up to 8)";
        result = qc ? "With -o, save profile.html, profile.json and report.json."
                    : "selected.fq.gz, remainder.fq.gz, unresolved.fq.gz and report.json.";
        example = qc ? "profile -i reads.fq.gz\n  fqdup profile -i reads.fq.gz -o sample.qc"
                     : "split -i reads.fq.gz -o sample.split";
    } else if (view) {
        syntax = "-i FILE.fqcl";
        description = "Inspect cluster membership and duplicate relationships.";
        input = "Cluster file from derep (required)";
        output = "Write an HTML report (alias: --html)";
        result = "A summary on standard output by default. Use -o for an HTML report.";
        example = "view -i clusters.fqcl -o clusters.html";
    }
    std::string invocation(cmd);
    out << "Usage: fqdup " << invocation << ' ' << syntax << " [options]\n\n" << description << '\n';
    h.section("Input and output");
    if (cmd == "merge") {
        h.row("-1, --read1 FILE", "First mates (required)");
        h.row("-2, --read2 FILE", "Second mates in the same order (required)");
    } else h.row("-i, --input FILE", input);
    h.row(dir ? "-o, --output DIR" : "-o, --output FILE", output);
    if (dir) h.row("    --output-dir DIR", "Alias for --output");
    h.section("Options");
    if (cmd == "sort") h.row("    --max-memory SIZE", "Memory limit, for example 8G (required)");
    if (!view) h.row("-p, --threads N", threads);
    if (qc || split)
        h.row("    --preserve-ends", "Keep input ends during profiling (automatic for intact FQT merged reads)");
    if (qc || split) {
        h.row("    --joint-split", "Use fitted profiles and direct overlap evidence. Requires ds or ss. Research use.");
        h.row("    --witness-fastq FILE", "Same-library merged reads for --joint-split. Places supported unresolved reads in recovered.fq.gz on split.");
        h.row("    --ss-overlap", "Experimental merged SS evidence. Requires --library-type ss. Preserves ends.");
    }
    if (qc || split || cmd == "extend" || cmd == "derep")
        h.row("    --library-type TYPE", "auto (default), ds or ss");
    if (cmd == "merge") {
        h.row("    --library-type TYPE", "ds (double-stranded) or ss (single-stranded)");
        h.row("    --adapter1 DNA", "Adapter sequence for first mates");
        h.row("    --adapter2 DNA", "Adapter sequence for second mates");
    } else if (cmd == "trim") {
        h.row("    --single-end", "Trim raw single-end reads. Requires --min-length.");
        h.row("    --min-length N", "Minimum retained bases (default for collapsed reads: 15)");
        h.row("    --max-length N", "Maximum retained bases (default: no limit)");
    } else if (cmd == "sort") {
        h.row("-t, --temp-dir DIR", "Temporary directory (default: current directory)");
        h.row("    --fast", "Use uncompressed temporary files");
    } else if (cmd == "extend") {
        h.row("-k, --kmer-size N", "Odd k-mer length from 5 to 31 (default: 17)");
        h.row("    --min-count N", "Minimum edge support (default: 2)");
        h.row("    --max-extend N", "Maximum added bases per end (default: 100)");
    } else if (cmd == "derep") {
        h.row("    --extend", "Build extensions for grouping before deduplication");
        h.row("-e, --extended FILE", "Use existing extensions with matching IDs and order. Do not supply R2 reads.");
        h.row("    --min-length N", "Minimum read length in bases (default: 16)");
        h.row("    --max-length N", "Maximum read length (default: no limit)");
        h.row("-c, --cluster-stats FILE", "Write cluster counts as compressed TSV");
        h.row("    --family-model MODE", "standard (default without mates), guarded (with mates), auto, capture or oriented");
        h.row("    --evidence FILE", "Use evidence.bin from merge --derep-evidence with its original merged.fq");
        h.row("    --mate1 FILE --mate2 FILE", "Raw mates for full ungapped inserts, all three files sorted by ID");
        h.row("    --capture-evidence FILE", "Report local allele support as TSV (capture only)");
        h.row("    --cluster-format FILE", "Write substitution genealogy and counts for replay");
    } else if (view) {
        h.row("    --cluster N", "Show the tree for one cluster");
        h.row("    --top-members N", "Show the largest N clusters by member count");
        h.row("    --json", "Write the selected summary as JSON");
    }
    h.row("-h, --help", "Show options and examples");
    h.row("    --help-advanced", "Show additional controls");
    h.section("Outputs");
    out << "  " << result << '\n';
    if (qc || split) {
        out << "  If library type is uncertain, every read is unresolved.\n"
               "  The output directory must be new and its parent must exist.\n";
        if (split) out << "  Lower-scoring reads in remainder may still carry damage.\n";
    }
    if (advanced) advanced_help(out, cmd);
    h.section("Examples");
    out << "  fqdup " << example << '\n';
    if (cmd == "derep")
        out << "  fqdup derep -i sorted.fq.gz -o dedup.fq.gz --extend\n"
               "  fqdup derep -i sorted.fq.gz -o dedup.fq.gz --extended extended.fq.gz\n";
    if (advanced && qc) out << "  fqdup profile -1 R1.fq.gz -2 R2.fq.gz --html paired.html\n";
    if (advanced && cmd == "trim")
        out << "  fqdup trim --single-end -i raw.fq.gz -o trimmed.fq.gz --min-length 30\n";
}

} // namespace fqdup
