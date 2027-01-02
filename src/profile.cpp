// fqdup profile: argument parsing and FASTQ input for the libtaph library profiler
// (taph::run_library_profile), which does all of the estimation and writes the outputs.
// `dart profile` runs the same profiler, so both give byte-identical results.

#include "fqdup/fastq_common.hpp"
#include "fqdup/damage_profile.hpp"
#include "fqdup/damage_model_io.hpp"
#include "fqdup/logger.hpp"
#include "fqdup/version.hpp"

#include "taph/library_profile.hpp"

#include "fqdup/profile_cli.hpp"
#include "simple_split.hpp"
#include <algorithm>
#include <filesystem>
#include <exception>
#include <iostream>
#include <charconv>
#include <string_view>
#include <memory>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include "cli_help.hpp"
#include "ss_overlap.inc"
#include "joint_split.inc"

static void print_usage(const char*) {
    std::cerr << "See 'fqdup profile --help' or 'fqdup profile --help-advanced'.\n";
}

namespace {
// Recognize only the canonical full-length merged annotation. A name
// containing "FQT" alone, duplicate tags and stale coordinates do not count.
bool intact_merge(std::string_view header, size_t length) {
    constexpr std::string_view prefix = "FQT=v1;ch=merged;m=0;olen=";
    const auto first = header.find_first_of(" \t");
    if (first == std::string_view::npos || first == 0 || !length) return false;
    header.remove_prefix(first + 1);
    const auto pos = header.find("FQT=");
    if (pos == std::string_view::npos || (pos && header[pos-1] != ' ' && header[pos-1] != '\t'))
        return false;
    header.remove_prefix(pos);
    if (header.substr(0, prefix.size()) != prefix) return false;
    header.remove_prefix(prefix.size());
    const auto sep = header.find(";s=0;e=");
    if (sep == std::string_view::npos || !sep || header[0] == '0') return false;
    const auto n = header.substr(0, sep);
    if (header.substr(sep + 7) != n) return false;
    size_t original = 0;
    const auto end = n.data() + n.size();
    const auto parsed = std::from_chars(n.data(), end, original);
    return parsed.ec == std::errc{} && parsed.ptr == end && original == length;
}

struct MergeEvidence {
    bool scanning = true;
    bool any = false;
    bool all = true;
};

class FastqSeqReader : public taph::SeqReader {
public:
    FastqSeqReader(std::unique_ptr<FastqReaderBase> r, MergeEvidence& e)
        : reader_(std::move(r)), evidence_(e) {}
    bool next(std::string& seq) override {
        if (!reader_->read(rec_)) return false;
        profile_cli::check_record(rec_);
        if (evidence_.scanning && evidence_.all) {
            evidence_.any = true;
            evidence_.all = intact_merge(rec_.header, rec_.seq.size());
        }
        seq = std::move(rec_.seq);
        return true;
    }
private:
    std::unique_ptr<FastqReaderBase> reader_;
    FastqRecord rec_;
    MergeEvidence& evidence_;
};
} // namespace

static int profile_with_type(int argc, char** argv, taph::SampleDamageProfile::LibraryType* detected,
                             bool preserve_ends = false,
                             fqdup::LibraryDecision* decision = nullptr) try {
    taph::LibraryProfileOptions o;
    o.n_threads = static_cast<int>(std::thread::hardware_concurrency());
    if (o.n_threads < 1) o.n_threads = 1;
    std::string damage_json_out;   // scalar damage model for `split --damage-json`
    std::string model_bin_out;     // sample model and optional bin diagnostics

    for (int i = 1; i < argc; ++i) {
        std::string arg(argv[i]);
        if ((arg == "-i" || arg == "--input") && i + 1 < argc) {
            o.in_path = argv[++i];
        } else if ((arg == "-1" || arg == "--read1") && i + 1 < argc) {
            o.r1_path = argv[++i];
        } else if ((arg == "-2" || arg == "--read2") && i + 1 < argc) {
            o.r2_path = argv[++i];
        } else if ((arg == "-p" || arg == "--threads") && i + 1 < argc) {
            o.n_threads = profile_cli::integer(argv[++i], 1, 1024);
        } else if (arg == "--library-type" && i + 1 < argc) {
            std::string lt(argv[++i]);
            if (lt == "ss" || lt == "single-stranded")
                o.forced_lib = taph::SampleDamageProfile::LibraryType::SINGLE_STRANDED;
            else if (lt == "ds" || lt == "double-stranded")
                o.forced_lib = taph::SampleDamageProfile::LibraryType::DOUBLE_STRANDED;
            else if (lt != "auto") {
                std::cerr << "Error: unknown --library-type: " << lt << "\n";
                return 1;
            }
        } else if (arg == "--mask-threshold" && i + 1 < argc) {
            o.mask_threshold = profile_cli::number(argv[++i]);
        } else if (arg == "--tsv" && i + 1 < argc) {
            o.tsv_path = argv[++i];
        } else if (arg == "--json" && i + 1 < argc) {
            o.json_path = argv[++i];
        } else if (arg == "--damage-summary" && i + 1 < argc) {
            o.damage_summary_path = argv[++i];
        } else if (arg == "--damage-json-out" && i + 1 < argc) {
            damage_json_out = argv[++i];
        } else if (arg == "--model-bin-out" && i + 1 < argc) {
            model_bin_out = argv[++i];
        } else if (arg == "--json-level" && i + 1 < argc) {
            std::string lvl(argv[++i]);
            if (lvl == "summary")       o.json_level = 1;
            else if (lvl == "standard") o.json_level = 2;
            else if (lvl == "full")     o.json_level = 3;
            else {
                std::cerr << "Error: unknown --json-level: " << lvl
                          << " (choices: summary, standard, full)\n";
                return 1;
            }
        } else if (arg == "--count-table-json" && i + 1 < argc) {
            o.count_table_path = argv[++i];
        } else if (arg == "--html" && i + 1 < argc) {
            o.html_path = argv[++i];
        } else if (arg == "--subst-in" && i + 1 < argc) {
            std::stringstream ss_si(argv[++i]); std::string t_si;  // one flag, comma-separated list
            while (std::getline(ss_si, t_si, ',')) if (!t_si.empty()) o.subst_in_paths.push_back(t_si);
        } else if (arg == "--no-oxog") {
            o.run_oxog = false;
        } else if (arg == "--min-length" && i + 1 < argc) {
            o.min_length = profile_cli::integer(argv[++i]);
        } else if (arg == "--max-length" && i + 1 < argc) {
            o.max_length = profile_cli::integer(argv[++i]);
        } else if (arg == "--adapter-scan-reads" && i + 1 < argc) {
            long long v = profile_cli::integer(argv[++i], 0, INT64_MAX);
            if (v < 0) {
                std::cerr << "Error: --adapter-scan-reads must be >= 0 (0 = scan all), got " << v << "\n";
                return 1;
            }
            o.adapter_scan_reads = static_cast<int64_t>(v);
        } else if (arg == "--length-bins" && i + 1 < argc) {
            bool ok = true;
            o.lb_opts = taph::parse_length_bins(argv[++i], ok);
            if (!ok) {
                std::cerr << "Error: invalid --length-bins: " << argv[i] << "\n";
                return 1;
            }
        } else if (arg == "-h" || arg == "--help") {
            fqdup::command_help(std::cout, "profile");
            return 0;
        } else {
            std::cerr << "Error: unknown argument: " << arg << "\n";
            print_usage(argv[0]);
            return 1;
        }
    }

    if (o.r1_path.empty() != o.r2_path.empty()) {
        std::cerr << "Error: -1 and -2 must both be provided for paired input\n";
        print_usage(argv[0]);
        return 1;
    }
    if (o.in_path.empty() && o.r1_path.empty()) {
        std::cerr << "Error: -i FILE and/or -1/-2 required\n";
        print_usage(argv[0]);
        return 1;
    }
    auto inputs = o.subst_in_paths;
    inputs.insert(inputs.end(), {o.in_path, o.r1_path, o.r2_path});
    profile_cli::check_paths(inputs, {o.tsv_path, o.json_path, o.damage_summary_path,
                                      o.count_table_path, o.html_path, damage_json_out, model_bin_out});
    if (o.mask_threshold < 0 || o.mask_threshold > 1)
        throw std::invalid_argument("Mask threshold must be in [0,1]");
    if ((!damage_json_out.empty() || !model_bin_out.empty()) &&
        (!o.r1_path.empty() || o.in_path == "-" || !std::filesystem::is_regular_file(o.in_path)))
        throw std::invalid_argument("Model export requires a replayable single-end FASTQ file");
    o.producer = std::string("fqdup/") + FQDUP_VERSION;
    o.log_info = log_info;
    o.log_warn = log_warn;

    MergeEvidence evidence;
    evidence.scanning = o.r1_path.empty() && !preserve_ends;
    o.preserve_merged_ends = [&evidence, preserve_ends] {
        evidence.scanning = false;
        return preserve_ends || (evidence.any && evidence.all);
    };
    auto open_reader = [&evidence](const std::string& path, size_t threads) -> std::unique_ptr<taph::SeqReader> {
        return std::make_unique<FastqSeqReader>(make_fastq_reader(path, threads), evidence);
    };
    // Damage-model export for `fqdup split`: split loads these instead of re-deriving them.
    auto export_model = [&](const taph::ProfileModelExportInput& in) -> int {
        using Type = taph::SampleDamageProfile::LibraryType;
        // The zero-read finalizer returns before applying even an explicit
        // preparation. Its default DS value carries no evidence.
        const bool empty_fit = !in.paired_mode && o.subst_in_paths.empty() && in.reads_scanned == 0;
        const auto library = empty_fit ? o.forced_lib : in.library_type;
        if (empty_fit) {
            std::cout << "No reads entered the bulk fit. Disregard default library and damage values above.\n";
        } else {
            if (in.auto_evaluable)
                std::cout << "Library p_* values are relative model weights. They do not establish the lab protocol.\n";
            std::cout << "Bulk d_max measures terminal signal amplitude. "
                         "It cannot determine the damaged read fraction on its own.\n";
        }
        if (detected) *detected = library;
        if (decision) {
            decision->preliminary_call = in.auto_type == Type::DOUBLE_STRANDED ? "ds" :
                                  in.auto_type == Type::SINGLE_STRANDED ? "ss" : "unknown";
            decision->evaluable = in.auto_evaluable;
            decision->end_support_available = in.end_support_available;
            decision->depleted = in.depleted_3prime_purines;
            decision->skew_window = in.skew_window;
            decision->ends_preserved = in.merged_ends_preserved;
            decision->override_reason = in.auto_override_reason;
        }
        if (damage_json_out.empty() && model_bin_out.empty()) return 0;
        if (in.paired_mode) {
            std::cerr << "Error: --damage-json-out/--model-bin-out require single-end (-i merged); "
                         "cannot export in paired mode.\n";
            return 1;
        }
        // libtaph's export maps every non-SS call to DS. Preserve the same
        // unknown channel as direct estimation, including on model replay.
        auto bulk = in.bulk_dp;
        bulk.ss_mode = library == Type::SINGLE_STRANDED;
        bulk.mode_3prime = bulk.ss_mode ? Damage3PrimeMode::ss_ct :
                           library == Type::DOUBLE_STRANDED ? Damage3PrimeMode::ds_ga : Damage3PrimeMode::neutral;
        if (library == Type::UNKNOWN)
            std::cout << "Unknown preparation. The exported split model will abstain.\n";
        else if (!empty_fit)
            std::cout << "When eligible, the amplitude ratio pi_point sets a split prior or a low-abundance rank quota. "
                         "The profile verdict reports a separate co-occurrence estimate.\n";
        const std::string in_digest = fqdup_model_io::compute_input_digest(in.in_path);
        if (!damage_json_out.empty()) {
            if (!fqdup_model_io::write_damage_model_json(bulk, damage_json_out, in.reads_scanned, in_digest)) {
                std::cerr << "Error: cannot write model: " << damage_json_out << "\n";
                return 1;
            }
            std::cout << "Damage model (JSON): " << damage_json_out << "\n";
        }
        if (!model_bin_out.empty()) {
            DamageSplitModel sm;
            sm.fallback = bulk;
            if (!empty_fit && library != Type::UNKNOWN)
                sm = estimate_damage_split_model(
                    in.in_path, bulk, in.merged_lsd_hist.empty() ? nullptr : &in.merged_lsd_hist,
                    std::min(4, o.n_threads), o.min_length, o.max_length);
            if (!fqdup_model_io::write_split_model_bin(sm, model_bin_out, in.reads_scanned, in_digest)) {
                std::cerr << "Error: cannot write model: " << model_bin_out << "\n";
                return 1;
            }
            std::cout << "Split model (binary): " << model_bin_out
                      << " (" << sm.bins.size() << " diagnostic bins, sample-level scoring)\n";
        }
        return 0;
    };
    return taph::run_library_profile(o, open_reader, export_model);
} catch (const std::exception& error) {
    std::cerr << "fqdup profile: " << error.what() << '\n';
    return 1;
}

int profile_main(int argc, char** argv) { return profile_with_type(argc, argv, nullptr); }

// Handle only the short form. Explicit model, QC and output requests
// continue through their existing parsers with their original semantics.
int simple_profile_split(bool split, int argc, char** argv) try {
    using Type = taph::SampleDamageProfile::LibraryType;
    namespace fs = std::filesystem;
    std::string input, output, threads, type, witnesses;
    bool ss_overlap=false, joint=false;
    bool preserve_ends = false;
    const std::string name = split ? "split" : "profile";
    const std::string hint = "See 'fqdup " + name + " --help'.";
    if (argc == 1) {
        fqdup::command_help(std::cerr, split ? "split" : "profile");
        return 1;
    }
    // Help is a read-only operation even if it follows output arguments.
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--help" || a == "-h") {
            fqdup::command_help(std::cout, split ? "split" : "profile");
            return 0;
        }
        if (a == "--help-advanced") {
            fqdup::command_help(std::cout, split ? "split" : "profile", true);
            return 0;
        }
    }
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        auto take = [&](std::string& field) {
            if (!field.empty()) throw std::invalid_argument("Repeated option " + a + ". " + hint);
            if (++i >= argc || !*argv[i] || (argv[i][0] == '-' && argv[i][1]))
                throw std::invalid_argument("Missing value for " + a + ". " + hint);
            field = argv[i];
        };
        if (a == "-i" || a == "--input") take(input);
        else if ((a == "-p" || a == "--threads" || (split && a == "-t"))) take(threads);
        else if (a == "--library-type") take(type);
        else if (a == "--witness-fastq") take(witnesses);
        else if (a == "--joint-split") {
            if (joint) throw std::invalid_argument("Repeated --joint-split.");
            joint=true;
        }
        else if (a == "--ss-overlap") {
            if (ss_overlap) throw std::invalid_argument("Repeated --ss-overlap.");
            ss_overlap=true;
        }
        else if (a == "--preserve-ends") {
            if (preserve_ends) throw std::invalid_argument("Repeated --preserve-ends.");
            preserve_ends = true;
        }
        else if (a == "-o" || a == "--output" || a == "--output-dir") take(output);
        else if (a.empty() || a[0] != '-' || a == "--") {
            throw std::invalid_argument("Unexpected argument '" + a +
                                        "'. Supply the FASTQ with -i FILE. " + hint);
        } else {
            for (int j=1;j<argc;++j)
                if (std::string(argv[j])=="--joint-split" || std::string(argv[j])=="--witness-fastq")
                    throw std::invalid_argument("--joint-split requires simple profile or split options.");
            if (preserve_ends)
                throw std::invalid_argument("--preserve-ends requires the simple profile or split command.");
            // Preserve explicit advanced workflows. Never switch scoring
            // when the user has asked for a short-form destination.
            for (int j = i; j < argc; ++j) {
                if (std::string(argv[j]) == "-o" || std::string(argv[j]) == "--output" || std::string(argv[j]) == "--output-dir")
                    throw std::invalid_argument("Cannot combine " + a + " with -o. " + hint);
            }
            if (!output.empty())
                throw std::invalid_argument("Cannot combine " + a + " with -o. " + hint);
            return -1;
        }
    }
    if (input.empty()) throw std::invalid_argument("Missing required input -i FILE. " + hint);
    if (!fs::is_regular_file(input)) {
        if (!split && output.empty() && (input == "-" || fs::exists(input))) return -1;
        throw std::invalid_argument("Expected a readable FASTQ file: " + input);
    }
    if (threads.empty()) threads = std::to_string(std::clamp(std::thread::hardware_concurrency(), 1u, 8u));
    else {
        try { profile_cli::integer(threads, 1, 1024); }
        catch (const std::exception&) {
            throw std::invalid_argument("--threads must be an integer from 1 to 1024.");
        }
    }
    if (type.empty()) type = "auto";
    if (type == "double-stranded") type = "ds";
    if (type == "single-stranded") type = "ss";
    if (type != "auto" && type != "ds" && type != "ss")
        throw std::invalid_argument("--library-type expects auto, ds or ss.");
    if (joint && (ss_overlap || (type!="ds" && type!="ss")))
        throw std::invalid_argument("--joint-split requires --library-type ds or ss and excludes --ss-overlap.");
    if (!witnesses.empty()) {
        if (!joint || !fs::is_regular_file(witnesses) || fs::equivalent(input,witnesses))
            throw std::invalid_argument("--witness-fastq requires --joint-split and a separate regular FASTQ.");
    }
    if (joint) preserve_ends=true;
    if (ss_overlap && type!="ss")
        throw std::invalid_argument("--ss-overlap requires --library-type ss.");
    if (ss_overlap) preserve_ends=true;
    fs::path file = fs::path(input).filename();
    if (file.extension() == ".gz") file = file.stem();
    if (file.extension() == ".fastq" || file.extension() == ".fq") file = file.stem();
    const bool save = split || !output.empty();
    const fs::path dir = output.empty() ? file.string() + ".split" : output;
    if (save && fs::exists(fs::symlink_status(dir)))
        throw std::runtime_error(dir.string() + " exists. Choose a new directory with -o DIR.");
    auto run = [](std::vector<std::string> args, auto fn) {
        std::vector<char*> raw;
        for (auto& s : args) raw.push_back(s.data());
        raw.push_back(nullptr);
        return fn(static_cast<int>(args.size()), raw.data());
    };
    const bool automatic = type == "auto";
    Type library = Type::UNKNOWN;
    fqdup::SplitPreview result;
    fqdup::LibraryDecision decision;
    decision.supplied = !automatic;
    const auto recovered = (dir / "recovered.fq.gz").string();
    const auto selected = (dir / "selected.fq.gz").string();
    const auto rest = (dir / "remainder.fq.gz").string();
    const auto unknown = (dir / "unresolved.fq.gz").string();
    const auto report = (dir / "report.json").string();
    const auto json = (dir / "profile.json").string();
    const auto html = (dir / "profile.html").string();
    if (save && !fs::create_directory(dir))
        throw std::runtime_error("Cannot create " + dir.string());
    try {
        std::vector<std::string> qc{"profile", "-i", input, "-p", threads, "--library-type", type};
        if (save && !split) qc.insert(qc.end(), {"--json", json, "--html", html});
        if (run(qc, [&](int n, char** v) { return profile_with_type(n, v, &library, preserve_ends, &decision); }))
            throw std::runtime_error("Could not profile " + input);
        type = library == Type::DOUBLE_STRANDED ? "ds" : library == Type::SINGLE_STRANDED ? "ss" : "unknown";
        decision.effective_call = type;
        if (joint) {
            if(type=="unknown") throw std::runtime_error("Joint split preparation mismatch");
            result.ss_blocked=decision.depleted;
            joint_split::run(input,split,type=="ds",selected,rest,unknown,recovered,witnesses,result);
        } else if (ss_overlap) {
            if(type!="ss") throw std::runtime_error("SS preparation mismatch");
            result.ss_blocked=decision.depleted;
            ss_overlap_run(input,split,selected,rest,unknown,result);
        } else if (type == "ds") {
            std::vector<std::string> args{split ? "split" : "profile", "--read-damage", "-i", input,
                                          "-p", threads, "--library-type", "ds", "--ct-policy", "context"};
            if (split) args.insert(args.end(), {"--out-supported", selected, "--out-remainder", rest,
                                                "--out-unresolved", unknown});
            if (save) args.insert(args.end(), {"--json", report});
            if (run(args, [&](int n, char** v) { return read_damage_with_preview(split,n,v,&result,&decision); }))
                throw std::runtime_error("Could not score double-stranded reads");
        } else if (type == "ss") {
            result.ss_blocked = decision.depleted;
            std::cout << "SS selection fits a separate sample model on the original reads.\n";
            std::vector<std::string> args{"split","-i",input,"-p",threads,"--library-type","ss"};
            if (split) args.insert(args.end(), {"--out-damaged", selected, "--out-undamaged", rest,
                                                "--out-unresolved", unknown});
            if (run(args, [&](int n, char** v) { return split_with_preview(n,v,&result); }))
                throw std::runtime_error("Could not score single-stranded reads");
        } else {
            auto reader = make_fastq_reader(input);
            std::unique_ptr<FastqWriter> writer;
            if (split) {
                FastqWriter(selected,true,1,1u<<20).close();
                FastqWriter(rest,true,1,1u<<20).close();
                writer = std::make_unique<FastqWriter>(unknown,true,1,1u<<20);
            }
            FastqRecord row;
            while (reader->read(row)) {
                profile_cli::check_record(row);
                ++result.unresolved;
                if (writer) writer->write(row);
            }
            if (writer) writer->close();
        }
        if (save && (joint || type != "ds")) result.save(report, type, decision);
    } catch (...) {
        if (save) {
            std::error_code ec;
            if (split) {
                for (const auto& p : {selected, rest, unknown}) fs::remove(p, ec);
                if (!witnesses.empty()) fs::remove(recovered, ec);
            } else {
                fs::remove(json, ec);
                fs::remove(html, ec);
            }
            fs::remove(report, ec);
            fs::remove(dir, ec);
        }
        throw;
    }
    if (decision.depleted)
        std::cerr << "Most final six-base windows lack both A and G. Check for a technical tail "
                     "before interpreting end damage. No tail was removed by this check.\n";
    else if (decision.skew_window > 0)
        std::cerr << "Unusual 3-prime composition. Check for a residual technical tail. "
                     "The test window does not determine the trim length.\n";
    if (automatic && type != "unknown") {
        std::cerr << "The " << type << " scoring model was inferred from the reads. "
                     "If the library preparation is known, specify --library-type ds or ss.\n";
    }
    if (!automatic && type != decision.preliminary_call && decision.preliminary_call != "unknown")
        std::cerr << "Using the supplied " << type << " model. The preliminary fit suggested "
                  << decision.preliminary_call << ".\n";
    if (automatic && type == "unknown" && !decision.override_reason.empty())
        std::cerr << "Automatic model withheld (" << decision.override_reason << ").\n";
    if (type == "ds" && result.unresolved && !result.selected && !result.remainder && !result.recovered)
        std::cerr << "All reads remain unresolved. The model choice alone does not establish damage.\n";
    result.print(type);
    if (save) std::cout << "Results: " << dir.string() << '\n';
    return 0;
} catch (const std::exception& e) {
    std::cerr << "fqdup " << (split ? "split" : "profile") << ": " << e.what() << '\n';
    return 1;
}
