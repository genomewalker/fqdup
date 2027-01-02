// Sample-level scoring and read selection for named outputs and the SS preview.
#include "fqdup/profile_cli.hpp"
#include "simple_split.hpp"
#include <unordered_map>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <limits>
#include <vector>
#include <memory>
#include <string>
#include <thread>

#include "fqdup/damage_profile.hpp"
#include "fqdup/damage_model_io.hpp"
#include "fqdup/fastq_common.hpp"
#include "fqdup/logger.hpp"
#include "fqdup/version.hpp"

#include "cli_help.hpp"
#include "ss_witness.inc"

static void usage(const char*) {
    std::cerr << "See 'fqdup split --help' or 'fqdup split --help-advanced'.\n";
}

int split_with_preview(int argc, char** argv, fqdup::SplitPreview* preview) try {
    std::string in_path, out_damaged_path, out_undamaged_path, unresolved_path;
    bool legacy_abstain = false;
    std::string model_bin_path, damage_json_path;
    bool allow_model_mismatch = false;
    float split_threshold = 0.0f;
    int min_length = 16;  // default 16 bp; 0=disabled (no lower cap)
    int max_length = 0;   // 0=disabled (no upper cap); drop reads longer than this before classify
    int64_t damage_deam_max_reads = 5'000'000;
    unsigned threads = std::max(1u, std::thread::hardware_concurrency());

    auto forced_library_type = taph::SampleDamageProfile::LibraryType::UNKNOWN;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if ((a == "-i" || a == "--input") && i+1 < argc)       { in_path = argv[++i]; }
        else if (a == "--out-damaged"  && i+1 < argc)           { out_damaged_path = argv[++i]; }
        else if (a == "--out-undamaged" && i+1 < argc)          { out_undamaged_path = argv[++i]; }
        else if (a == "--out-unresolved" && i+1 < argc) { unresolved_path = argv[++i]; }
        else if (a == "--unresolved-as-undamaged") { legacy_abstain = true; }
        else if (a == "--split-threshold" && i+1 < argc)        { split_threshold = profile_cli::number(argv[++i]); }
        else if (a == "--min-length" && i+1 < argc)             { min_length = profile_cli::integer(argv[++i]); }
        else if (a == "--max-length" && i+1 < argc)             { max_length = profile_cli::integer(argv[++i]); }
        else if (a == "--damage-deam-sample" && i+1 < argc)     { damage_deam_max_reads = profile_cli::integer(argv[++i], 0, INT64_MAX); }
        else if (a == "--model-bin" && i+1 < argc)              { model_bin_path = argv[++i]; }
        else if (a == "--damage-json" && i+1 < argc)            { damage_json_path = argv[++i]; }
        else if (a == "--allow-model-mismatch")                 { allow_model_mismatch = true; }
        else if ((a == "-p" || a == "--threads" || a == "-t") && i+1 < argc) { threads = profile_cli::integer(argv[++i], 1, 1024); }  // -t: back-compat alias for -p
        else if (a == "--library-type" && i+1 < argc) {
            std::string m = argv[++i];
            if      (m == "ds")   forced_library_type = taph::SampleDamageProfile::LibraryType::DOUBLE_STRANDED;
            else if (m == "ss")   forced_library_type = taph::SampleDamageProfile::LibraryType::SINGLE_STRANDED;
            else if (m == "auto") forced_library_type = taph::SampleDamageProfile::LibraryType::UNKNOWN;
            else { std::cerr << "Error: unknown --library-type '" << m << "'\n"; return 1; }
        }
        else if (a == "-h" || a == "--help") { fqdup::command_help(std::cout, "split"); return 0; }
        else { std::cerr << "Error: unknown option '" << a << "'\n"; usage(argv[0]); return 1; }
    }

    if (in_path.empty()) {
        std::cerr << "Error: -i INPUT required\n";
        usage(argv[0]);
        return 1;
    }
    if (!preview && out_damaged_path.empty() && out_undamaged_path.empty()) {
        std::cerr << "Error: at least one of --out-damaged / --out-undamaged required\n";
        usage(argv[0]);
        return 1;
    }
    if (min_length < 0) {
        std::cerr << "split: --min-length must be >= 0 (0 = disabled)\n";
        return 1;
    }
    if (max_length != 0 && max_length < min_length) {
        std::cerr << "split: --max-length must be >= --min-length (or 0 to disable)\n";
        return 1;
    }

    const char* score_path = preview ? nullptr : std::getenv("FQDUP_SPLIT_SCORES");
    profile_cli::check_paths({in_path, model_bin_path, damage_json_path},
        {out_damaged_path, out_undamaged_path, unresolved_path, score_path ? score_path : ""});
    if (legacy_abstain && (!unresolved_path.empty() || out_undamaged_path.empty()))
        throw std::invalid_argument("--unresolved-as-undamaged requires only the undamaged fallback");
    if (!model_bin_path.empty() && !damage_json_path.empty())
        throw std::invalid_argument("Choose one model input");
    if (!std::filesystem::is_regular_file(in_path))
        throw std::invalid_argument("split requires a replayable FASTQ file");
    if (!preview)
        std::cerr << "fqdup split: named outputs use the legacy classifier. "
                     "Use -o DIR to match the profile preview.\n";
    init_logger("");
    log_info("=== fqdup split: damage-score classification (no deduplication) ===");
    log_info("fqdup version: " FQDUP_VERSION);
    log_info("Input: " + in_path);
    if (!out_damaged_path.empty())   log_info("Selected output: " + out_damaged_path);
    if (!out_undamaged_path.empty()) log_info("Remainder output: " + out_undamaged_path);

    try {
        DamageProfile    profile;

        // Digest guard: a reused model must come from the same read-set as the input.
        auto guard_digest = [&](const std::string& model_digest, const char* flag) -> bool {
            if (allow_model_mismatch) return true;
            const std::string in_digest = fqdup_model_io::compute_input_digest(in_path);
            if (in_digest == model_digest) return true;
            std::cerr << "Error: " << flag << " was built on a different read-set (model digest "
                      << model_digest << " != input " << in_digest << ").\n"
                      << "       Refusing to score one dataset with another's model; "
                         "pass --allow-model-mismatch to override.\n";
            return false;
        };

        if (!model_bin_path.empty()) {
            DamageSplitModel split_model;
            int64_t model_n = -1; std::string model_digest;
            if (!fqdup_model_io::read_split_model_bin(model_bin_path, split_model, model_n, model_digest)) {
                std::cerr << "Error: bad/incompatible --model-bin (regenerate with fqdup profile v3 format): " << model_bin_path << "\n";
                return 1;
            }
            if (!guard_digest(model_digest, "--model-bin")) return 1;
            profile = split_model.fallback;
            log_info("Using sample parameters from " + model_bin_path + " (" +
                     std::to_string(split_model.bins.size()) + " diagnostic bins).");
        } else if (!damage_json_path.empty()) {
            // Reuse a JSON profile.
            int64_t model_n = -1; std::string model_digest;
            if (!fqdup_model_io::load_damage_model_json(damage_json_path, profile, model_n, model_digest)) {
                std::cerr << "Error: cannot read --damage-json " << damage_json_path << "\n";
                return 1;
            }
            if (!guard_digest(model_digest, "--damage-json")) return 1;
            log_info("Loaded scalar damage model from " + damage_json_path +
                     " (skips Pass-0).");
        } else {
            // Fit the input, expanding the sample if needed.
            if (damage_deam_max_reads > 0)
                log_info("Initial damage scan limited to " + std::to_string(damage_deam_max_reads) + " records");
            DamageEstimateOptions opts;
            opts.forced_lib         = forced_library_type;
            opts.qc_enabled         = false;
            opts.max_reads          = damage_deam_max_reads;
            opts.threads            = std::max(1u, threads);

            auto t0 = std::chrono::steady_clock::now();
            DamageEstimate est = estimate_damage_with_qc(in_path, opts);
            {
                char b[64]; std::snprintf(b, sizeof(b), "%.1f s",
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
                log_info("Phase timer: damage estimation = " + std::string(b));
            }

            // Adaptive Pass-0 escalation: rescan full depth when a capped scan leaves a present
            // terminal signal unresolved (deep-coverage libraries are where the cap bites).
            if (opts.max_reads > 0) {
                const auto st = est.profile.pi_state;
                const bool resolved = (st == taph::DamageConfidence::DETECTED ||
                                       st == taph::DamageConfidence::LOW_ABUNDANCE);
                const float sig = std::max(est.profile.d_max_5prime, est.profile.d_max_3prime);
                if (!resolved && sig > 0.02f && est.reads_seen >= opts.max_reads) {
                    char m[160];
                    std::snprintf(m, sizeof(m),
                        "Pass 0 inconclusive at %lld reads with d_max=%.3f present; rescanning at full depth.",
                        (long long)est.reads_seen, sig);
                    log_info(m);
                    DamageEstimateOptions full_opts = opts;
                    full_opts.max_reads = 0;
                    est = estimate_damage_with_qc(in_path, full_opts);
                }
            }
            profile = est.profile;
            // Only reads entering this fit increment the histogram. With
            // none, libtaph leaves its default DS value even for forced SS.
            if (std::none_of(est.lsd_hist.begin(), est.lsd_hist.end(), [](uint64_t n) { return n != 0; })) {
                using Type = taph::SampleDamageProfile::LibraryType;
                profile.ss_mode = forced_library_type == Type::SINGLE_STRANDED;
                profile.mode_3prime = profile.ss_mode ? Damage3PrimeMode::ss_ct :
                    forced_library_type == Type::DOUBLE_STRANDED ? Damage3PrimeMode::ds_ga : Damage3PrimeMode::neutral;
                log_info("No reads entered the bulk fit. No library preparation could be inferred.");
            }
        }

        // The scorer only distinguishes SS from DS. A neutral channel
        // cannot be scored by treating ss_mode=false as evidence for DS.
        const bool known_channel = profile.mode_3prime != Damage3PrimeMode::neutral;
        if (profile.ss_mode != (profile.mode_3prime == Damage3PrimeMode::ss_ct))
            throw std::invalid_argument("Inconsistent 3-prime channel and SS mode");
        if (!model_bin_path.empty() || !damage_json_path.empty()) {
            using Type = taph::SampleDamageProfile::LibraryType;
            if (forced_library_type != Type::UNKNOWN &&
                (!known_channel || profile.ss_mode != (forced_library_type == Type::SINGLE_STRANDED)))
                throw std::invalid_argument("Requested library type conflicts with saved model. Refit with --library-type.");
        }

        // SplitPolicy uses the gated amplitude ratio, distinct from the
        // co-occurrence fraction in the profile verdict. Its logit shifts
        // the score cutoff. LOW_ABUNDANCE uses a rank quota instead.
        taph::DamageEstimate pi_est;
        pi_est.point = profile.pi_point;
        pi_est.lo    = profile.pi_lo;
        pi_est.hi    = profile.pi_hi;
        pi_est.state = profile.pi_state;
        const taph::SplitPolicy pol = taph::split_policy(pi_est);

        const taph::LsdScoreTable table(make_lsd_classify_params(profile));
        const bool unresolved = !known_channel || !pol.splittable;
        const bool ranked = !unresolved && pol.state == taph::DamageConfidence::LOW_ABUNDANCE;
        float effective_threshold = std::numeric_limits<float>::infinity();
        uint64_t ties_left = 0;
        if (unresolved) {
            const std::string reason = known_channel ? "No usable split prior." : "Unknown library preparation.";
            if (!preview && !legacy_abstain && unresolved_path.empty())
                throw std::runtime_error(reason + " Supply --out-unresolved FILE "
                                         "or explicitly opt into --unresolved-as-undamaged.");
            log_info(reason + (legacy_abstain ? " Routing unresolved reads to --out-undamaged." :
                                               " Sample classifier abstained."));
        } else if (ranked) {
            // Terminal symbols bound the number of distinct scores. Retain
            // exact float keys and break cutoff ties stably in input order.
            if (split_threshold != 0)
                throw std::invalid_argument("--split-threshold conflicts with low-abundance rank selection");
            std::unordered_map<float, uint64_t> counts;
            uint64_t n_scan = 0;
            auto hr = make_fastq_reader(in_path);
            FastqRecord row;
            while (hr->read(row)) {
                const int len = static_cast<int>(row.seq.size());
                if (len < min_length || (max_length && len > max_length)) continue;
                ++counts[static_cast<float>(table.score(row.seq))];
                ++n_scan;
            }
            const auto target = static_cast<uint64_t>(pol.pi * n_scan);
            std::vector<std::pair<float, uint64_t>> ordered(counts.begin(), counts.end());
            std::sort(ordered.rbegin(), ordered.rend());
            ties_left = target;
            for (const auto& bin : ordered) {
                if (!ties_left) break;
                effective_threshold = bin.first;
                if (ties_left <= bin.second) break;
                ties_left -= bin.second;
            }
            std::ostringstream rank;
            rank << std::setprecision(std::numeric_limits<double>::max_digits10)
                 << "LOW_ABUNDANCE rank quota: " << target << " of " << n_scan
                 << " eligible reads (pi_point=" << profile.pi_point << ", policy_pi=" << pol.pi
                 << "). Cutoff ties follow input order.";
            log_info(rank.str());
        } else {
            effective_threshold = static_cast<float>(split_threshold - pol.log_prior_odds);
            std::ostringstream rule;
            rule << std::setprecision(std::numeric_limits<double>::max_digits10)
                 << "Select LLR >= " << effective_threshold << " (threshold=" << split_threshold
                 << ", log_prior_odds=" << pol.log_prior_odds
                 << ", pi_point=" << profile.pi_point << ", policy_pi=" << pol.pi;
            if (pol.state == taph::DamageConfidence::TRACE) rule << ", pi_state=TRACE";
            if (pol.state == taph::DamageConfidence::DETECTED) rule << ", pi_state=DETECTED";
            if (pol.state == taph::DamageConfidence::ANCIENT_CPG) rule << ", pi_state=ANCIENT_CPG";
            if (pol.pi_lo >= 0 && pol.pi_lo <= profile.pi_point && profile.pi_point <= pol.pi_hi)
                rule << ", model bounds=[" << pol.pi_lo << "," << pol.pi_hi << "]";
            rule << ")";
            log_info(rule.str());
        }
        if (!unresolved)
            log_info("Selection uses a sample model. Per-read probabilities and enrichment require independent calibration.");

        SSWitness ss;
        taph::ends::Fingerprint replay;
        const bool fallback = preview && unresolved && !preview->ss_blocked &&
            forced_library_type==taph::SampleDamageProfile::LibraryType::SINGLE_STRANDED;
        if(fallback)ss.fit(in_path);
        // --- Streaming classification pass ---
        profile_cli::PendingOutput damaged(out_damaged_path), undamaged(out_undamaged_path),
                                   unknown(unresolved_path), scores(score_path ? score_path : "");
        unsigned writer_threads = std::min(threads, 16u);
        auto is_gz = [](const std::string& p) {
            return output_wants_gzip(p);
        };

        std::unique_ptr<FastqWriter> writer_dam, writer_und, writer_unknown;
        std::unique_ptr<std::ofstream> score_dump;
        if (score_path) {
            score_dump = std::make_unique<std::ofstream>();
            score_dump->exceptions(std::ios::failbit | std::ios::badbit);
            score_dump->open(scores.path());
        }
        if (!unresolved_path.empty())
            writer_unknown = std::make_unique<FastqWriter>(
                unknown.path(), is_gz(unresolved_path), static_cast<int>(writer_threads), 1u << 20);
        if (!out_damaged_path.empty())
            writer_dam = std::make_unique<FastqWriter>(
                damaged.path(), is_gz(out_damaged_path), static_cast<int>(writer_threads), 1u << 20);
        if (!out_undamaged_path.empty())
            writer_und = std::make_unique<FastqWriter>(
                undamaged.path(), is_gz(out_undamaged_path), static_cast<int>(writer_threads), 1u << 20);

        auto t2 = std::chrono::steady_clock::now();
        auto reader = make_fastq_reader(in_path);
        FastqRecord rec;
        uint64_t n_total = 0, n_damaged = 0, n_undamaged = 0;

        // Optional audit stream compares the lookup table and scalar implementation.
        const auto dump_params = make_lsd_classify_params(profile);
        uint64_t n_unknown = 0;
        uint64_t n_len_filtered = 0;
        while (reader->read(rec)) {
            profile_cli::check_record(rec);
            ++n_total;
            if(fallback)replay.add(rec.seq,rec.qual);
            const int rl = (int)rec.seq.size();
            if (rl < min_length || (max_length > 0 && rl > max_length)) {
                if (preview) {
                    ++n_unknown;
                    if (writer_unknown) writer_unknown->write(rec);
                } else ++n_len_filtered;
                continue;
            }
            const float llr = known_channel && (pol.splittable || score_dump)
                ? static_cast<float>(table.score(rec.seq)) : 0.0f;
            if (score_dump) {
                *score_dump << rec.header << '\t';
                if (known_channel)
                    *score_dump << llr << '\t' << taph::lsd_llr_score(rec.seq, dump_params) << '\n';
                else
                    *score_dump << "NA\tNA\n";
            }
            if (unresolved) {
                if(fallback && ss.select(rec)){
                    ++n_damaged;
                    if(writer_dam)writer_dam->write(rec);
                    continue;
                }
                ++n_unknown;
                if (legacy_abstain) writer_und->write(rec);
                else if (writer_unknown) writer_unknown->write(rec);
                continue;
            }
            const bool at_cut = llr == effective_threshold;
            if (llr > effective_threshold || (at_cut && (!ranked || ties_left))) {
                if (ranked && at_cut) --ties_left;
                ++n_damaged;
                if (writer_dam) writer_dam->write(rec);
            } else {
                ++n_undamaged;
                if (writer_und) writer_und->write(rec);
            }
        }

        if(fallback)ss.check(replay);
        if (score_dump) score_dump->close();
        if (writer_unknown) writer_unknown->close();
        if (writer_dam) writer_dam->close();
        if (writer_und) writer_und->close();
        if (ties_left) throw std::runtime_error("Input changed during rank selection");
        scores.publish();
        damaged.publish();
        undamaged.publish();
        unknown.publish();
        if (preview) {
            const bool blocked=preview->ss_blocked;
            *preview = {n_damaged, n_undamaged, n_unknown};
            preview->ss_blocked=blocked && unresolved;
            preview->ss_capped=ss.capped;
            preview->fraction_unresolved = unresolved;
        }
        double t2s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t2).count();
        {
            char b[64]; std::snprintf(b, sizeof(b), "%.1f s", t2s);
            log_info("Phase timer: classification pass = " + std::string(b));
        }

        log_info("=== Split complete ===");
        log_info("Total reads: " + std::to_string(n_total));
        if (!preview && (min_length > 0 || max_length > 0))
            log_info("Length-filtered (dropped): " + std::to_string(n_len_filtered));
        // The short form retains length failures as unresolved. Named
        // outputs exclude them. Routing abstentions never changes the call.
        const auto denominator = n_total - n_len_filtered;
        auto report = [&](const char* label, uint64_t count) {
            std::ostringstream line;
            line << label << ": " << count;
            if (denominator)
                line << " (" << std::fixed << std::setprecision(1) << 100.0 * count / denominator
                     << (preview ? "% of input)" : "% of length-eligible reads)");
            log_info(line.str());
        };
        report("Selected", n_damaged);
        report("Remainder", n_undamaged);
        report("Unresolved", n_unknown);

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    shutdown_logger();
    return 0;
} catch (const std::exception& e) {
    std::cerr << "split: " << e.what() << "\n";
    return 1;
}

int split_main(int argc, char** argv) { return split_with_preview(argc, argv, nullptr); }
