// fqdup split — classify reads as damaged/undamaged without deduplication.
// Runs damage profile estimation (Pass 0), builds the LLR split model,
// then streams the input once routing each read to --out-damaged or --out-undamaged.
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

    enum class SplitModelMode { Auto, Bulk, Empirical } split_model_mode = SplitModelMode::Auto;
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
        else if (a == "--split-model" && i+1 < argc) {
            std::string m = argv[++i];
            if      (m == "auto")      split_model_mode = SplitModelMode::Auto;
            else if (m == "bulk")      split_model_mode = SplitModelMode::Bulk;
            else if (m == "empirical") split_model_mode = SplitModelMode::Empirical;
            else { std::cerr << "Error: unknown --split-model '" << m << "'\n"; return 1; }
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
    if (!out_damaged_path.empty())   log_info("Output (damaged):   " + out_damaged_path);
    if (!out_undamaged_path.empty()) log_info("Output (undamaged): " + out_undamaged_path);
    if (damage_deam_max_reads > 0)
        log_info("Damage scan: first " + std::to_string(damage_deam_max_reads) + " reads");

    try {
        DamageSplitModel split_model;
        DamageProfile    profile;
        bool             have_full_model = false;   // Tier 0: scorer fully loaded, skip LSD build
        std::vector<uint64_t> prebuilt_hist;        // Tier 2 only: reuse Pass-0 histogram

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
            // --- Tier 0: reuse the FULL split model (zero estimation) ---
            int64_t model_n = -1; std::string model_digest;
            if (!fqdup_model_io::read_split_model_bin(model_bin_path, split_model, model_n, model_digest)) {
                std::cerr << "Error: bad/incompatible --model-bin (regenerate with fqdup profile v3 format): " << model_bin_path << "\n";
                return 1;
            }
            if (!guard_digest(model_digest, "--model-bin")) return 1;
            profile = split_model.fallback;
            have_full_model = true;
            std::ostringstream reuse;
            reuse << "Reusing full split model from " << model_bin_path
                  << " (" << split_model.bins.size() << " bins, pi=" << std::fixed
                  << std::setprecision(3) << profile.pi_point
                  << " pi_state=" << static_cast<int>(profile.pi_state)
                  << ") — no Pass-0, no LSD scan.";
            log_info(reuse.str());
        } else if (!damage_json_path.empty()) {
            // --- Tier 1: scalar model from JSON; one LSD pass builds the bins ---
            int64_t model_n = -1; std::string model_digest;
            if (!fqdup_model_io::load_damage_model_json(damage_json_path, profile, model_n, model_digest)) {
                std::cerr << "Error: cannot read --damage-json " << damage_json_path << "\n";
                return 1;
            }
            if (!guard_digest(model_digest, "--damage-json")) return 1;
            log_info("Loaded scalar damage model from " + damage_json_path +
                     " (skips Pass-0).");
        } else {
            // --- Tier 2: self-estimate (Pass-0 + adaptive escalation) ---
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
            prebuilt_hist = std::move(est.lsd_hist);
        }

        // score() uses the fitted classifier. Only an explicit empirical
        // request needs the legacy per-bin diagnostics.
        if (!have_full_model) {
            LengthStratifiedDamageProfile lsd_data;
            const bool run_empirical = split_model_mode == SplitModelMode::Empirical;
            if (run_empirical) {
                auto t1 = std::chrono::steady_clock::now();
                const std::vector<uint64_t>* hist_ptr =
                    prebuilt_hist.empty() ? nullptr : &prebuilt_hist;
                lsd_data = estimate_damage_split_model(in_path, profile, hist_ptr);
                char b[64]; std::snprintf(b, sizeof(b), "%.1f s",
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count());
                log_info("Phase timer: length-stratified LLR model = " +
                    std::string(b) + " (" + std::to_string(lsd_data.bins.size()) + " bins)");
            } else {
                log_info("Split model: fitted classifier (no bin scan)");
            }
            split_model = DamageSplitModel::build(lsd_data, profile);
        }

        // Posterior-weighted threshold from the VALIDATED reference-free pi (libtaph SplitPolicy):
        // posterior ≥ 0.5 ↔ llr ≥ −log(pi/(1−pi)), so the base cut shifts by the prior log-odds and
        // low-pi libraries aren't flooded with reads that barely cross llr=0. The pi here is the gated
        // estimate (recovery-aware for diluted samples, ss-correct), NOT the old d_max/d_anc proxy.
        // State gates behaviour: ABSTAIN/BELOW_FLOOR (blanks, no identifiable damaged stratum) ⇒ no
        // damaged calls. Require an explicit destination for unresolved reads.
        if ((!model_bin_path.empty() || !damage_json_path.empty()) &&
            forced_library_type != taph::SampleDamageProfile::LibraryType::UNKNOWN &&
            profile.ss_mode != (forced_library_type == taph::SampleDamageProfile::LibraryType::SINGLE_STRANDED))
            throw std::invalid_argument("Requested library type conflicts with saved model");
        taph::DamageEstimate pi_est;
        pi_est.point = profile.pi_point;
        pi_est.lo    = profile.pi_lo;
        pi_est.hi    = profile.pi_hi;
        pi_est.state = profile.pi_state;
        const taph::SplitPolicy pol = taph::split_policy(pi_est);

        const taph::LsdScoreTable table(make_lsd_classify_params(profile));
        const bool ranked = pol.splittable && pol.state == taph::DamageConfidence::LOW_ABUNDANCE;
        const bool unresolved = !pol.splittable && !legacy_abstain;
        float effective_threshold = std::numeric_limits<float>::infinity();
        uint64_t ties_left = 0;
        if (!pol.splittable) {
            if (!preview && unresolved && unresolved_path.empty())
                throw std::runtime_error("Unresolved damage fraction. Supply --out-unresolved FILE "
                                         "or explicitly opt into --unresolved-as-undamaged.");
            log_info(unresolved ? "UNRESOLVED: writing eligible reads to unresolved output."
                                : "UNRESOLVED: using explicit undamaged fallback.");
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
            log_info("LOW_ABUNDANCE: selecting " + std::to_string(target) +
                     " reads by score, cutoff ties in input order.");
        } else {
            effective_threshold = static_cast<float>(split_threshold - pol.log_prior_odds);
            char b[160];
            std::snprintf(b, sizeof(b),
                "%.4f  (pi=%.4f [%.4f,%.4f]  log_prior_odds=%.4f)",
                effective_threshold, pol.pi, pol.pi_lo, pol.pi_hi, pol.log_prior_odds);
            log_info("Identified fraction -> posterior-threshold split: " + std::string(b));
            log_info("NOTE: split is pi-calibrated ENRICHMENT, not a pure partition "
                     "(reference-free per-read separation is weak; measure it per-run "
                     "with FQDUP_SPLIT_SCORES).");
        }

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
            const float llr = (pol.splittable || score_dump)
                ? static_cast<float>(table.score(rec.seq)) : 0.0f;
            if (score_dump)
                (*score_dump) << rec.header << '\t' << llr << '\t'
                              << taph::lsd_llr_score(rec.seq, dump_params) << '\n';
            if (unresolved) {
                if(fallback && ss.select(rec)){
                    ++n_damaged;
                    if(writer_dam)writer_dam->write(rec);
                    continue;
                }
                ++n_unknown;
                if (writer_unknown) writer_unknown->write(rec);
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
            preview->ss_blocked=blocked;
            preview->ss_capped=ss.capped;
            preview->fraction_unresolved = unresolved;
        }
        const auto eligible = n_total - n_len_filtered;
        log_info("Unresolved: " + std::to_string(n_unknown));
        double t2s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t2).count();
        {
            char b[64]; std::snprintf(b, sizeof(b), "%.1f s", t2s);
            log_info("Phase timer: classification pass = " + std::string(b));
        }

        log_info("=== Split complete ===");
        log_info("Total reads: " + std::to_string(n_total));
        if (min_length > 0 || max_length > 0)
            log_info("Length-filtered (dropped): " + std::to_string(n_len_filtered));
        log_info("Damaged:     " + std::to_string(n_damaged) +
                 " (" + [&]{ char b[16]; std::snprintf(b,sizeof(b),"%.1f%%",
                     eligible ? 100.0*n_damaged/eligible : 0.0); return std::string(b); }() + ")");
        log_info("Undamaged:   " + std::to_string(n_undamaged) +
                 " (" + [&]{ char b[16]; std::snprintf(b,sizeof(b),"%.1f%%",
                     eligible ? 100.0*n_undamaged/eligible : 0.0); return std::string(b); }() + ")");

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
