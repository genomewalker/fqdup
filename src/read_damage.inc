// Input adapter for libtaph. No species, reference, read-name or
// alignment input. Never remove an ordinal when the estimator abstains.
#include "simple_split.hpp"
#include "taph/read_damage_io.hpp"
#include "taph/ct_recovery.hpp"
#include <fstream>
#include <iomanip>
#include <sstream>
#include <filesystem>
#include "read_damage_gzip.inc"
namespace {
using taph::ends::Terminal;
using Observations = taph::ends::Cache;
static_assert(Observations::version == 4, "fqdup read evidence requires libtaph model v4");
#include "ct_witness.inc"
#include "ct_context.inc"
#include "ct_inward.inc"
#include "ct_cache.inc"
#include "ct_group.inc"
Observations observe(const std::string &path, int threads, ct::Evaluation *extension = nullptr,
                     const Observations *replay = nullptr, CTContext *context = nullptr, bool cached = false,
                     CTInward *inward = nullptr) {
    CTQualities q;
    Store db;
    Observations result;
    taph::ends::Fingerprint fp;
    std::vector<uint16_t> low;
    auto input = make_fastq_reader(path);
    FastqRecord rec;
    Row row;
    while (input->read(rec)) {
        profile_cli::check_record(rec);
        fp.add(rec.seq, rec.qual);
        encode_fragment(rec.seq, row);
        db.append(row);
        if (extension) q.append(db, rec.qual);
        uint16_t mask = 0;
        if (!row.empty())
            for (unsigned p = 0; p < 12; ++p) {
                const unsigned j = p < 6 ? p : unsigned(row.size()) - 1 - (p - 6);
                const auto v = static_cast<unsigned char>(rec.qual[j]);
                if (v < 33 || v > 126)
                    throw std::runtime_error("invalid terminal Phred+33 quality");
                if (v < 53)
                    mask |= 1u << p;
            }
        low.push_back(mask);
    }
    input.reset();
    result.identity = fp.digest();
    const auto n = db.rows.size();
    if (!n)
        throw std::runtime_error("empty FASTQ");
    std::unique_ptr<std::atomic<U>[]> votes;
    if (!replay) {
        votes.reset(new std::atomic<U>[2 * n]);
        for (size_t i = 0; i < 2 * n; ++i)
            votes[i].store(0, std::memory_order_relaxed);
    }
    if (replay) replay->verify(fp);
    if (cached) {
        if (!replay || !context || !extension) throw std::logic_error("unexpected CT context replay");
        // The CT cache stores the original score, never the context adjustment.
        context->prepare(db, q, *extension, threads);
        return result;
    }
    if (extension) {
        const int m = adaptive_minimum(db);
        CTMatch best(n, m);
        if (db.eligible >= 2) {
            // Leave all v4 votes untouched by the extra comparisons. The
            // optional path also tests an empty end on a partly covered read.
            const bool grouped = n <= (size_t(1) << 26) && m <= 24;
            if (grouped && m <= 21) {
                ct_pass<2>(db,votes.get(),threads,m,{6,10},m-16,nullptr,best);
            } else {
                adaptive_pass(db, votes.get(), threads, m, 6, m - 16, nullptr, nullptr, &best);
                if (m <= 21)
                    adaptive_pass(db, votes.get(), threads, m, 10, m - 16, nullptr, nullptr, &best);
            }
            OpenSlots missing;
            if (!replay) {
                missing.resize(n);
                for (size_t i = 0; i < n; ++i)
                    if (db.get(2 * i).len && !votes[2 * i].load() && !votes[2 * i + 1].load())
                        missing.include(i);
            }
            const int window = std::max(1, m - 18);
            if (grouped) {
                ct_pass<2>(db,votes.get(),threads,m-2,{2,4},window,
                           replay ? nullptr : &missing,best);
                ct_pass<2>(db,nullptr,threads,m-2,{12,16},window,nullptr,best);
            } else {
                adaptive_pass(db, votes.get(), threads, m - 2, 4, window, nullptr,
                              replay ? nullptr : &missing, &best);
                for (int offset : {2, 12, 16})
                    adaptive_pass(db, nullptr, threads, m - 2, offset, window, nullptr, nullptr, &best);
            }
        }
        evaluate_ct(db, q, best, threads, *extension);
        if (inward) inward->refine(db, q, best, threads, *extension);
        if (context) context->prepare(db, q, *extension, threads);
        if (replay) return result;
    } else if (db.eligible >= 2) {
        const int m = adaptive_minimum(db);
        const bool grouped = n <= (size_t(1) << 26) && m <= 24;
        VotesOnly original{m};
        if (grouped && m <= 21)
            ct_pass<2>(db,votes.get(),threads,m,{6,10},m-16,nullptr,original);
        else
            adaptive_collect(db,votes.get(),threads);
        // Select candidates once, before looking at base identities.
        // Leave existing observations unchanged. A shorter anchor must
        // still pass the independent span and divergence checks. The
        // supplementary search holds out four terminal bases per end.
        OpenSlots missing;
        missing.resize(n);
        size_t empty = 0;
        for (size_t i = 0; i < n; ++i) {
            if (db.get(2 * i).len && !votes[2 * i].load() && !votes[2 * i + 1].load()) {
                missing.include(i);
                ++empty;
            }
        }
        if (empty > 0) {
            const int window = std::max(1,m-18);
            if (grouped)
                ct_pass<1>(db,votes.get(),threads,m-2,{4},window,&missing,original);
            else
                adaptive_pass(db,votes.get(),threads,m-2,4,window,nullptr,&missing);
        }
    }
    result.records.resize(n);
    parallel(n, threads, [&](size_t i) {
        if (!db.get(2 * i).len)
            return;
        Terminal x{0};
        for (U e = 0; e < 2; ++e) {
            U q = U(2 * i) + e;
            View r = db.get(q);
            const U v = votes[q].load(std::memory_order_relaxed);
            for (unsigned j = 0; j < 6; ++j) {
                unsigned p = 6 * e + j;
                unsigned w = (!v || ((v >> (22 + j)) & 1)) ? 4 : (v >> (2 * j)) & 3;
                x.set(p, r[j], (low[i] >> p) & 1 ? 5 : w);
            }
        }
        result.records[i] = x;
    });
    for (auto x : result.records)
        result.summary.add(x);
    return result;
}
namespace ends = taph::ends;
struct DamageOptions {
    std::string input, model, json, tsv, selected, remainder, unknown, scores;
    int threads = 1;
    unsigned channel = 0;
    double threshold = .80, max_risk = .20;
    bool ds = false, isal = false, libdeflate = false, given_threshold = false, given_risk = false;
    ct::Policy policy = ct::Policy::standard;
    bool contextual = false, inward = false, given_floor = false;
    double event_floor = .65;
    const char *name() const { return inward ? "inward" : contextual ? "context" : ct::name(policy); }
    double ct_threshold() const {
        if (inward) return event_floor;
        if (given_threshold || policy == ct::Policy::standard) return threshold;
        return policy == ct::Policy::sensitive ? .65 : .885;
    }
};
void damage_usage(bool split) {
    std::cout << "Usage: fqdup " << (split ? "split" : "profile")
              << " --read-damage -i FILE --library-type ds [options]\n\n"
                 "Experimental per-read evidence for merged, deduplicated DS reads.\n"
                 "For automatic scoring, use fqdup " << (split ? "split" : "profile") << " -i FILE.\n\n"
              << (split ?
                 "Required outputs:\n"
                 "  --out-supported FILE     Selected reads\n"
                 "  --out-remainder FILE     Lower-scoring reads\n"
                 "  --out-unresolved FILE    Reads without a decision\n\n"
                 "Split options:\n"
                 "  --channel NAME           CT (default), GT, CA, CG or AT\n"
                 "  --model-bin FILE         Reuse saved observations\n"
                 "  --ct-cache FILE          Reuse CT scores with --model-bin\n"
                 "  --gzip-writer NAME       auto (default), isal or libdeflate\n" :
                 "Profile outputs (choose at least one report or model):\n"
                 "  --model-bin-out FILE     Save observations for split\n"
                 "  --ct-cache-out FILE      Save CT scores with --model-bin-out\n")
              << "\nReports and scoring:\n"
                 "  --json FILE              Fit and counts by channel\n"
                 "  --per-read FILE          Evidence and decisions in TSV format\n"
                 "  -p, --threads N          Worker threads (default: 1)\n"
                 "  --ct-policy NAME         strict, witnessed, sensitive, context or inward\n"
                 "  --ct-min-event F         Minimum event score for inward only (0.65 to 1)\n"
                 "  --min-support F          Override the support threshold\n"
                 "  --max-risk F             Maximum risk for remainder (default: 0.20)\n\n"
                 "CT policies apply to CT only. Profile requires a report with a CT policy.\n"
                 "Context and inward set their own thresholds. The original model uses 0.80,\n"
                 "strict and witnessed use 0.885, and sensitive uses 0.65 by default.\n";
}
DamageOptions damage_options(bool split, int argc, char **argv, bool preview) {
    DamageOptions o;
    std::vector<std::string> seen;
    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--input")
            a = "-i";
        if (a == "--threads")
            a = "-p";
        if (a == "--out-damaged")
            a = "--out-supported";
        if (a == "--out-undamaged")
            a = "--out-remainder";
        if (std::find(seen.begin(), seen.end(), a) != seen.end())
            throw std::invalid_argument("duplicate option " + a);
        seen.push_back(a);
        if (++i >= argc || !*argv[i])
            throw std::invalid_argument("missing value for " + a);
        std::string v = argv[i];
        if (a == "-i")
            o.input = v;
        else if (a == "-p")
            o.threads = profile_cli::integer(v, 1, 1024);
        else if (a == "--library-type" && v == "ds")
            o.ds = true;
        else if (a == "--json")
            o.json = v;
        else if (a == "--per-read")
            o.tsv = v;
        else if (a == (split ? "--model-bin" : "--model-bin-out"))
            o.model = v;
        else if (a == (split ? "--ct-cache" : "--ct-cache-out"))
            o.scores = v;
        else if (split && a == "--out-supported")
            o.selected = v;
        else if (split && a == "--out-remainder")
            o.remainder = v;
        else if (split && a == "--out-unresolved")
            o.unknown = v;
        else if (a == "--ct-policy") {
            if (v == "strict") o.policy = ct::Policy::strict;
            else if (v == "witnessed") o.policy = ct::Policy::witnessed;
            else if (v == "sensitive") o.policy = ct::Policy::sensitive;
            else if (v == "context" || v == "inward") {
                o.inward = v == "inward";
                o.policy = ct::Policy::sensitive;
                o.contextual = true;
            } else throw std::invalid_argument("require --ct-policy strict, witnessed, sensitive, context or inward");
        } else if (a == "--ct-min-event") {
            o.event_floor = profile_cli::number(v);
            o.given_floor = true;
        } else if (a == "--min-support") {
            o.threshold = profile_cli::number(v);
            o.given_threshold = true;
        } else if (a == "--max-risk") {
            o.max_risk = profile_cli::number(v);
            o.given_risk = true;
        }
        else if (split && a == "--gzip-writer") {
            if (v != "auto" && v != "isal" && v != "libdeflate")
                throw std::invalid_argument("require --gzip-writer auto, isal or libdeflate");
            o.isal = v == "isal";
            o.libdeflate = v == "libdeflate";
#ifndef HAVE_LIBDEFLATE
            if (o.libdeflate)
                throw std::invalid_argument("libdeflate gzip writer unavailable in this build");
#endif
#ifndef HAVE_ISAL
            if (o.isal)
                throw std::invalid_argument("ISA-L gzip writer unavailable in this build");
#endif
        } else if (split && a == "--channel") {
            unsigned k = 0;
            while (k < ends::channels && v != ends::names[k])
                ++k;
            if (k == ends::channels)
                throw std::invalid_argument("unknown read damage channel");
            o.channel = k;
        } else
            throw std::invalid_argument("unsupported read damage option or value: " + a);
    }
    if (o.given_floor && (!o.inward || !(o.event_floor >= .65 && o.event_floor <= 1)))
        throw std::invalid_argument("--ct-min-event requires inward and a value in [0.65, 1]");
    if (o.policy != ct::Policy::standard) {
        if (o.contextual && (o.given_threshold || o.given_risk))
            throw std::invalid_argument(std::string("--ct-policy ") + o.name() + " rejects --min-support and --max-risk");
        if (split && o.channel != 0)
            throw std::invalid_argument("--ct-policy requires --channel CT");
        if (!preview && !split && o.tsv.empty() && o.json.empty())
            throw std::invalid_argument("--ct-policy requires a profile report. The binary cache stays v4.");
    } else if (!split && (o.given_threshold || o.given_risk)) {
        throw std::invalid_argument("profile cutoffs require --ct-policy");
    }
    ends::route({}, o.threshold, o.max_risk);
    if (o.policy != ct::Policy::standard)
        ends::route({}, o.ct_threshold(), o.max_risk);
    if (!o.ds || !std::filesystem::is_regular_file(o.input))
        throw std::invalid_argument("require --library-type ds and a regular merged FASTQ");
    if (split && (o.selected.empty() || o.remainder.empty() || o.unknown.empty()))
        throw std::invalid_argument("all three split output paths are required");
    if (!preview && !split && o.json.empty() && o.tsv.empty() && o.model.empty())
        throw std::invalid_argument("require a profile or model output");
    std::vector<std::string> inputs{o.input}, outputs{o.selected, o.remainder, o.unknown, o.json, o.tsv};
    if (!o.model.empty()) {
        if (split && !std::filesystem::is_regular_file(o.model))
            throw std::invalid_argument("require regular model file");
        (split ? inputs : outputs).push_back(o.model);
    }
    if (!o.scores.empty()) {
        if (o.model.empty() || o.policy == ct::Policy::standard)
            throw std::invalid_argument("CT cache requires --ct-policy and a v4 model path");
        if (split && !std::filesystem::is_regular_file(o.scores))
            throw std::invalid_argument("require regular CT cache file");
        (split ? inputs : outputs).push_back(o.scores);
    }
    profile_cli::check_paths(inputs, outputs);
    for (const auto &path : outputs)
        if (!path.empty() &&
            (path == "-" || (std::filesystem::exists(path) && !std::filesystem::is_regular_file(path))))
            throw std::invalid_argument("require regular output files");
    return o;
}
struct DamageTotals {
    uint64_t count[3]{}, tested = 0, hits = 0, eligible = 0, masked = 0;
    double supported = 0, event = 0;
    void add(const ends::ReadEvidence &r, ends::Route label) {
        ++count[static_cast<unsigned>(label)];
        if (!r.available)
            return;
        ++eligible;
        tested += r.tested;
        hits += r.hits;
        masked += r.masked;
        supported += r.supported;
        event += r.event;
    }
};
struct CTReport {
    ct::SelectionCounts selected;
    double threshold = .80;
    ct::Risk risk;
    CTContext context;
    std::unique_ptr<CTInward> inward;
    uint64_t flagged = 0, withheld_sparse = 0;
    bool cache_set = false, cache_loaded = false;
    void write(std::ostream &o, const ct::Evaluation &ev, const ends::Fit &v4, const DamageOptions &options) const {
        const auto &s = ev.summary;
        const auto &m = ev.model;
        o << "\"ct_recovery\":{\"policy\":\"" << options.name() << "\"";
        if (inward) {
            inward->report(o, ev);
            o << ",\"event_floor\":" << options.event_floor;
        }
        if (options.contextual) {
            o << ",\"withheld_sparse\":" << withheld_sparse;
            o << ",\"context\":{\"basis\":\"interior_ct_odds_v1\",\"from_fastq\":" << context.active()
              << ",\"flagged_model_only\":" << flagged << ",\"composition_conflict\":" << context.check.composition
              << ",\"reciprocal_conflict\":" << context.check.reciprocal
              << ",\"composition_ends_tested\":" << context.check.evaluated_ends
              << ",\"t_enrichment_without_c_loss\":"
              << (!context.check.evaluated_ends ? "null" : context.check.t_without_c_loss ? "true" : "false")
              << ",\"training_reads\":" << context.trained << ",\"rescored\":" << context.rescored
              << ",\"selected_without_partner\":" << selected.inferred_unpaired
              << ",\"unpaired_min_event\":" << (context.active() ? std::max(context.threshold, threshold) : threshold)
              << ",\"ticks_per_unit\":" << CTContext::ticks << ",\"budget_ticks\":" << context.budget
              << ",\"spent_ticks\":" << context.spent << "}";
        }
        o << ",\"applied\":" << ev.usable() << ",\"v4_supported\":" << v4.ch[0].active()
          << ",\"min_support\":" << threshold << ",\"positions_per_end\":" << ct::width
          << ",\"with_partner\":" << s.partnered << ",\"minimum_span\":" << s.minimum
          << ",\"opportunities\":" << m.opportunities << ",\"witnessed_sites\":" << m.hits
          << ",\"five_prime_hits\":" << s.end_hits[0] << ",\"three_prime_hits\":" << s.end_hits[1]
          << ",\"background\":" << m.noise << ",\"contrast\":" << m.z
          << ",\"control_errors\":" << s.control_errors << ",\"control_phred_expected\":" << s.control_phred
          << ",\"cooccurrence\":" << m.moment << ",\"mean_product\":" << m.expected
          << ",\"comparable_v4_calls\":" << risk.comparable << ",\"working_risk_percent\":" << risk.percent
          << ",\"working_risk_v4\":" << double(risk.original) / ct::Risk::bins
          << ",\"working_risk_spent\":" << double(risk.spent) / ct::Risk::bins
          << ",\"early_band\":" << m.early_band
          << ",\"decay_contrast\":" << m.slope << ",\"unpaired_gradient\":" << m.gradient
          // Preserve the combined direct count for existing consumers.
          << ",\"witness_selected\":" << selected.direct()+selected.fallback
          << ",\"model_only_selected\":" << selected.inferred()
          << ",\"selection_basis\":{\"witness_clear\":" << selected.clear
          << ",\"witness_other\":" << selected.other
          << ",\"inferred_with_partner\":" << selected.inferred_paired
          << ",\"inferred_without_partner\":" << selected.inferred_unpaired
          << ",\"v4_fallback\":" << selected.fallback << "}"
          << ",\"cache\":\"" << (cache_set ? "v4_and_ct_scores_v7" : "v4_observations_only")
          << "\",\"extension_recomputed_from_fastq\":" << (cache_loaded && !(inward && inward->attempted) ? "false" : "true")
          << "},\n  ";
    }
    void channel(std::ostream &o, const ct::Evaluation &ev, const DamageTotals &t) const {
        const auto &m = ev.model;
        o << "\n  \"CT\":{\"five_prime\":\"CT\",\"three_prime\":\"GA\",\"supported\":true,"
          << "\"positions_per_end\":" << ct::width << ",\"pooled\":true,\"amplitude\":" << m.amplitude
          << ",\"decay_length\":" << m.decay << ",\"high_rate_weight\":" << m.fraction
          << ",\"eligible\":" << t.eligible << ",\"observed_hits\":" << t.hits
          << ",\"tested_sites\":" << t.tested << ",\"masked_sites\":" << t.masked
          << ",\"selected\":" << t.count[0] << ",\"remainder\":" << t.count[1]
          << ",\"unresolved\":" << t.count[2] << ",\"mean_supported_score\":" << t.supported / t.eligible
          << ",\"mean_event_score\":" << t.event / t.eligible << ",\"rates\":[";
        for (unsigned j = 0; j < ct::width; ++j) {
            if (j) o << ",";
            o << m.rate[j] * m.fraction;
        }
        o << "]}";
    }
};
void report_damage(const std::string &path, const ends::Fit &fit, const DamageTotals *totals,
                   const DamageOptions &o, uint64_t identity, const ct::Evaluation &ev,
                   const CTReport &report, const fqdup::LibraryDecision* decision) {
    std::ofstream out;
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.open(path);
    out << std::setprecision(12) << std::boolalpha;
    if (o.policy != ct::Policy::standard) {
        out << "{\n  \"format\":\"libtaph.read_damage.ct1\",\"library\":\"ds\",";
        report.write(out, ev, fit, o);
    } else {
        out << "{\n  \"format\":\"libtaph.read_damage.v4\",\"library\":\"ds\",";
    }
    if (decision) {
        const auto& counts = totals[0].count;
        decision->write(out, counts[2] && !counts[0] && !counts[1]);
        out << ",";
    }
    out
        << "\"ordered_input\":\"" << std::hex << identity << std::dec << "\",\n"
        << "  \"records\":" << fit.n << ",\"eligible\":" << fit.eligible
        << ",\"with_partner\":" << fit.with_partner << ",\"positions_per_end\":" << ends::width
        << ",\"min_support\":" << o.threshold << ",\"max_risk\":" << o.max_risk << ",\"channels\":{";
    for (unsigned k = 0; k < ends::channels; ++k) {
        const auto &c = fit.ch[k];
        const auto &t = totals[k];
        if (k == 0 && ev.usable()) { report.channel(out, ev, t); continue; }
        if (k)
            out << ",";
        out << "\n  \"" << ends::names[k] << "\":{\"five_prime\":\"" << ends::names[k]
            << "\",\"three_prime\":\"" << ends::complements[k] << "\",\"supported\":" << c.active()
            << ",\"contrast\":" << c.joint << ",\"unpaired_gradient\":" << c.gradient
            << ",\"used_unpaired_gradient\":" << c.extra_gradient << ",\"pairs\":" << c.pairs
            << ",\"covariance_signal\":" << c.signal
            << ",\"variable_rate\":" << (c.active() && c.fraction < 1) << ",\"high_rate_weight\":";
        if (c.active() && c.fraction < 1)
            out << c.fraction;
        else
            out << "null";
        out << ",\"eligible\":" << t.eligible << ",\"observed_hits\":" << t.hits
            << ",\"tested_sites\":" << t.tested << ",\"masked_sites\":" << t.masked
            << ",\"selected\":" << t.count[0] << ",\"remainder\":" << t.count[1]
            << ",\"unresolved\":" << t.count[2] << ",\"mean_supported_score\":";
        if (t.eligible)
            out << t.supported / t.eligible;
        else
            out << "null";
        out << ",\"mean_event_score\":";
        if (t.eligible)
            out << t.event / t.eligible;
        else
            out << "null";
        out << ",\"ends\":[";
        for (unsigned e = 0; e < 2; ++e) {
            if (e)
                out << ",";
            const auto &s = c.side[e];
            out << "{\"supported\":" << s.supported << ",\"contrast\":" << s.z
                << ",\"decay_contrast\":" << s.shape << ",\"opportunities\":" << s.usable
                << ",\"hits\":" << s.hits << ",\"expected_noise\":" << s.background << ",\"amplitude\":";
            if (s.supported)
                out << s.amplitude;
            else
                out << "null";
            out << ",\"counting_se\":";
            if (s.supported)
                out << s.se;
            else
                out << "null";
            out << ",\"decay_length\":";
            if (s.supported)
                out << s.tau;
            else
                out << "null";
            out << ",\"rates\":[";
            for (unsigned j = 0; j < ends::width; ++j) {
                if (j)
                    out << ",";
                if (s.supported)
                    out << c.rate[e * ends::width + j];
                else
                    out << "null";
            }
            out << "]}";
        }
        out << "]}";
    }
    out << "\n}}\n";
    out.close();
}
} // namespace
int read_damage_with_preview(bool split, int argc, char **argv, fqdup::SplitPreview* preview,
                             const fqdup::LibraryDecision* decision) try {
    if (argc == 3 && (std::string(argv[2]) == "--help" || std::string(argv[2]) == "-h")) {
        damage_usage(split);
        return 0;
    }
    auto o = damage_options(split, argc, argv, preview != nullptr);
    bool replay = split && !o.model.empty();
    ct::Evaluation extension;
    ct::Evaluation *want = o.policy == ct::Policy::standard ? nullptr : &extension;
    CTReport report;
    if (o.inward) report.inward = std::make_unique<CTInward>();
    auto *context = o.contextual ? &report.context : nullptr;
    auto data = replay ? Observations::load(o.model) :
        observe(o.input, o.threads, want, nullptr, context, false, report.inward.get());
    report.cache_set = !o.scores.empty();
    report.cache_loaded = replay && report.cache_set;
    if (report.cache_loaded) {
        ct_cache::load(o.scores, data, extension);
        // A CT cache contains only the ordinary fit. Build the alternative
        // from the ordered FASTQ if the original fit needs a second look.
        if (o.inward && CTInward::needed(extension))
            observe(o.input, o.threads, want, &data, context, false, report.inward.get());
        else if (context && extension.usable())
            observe(o.input, o.threads, want, &data, context, true);
    } else if (replay && want) {
        observe(o.input, o.threads, want, &data, context, false, report.inward.get());
    }
    report.threshold = extension.usable() ? o.ct_threshold() : o.threshold;
    const auto fit = ends::estimate(data.summary, data.records);
    if (o.policy == ct::Policy::strict && extension.usable() && fit.ch[0].active()) {
        // The old decision is made on exactly the original v4 evidence.
        for (size_t i = 0; i < data.records.size(); ++i) {
            const float s = extension.scores[i].witness;
            if (s > 0) {
                const auto old = ends::predict(fit, 0, data.records[i]);
                report.risk.add(s, old.supported >= o.threshold);
            }
        }
        report.risk.finish(o.threshold, extension.summary.control_phred, extension.summary.control_errors);
        report.threshold = report.risk.threshold;
    }
    profile_cli::PendingOutput json(o.json), tsv(o.tsv), model(split ? "" : o.model), selected(o.selected),
        remainder(o.remainder), unknown(o.unknown), scores(split ? "" : o.scores);
    std::unique_ptr<FastqWriter> writer[3];
#if defined(HAVE_ISAL) || defined(HAVE_LIBDEFLATE)
    std::unique_ptr<DamageGzip> gzip;
#endif
    std::unique_ptr<FastqReaderBase> input;
    if (split) {
        input = make_fastq_reader(o.input);
        unsigned nt = std::min(16, o.threads);
        auto open = [&](unsigned i, auto &out) {
#if defined(HAVE_ISAL) || defined(HAVE_LIBDEFLATE)
            if ((o.isal || o.libdeflate) && output_wants_gzip(out.path())) {
                if (!gzip) gzip = std::make_unique<DamageGzip>(o.threads,o.libdeflate);
                gzip->open(i, out.path());
                return;
            }
#endif
            writer[i] =
                std::make_unique<FastqWriter>(out.path(), output_wants_gzip(out.path()), nt, 1u << 20);
        };
        open(0, selected);
        open(1, remainder);
        open(2, unknown);
    }
    std::ofstream per;
    if (!o.tsv.empty()) {
        per.exceptions(std::ios::badbit | std::ios::failbit);
        per.open(tsv.path());
        per << std::setprecision(9) << "ordinal";
        for (auto name : ends::names)
            for (auto field : {"support", "event", "high_rate", "hits", "tested", "masked", "route"})
                per << '\t' << name << '_' << field;
        if (want) per << "\tCT_basis\tCT_clear_hits\tCT_partner_sites";
        per << '\n';
    }
    DamageTotals totals[ends::channels]{};
    FastqRecord rec;
    ends::Fingerprint digest;
    const char *labels[] = {"selected", "remainder", "unresolved"};
    for (size_t i = 0; i < data.records.size(); ++i) {
        if (split) {
            if (!input->read(rec))
                throw std::runtime_error("input shorter than read damage model");
            profile_cli::check_record(rec);
            digest.add(rec.seq, rec.qual);
        }
        const char *basis = "none";
        if (per.is_open())
            per << (i + 1);
        for (unsigned k = 0; k < ends::channels; ++k) {
            const bool extra = k == 0 && extension.usable();
            auto r = extra ? ct::evidence(extension.scores[i], data.records[i].valid())
                           : ends::predict(fit, k, data.records[i]);
            double cutoff = report.threshold;
            const bool isolated = extra && r.available && !extension.scores[i].partner_sites;
            if (isolated && context && context->active()) {
                const auto &p = context->posterior[i];
                r.event = p.event;
                r.regime = p.regime;
                cutoff = std::max(cutoff, context->threshold);
            }
            auto call = extra ? ct::route(o.policy, r, extension.scores[i], fit.ch[0].active(),
                                                cutoff, o.max_risk)
                                    : ends::route(r, o.threshold, o.max_risk);
            // Context alone cannot certify a site when a majority of
            // eligible reads have no overlap. Preserve abstention.
            if (extra && o.contextual && !o.inward && call == ends::Route::selected &&
                r.supported < report.threshold && fit.with_partner < fit.eligible - fit.with_partner) {
                call = ends::Route::unresolved;
                ++report.withheld_sparse;
            }
            if (k == 0 && call == ends::Route::selected && o.policy != ct::Policy::standard) {
                const bool model_only = extra && r.supported < report.threshold;
                basis = report.selected.add(extra ? &extension.scores[i] : nullptr, model_only);
                if (model_only && context && context->check.hold()) ++report.flagged;
            }
            const auto index = static_cast<unsigned>(call);
            totals[k].add(r, call);
            if (split && k == o.channel) {
#if defined(HAVE_ISAL) || defined(HAVE_LIBDEFLATE)
                if (!writer[index])
                    gzip->write(index, rec);
                else
#endif
                    writer[index]->write(rec);
            }
            if (per.is_open()) {
                if (r.available) {
                    per << '\t' << r.supported << '\t' << r.event << '\t';
                    if ((extra ? extension.model.fraction : fit.ch[k].fraction) < 1)
                        per << r.regime;
                    else
                        per << "NA";
                    per << '\t' << r.hits << '\t' << r.tested << '\t' << r.masked;
                } else
                    per << "\tNA\tNA\tNA\tNA\tNA\tNA";
                per << '\t' << labels[index];
            }
        }
        if (per.is_open()) {
            if (want) {
                per << '\t' << basis << '\t';
                if (extension.usable() && data.records[i].valid())
                    per << unsigned(extension.scores[i].clear_hits) << '\t' << unsigned(extension.scores[i].partner_sites);
                else per << "NA\tNA";
            }
            per << '\n';
        }
    }
    if (split) {
        if (input->read(rec))
            throw std::runtime_error("input longer than read damage model");
        data.verify(digest);
        for (auto &w : writer)
            if (w) w->close();
#if defined(HAVE_ISAL) || defined(HAVE_LIBDEFLATE)
        if (gzip) gzip->close();
#endif
    }
    if (per.is_open())
        per.close();
    if (!split && !o.model.empty())
        data.save(model.path());
    if (!split && report.cache_set)
        ct_cache::save(scores.path(), data, report.inward && report.inward->accepted ?
                       report.inward->alternate : extension);
    if (want && report.selected.total() != totals[0].count[0])
        throw std::logic_error("inconsistent CT selection counts");
    if (!o.json.empty())
        report_damage(json.path(), fit, totals, o, data.identity, extension, report, decision);
    if (split) {
        selected.publish();
        remainder.publish();
        unknown.publish();
    }
    if (!split) {
        model.publish();
        if (report.cache_set) scores.publish();
    }
    json.publish();
    tsv.publish();
    if (preview) {
        const auto& t = totals[0];
        *preview = {t.count[0], t.count[1], t.count[2], report.selected.direct(), report.selected.inferred(),
                    report.flagged, report.context.check.composition, report.context.check.reciprocal,
                    report.selected.clear, report.selected.inferred_unpaired, report.selected.fallback,
                    extension.usable(), report.context.check.t_without_c_loss};
        return 0;
    }
    std::cerr << "[libtaph] read-damage records=" << fit.n << " eligible=" << fit.eligible
              << " with_partner=" << fit.with_partner << " replay=" << replay;
    if (want) {
        std::cerr << " ct_policy=" << o.name() << " ct_extension=" << extension.usable()
                  << " ct_cutoff=" << report.threshold << " ct_model_only=" << report.selected.inferred() << " cache=v4";
        if (!split && !o.model.empty())
            std::cerr << " (repeat --ct-policy on split)";
    }
    if (split)
        std::cerr << " channel=" << ends::names[o.channel] << " supported=" << totals[o.channel].count[0]
                  << " remainder=" << totals[o.channel].count[1]
                  << " unresolved=" << totals[o.channel].count[2];
    std::cerr << '\n';
    return 0;
} catch (const std::exception &e) {
    std::cerr << "Error: " << e.what() << '\n';
    std::cerr << "See 'fqdup " << (split ? "split" : "profile") << " --read-damage --help'.\n";
    return 1;
}

int read_damage_main(bool split, int argc, char** argv) { return read_damage_with_preview(split, argc, argv, nullptr); }
