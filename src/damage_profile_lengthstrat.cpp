// Split model: estimate_damage_split_model and DamageSplitModel (estimate_damage_by_length is in libtaph).
// damage_profile.cpp
// estimate_damage() — deamination + QC full pipeline damage estimation.
// Called by both 'derep' (Pass 0) and 'extend' (Pass 0).

#include "fqdup/split_diagnostic.hpp"
#include "fqdup/damage_profile.hpp"
#include "fqdup/fastq_common.hpp"

#include "taph/frame_selector_decl.hpp"
#include "taph/length_gc_joint_mixture.hpp"
#include "taph/length_stratified_profile.hpp"
#include "taph/library_interpretation.hpp"
#include "taph/log_length_gmm.hpp"
// taph/sample_damage_profile.hpp is included transitively via damage_profile.hpp

#include <algorithm>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <functional>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

static constexpr double MIN_COV_DP = 100.0;

// ---- estimate_damage_split_model -------------------------------------------
// Stripped accumulation pass: only T/TC counts at N_POS positions per bin,
// classified by precomputed additive LLR (no log() in the read loop).

DamageSplitModel estimate_damage_split_model(
    const std::string& path,
    const DamageProfile& bulk,
    const std::vector<uint64_t>* prebuilt_hist,
    int n_workers, int min_length, int max_length)
{
    DamageSplitModel out;
    out.fallback = bulk;

    const double log_min = std::log(static_cast<double>(LSD_L_MIN));
    const double log_max = std::log(static_cast<double>(LSD_L_MAX + 1));
    const double step    = (log_max - log_min) / static_cast<double>(LSD_HIST_BINS);

    // ---- Pass 1: histogram (skipped when prebuilt_hist supplied) ----
    std::vector<uint64_t> hist;
    int64_t reads_scanned = 0;
    if (prebuilt_hist) {
        hist = *prebuilt_hist;
        for (auto c : hist) reads_scanned += static_cast<int64_t>(c);
    } else {
        hist.assign(LSD_HIST_BINS, 0);
        auto reader = make_fastq_reader(path, static_cast<size_t>(std::max(1, n_workers)));  // parallel inflate
        FastqRecord rec;
        while (reader->read(rec)) {
            if (static_cast<int>(rec.seq.size()) < min_length ||
                (max_length && static_cast<int>(rec.seq.size()) > max_length)) continue;
            int L = static_cast<int>(rec.seq.size());
            if (L < LSD_L_MIN || L > LSD_L_MAX) continue;
            double lx = std::log(static_cast<double>(L));
            int bi = std::clamp(static_cast<int>((lx - log_min) / step), 0, LSD_HIST_BINS - 1);
            ++hist[bi];
            ++reads_scanned;
        }
    }

    // ---- pick edges via GMM (same logic as estimate_damage_by_length AUTO) ----
    taph::LogLengthGmmResult gr = taph::detect_log_length_gmm_edges(
        hist, log_min, log_max, LSD_L_MIN, LSD_L_MAX,
        static_cast<int>(taph::LengthBinStats::MAX_BINS));
    const auto& edges = gr.edges;
    const std::string method = edges.empty() ? "auto_gmm_single" : "auto_gmm";
    const int n_bins = 1 + static_cast<int>(edges.size());

    // ---- Precompute additive LLR classifier coefficients ----
    // log-ratio for observing T(hit=1) or C(hit=0) at each terminal position.
    // Classification: sum over positions; >0 → ancient.
    constexpr int CLASS_POS = 5;
    constexpr double EPS    = 1e-10;
    const bool   ss       = bulk.enabled && bulk.ss_mode;
    const double d_anc    = bulk.enabled
        ? (bulk.mixture_converged && bulk.mixture_d_damaged > 0.01
           ? bulk.mixture_d_damaged
           : std::max(bulk.d_max_5prime, bulk.d_max_3prime))
        : 0.0;
    const double lam5     = bulk.enabled ? bulk.lambda_5prime  : 0.3;
    const double lam3     = bulk.enabled ? bulk.lambda_3prime  : 0.3;
    const double bg5      = bulk.enabled ? bulk.bg_5_tc        : 0.5;
    const double bg3      = bulk.enabled ? bulk.bg_3_channel   : 0.5;

    double coeff5_T[CLASS_POS]{}, coeff5_C[CLASS_POS]{};
    double coeff3_T[CLASS_POS]{}, coeff3_C[CLASS_POS]{};
    for (int p = 0; p < CLASS_POS; ++p) {
        double p_anc5 = std::clamp(bg5 + d_anc * std::exp(-lam5 * p) * (1.0 - bg5), EPS, 1.0 - EPS);
        double p_mod5 = std::clamp(bg5, EPS, 1.0 - EPS);
        coeff5_T[p] = std::log(p_anc5) - std::log(p_mod5);
        coeff5_C[p] = std::log(1.0 - p_anc5) - std::log(1.0 - p_mod5);
        double p_anc3 = std::clamp(bg3 + d_anc * std::exp(-lam3 * p) * (1.0 - bg3), EPS, 1.0 - EPS);
        double p_mod3 = std::clamp(bg3, EPS, 1.0 - EPS);
        coeff3_T[p] = std::log(p_anc3) - std::log(p_mod3);
        coeff3_C[p] = std::log(1.0 - p_anc3) - std::log(1.0 - p_mod3);
    }

    // ---- Stripped per-bin accumulator ----
    struct SplitBinAccum {
        int64_t n_dam = 0, n_und = 0;
        // all reads (bulk T/(T+C)) and damaged-class only
        std::array<int64_t, LengthBinDamageProfile::N_POS> all5_t{}, all5_tc{};
        std::array<int64_t, LengthBinDamageProfile::N_POS> dam5_t{}, dam5_tc{};
        std::array<int64_t, LengthBinDamageProfile::N_POS> all3_t{}, all3_tc{};
        std::array<int64_t, LengthBinDamageProfile::N_POS> dam3_t{}, dam3_tc{};
    };

    auto bin_of = [&](int L) {
        int k = 0;
        while (k < static_cast<int>(edges.size()) && L >= edges[k]) ++k;
        return k;
    };

    if (n_workers < 1) n_workers = 1;
    if (n_workers > 8) n_workers = 8;
    constexpr int BATCH = 4096;

    struct Queue {
        std::mutex              mtx;
        std::condition_variable cv_fill, cv_drain;
        std::vector<std::vector<std::string>> q;
        bool done = false;
        int  cap;
        explicit Queue(int c) : cap(c) {}
    } queue(n_workers * 2);

    std::vector<std::vector<SplitBinAccum>> wacc(n_workers);
    for (auto& v : wacc) v.assign(n_bins, {});

    std::vector<std::thread> workers;
    workers.reserve(n_workers);
    for (int t = 0; t < n_workers; ++t) {
        workers.emplace_back([&, t] {
            std::vector<std::string> batch;
            for (;;) {
                {
                    std::unique_lock<std::mutex> lk(queue.mtx);
                    queue.cv_fill.wait(lk, [&]{ return !queue.q.empty() || queue.done; });
                    if (queue.q.empty()) break;
                    batch = std::move(queue.q.back());
                    queue.q.pop_back();
                    queue.cv_drain.notify_one();
                }
                for (const auto& seq : batch) {
                    int L = static_cast<int>(seq.size());
                    if (L < LSD_L_MIN) continue;
                    int Lb = std::min(L, LSD_L_MAX);
                    int b  = bin_of(Lb);
                    if (b < 0 || b >= n_bins) continue;
                    auto& acc = wacc[t][b];

                    // classify: additive LLR, no transcendentals.
                    // ds classifies on 5' only; the 3' G->A enrichment is then measured against
                    // this class. Classifying on 3' as well would make the 3' lod self-referential.
                    double llr = 0.0;
                    int np5 = std::min(CLASS_POS, L);
                    for (int p = 0; p < np5; ++p) {
                        char c = seq[p];
                        if      (c == 'T' || c == 't') llr += coeff5_T[p];
                        else if (c == 'C' || c == 'c') llr += coeff5_C[p];
                    }
                    if (ss) {
                        int np3 = std::min(CLASS_POS, L);
                        for (int p = 0; p < np3; ++p) {
                            char c = seq[L - 1 - p];
                            if      (c == 'T' || c == 't') llr += coeff3_T[p];
                            else if (c == 'C' || c == 'c') llr += coeff3_C[p];
                        }
                    }
                    const bool anc = (llr > 0.0);
                    if (anc) ++acc.n_dam; else ++acc.n_und;

                    // accumulate T/(T+C) at 5' positions
                    int np = std::min<int>(LengthBinDamageProfile::N_POS, L);
                    for (int p = 0; p < np; ++p) {
                        char c = seq[p];
                        bool is_t = (c == 'T' || c == 't');
                        bool is_c = (c == 'C' || c == 'c');
                        if (is_t || is_c) {
                            if (is_t) ++acc.all5_t[p];
                            ++acc.all5_tc[p];
                            if (anc) {
                                if (is_t) ++acc.dam5_t[p];
                                ++acc.dam5_tc[p];
                            }
                        }
                    }
                    // accumulate 3' positions (SS: T/(T+C), DS: A/(A+G))
                    if (ss) {
                        for (int p = 0; p < np; ++p) {
                            char c = seq[L - 1 - p];
                            bool is_t = (c == 'T' || c == 't');
                            bool is_c = (c == 'C' || c == 'c');
                            if (is_t || is_c) {
                                if (is_t) ++acc.all3_t[p];
                                ++acc.all3_tc[p];
                                if (anc) {
                                    if (is_t) ++acc.dam3_t[p];
                                    ++acc.dam3_tc[p];
                                }
                            }
                        }
                    } else {
                        for (int p = 0; p < np; ++p) {
                            char c = seq[L - 1 - p];
                            bool is_a = (c == 'A' || c == 'a');
                            bool is_g = (c == 'G' || c == 'g');
                            if (is_a || is_g) {
                                if (is_a) ++acc.all3_t[p];
                                ++acc.all3_tc[p];
                                if (anc) {
                                    if (is_a) ++acc.dam3_t[p];
                                    ++acc.dam3_tc[p];
                                }
                            }
                        }
                    }
                }
            }
        });
    }

    {
        auto reader = make_fastq_reader(path, static_cast<size_t>(std::max(1, n_workers)));  // parallel inflate
        FastqRecord rec;
        std::vector<std::string> batch;
        batch.reserve(BATCH);
        while (reader->read(rec)) {
            if (static_cast<int>(rec.seq.size()) < min_length ||
                (max_length && static_cast<int>(rec.seq.size()) > max_length)) continue;
            batch.push_back(std::move(rec.seq));
            if (static_cast<int>(batch.size()) == BATCH) {
                std::unique_lock<std::mutex> lk(queue.mtx);
                queue.cv_drain.wait(lk, [&]{ return static_cast<int>(queue.q.size()) < queue.cap; });
                queue.q.push_back(std::move(batch));
                queue.cv_fill.notify_one();
                batch.clear();
                batch.reserve(BATCH);
            }
        }
        if (!batch.empty()) {
            std::unique_lock<std::mutex> lk(queue.mtx);
            queue.cv_drain.wait(lk, [&]{ return static_cast<int>(queue.q.size()) < queue.cap; });
            queue.q.push_back(std::move(batch));
            queue.cv_fill.notify_one();
        }
        {
            std::unique_lock<std::mutex> lk(queue.mtx);
            queue.done = true;
            queue.cv_fill.notify_all();
        }
    }
    for (auto& w : workers) w.join();

    // ---- merge and populate output ----
    std::vector<SplitBinAccum> merged(n_bins);
    for (int t = 0; t < n_workers; ++t)
        for (int b = 0; b < n_bins; ++b) {
            merged[b].n_dam += wacc[t][b].n_dam;
            merged[b].n_und += wacc[t][b].n_und;
            for (int p = 0; p < LengthBinDamageProfile::N_POS; ++p) {
                merged[b].all5_t[p]  += wacc[t][b].all5_t[p];
                merged[b].all5_tc[p] += wacc[t][b].all5_tc[p];
                merged[b].dam5_t[p]  += wacc[t][b].dam5_t[p];
                merged[b].dam5_tc[p] += wacc[t][b].dam5_tc[p];
                merged[b].all3_t[p]  += wacc[t][b].all3_t[p];
                merged[b].all3_tc[p] += wacc[t][b].all3_tc[p];
                merged[b].dam3_t[p]  += wacc[t][b].dam3_t[p];
                merged[b].dam3_tc[p] += wacc[t][b].dam3_tc[p];
            }
        }

    out.bins.reserve(n_bins);
    for (int b = 0; b < n_bins; ++b) {
        const auto& m = merged[b];
        if (!m.n_und) continue;
        DamageSplitModel::Bin bin;
        bin.lo = b == 0 ? LSD_L_MIN : edges[b - 1];
        bin.hi = b == n_bins - 1 ? LSD_L_MAX : edges[b] - 1;
        bin.ss_mode = ss;
        for (int p = 0; p < LengthBinDamageProfile::N_POS; ++p) {
            const auto five = fqdup::split_diagnostic(m.all5_t[p], m.all5_tc[p], m.dam5_t[p], m.dam5_tc[p]);
            const auto three = fqdup::split_diagnostic(m.all3_t[p], m.all3_tc[p], m.dam3_t[p], m.dam3_tc[p]);
            bin.lod5_T[p] = bin.lod5_T_cpg[p] = five.event;
            bin.lod5_C[p] = bin.lod5_C_cpg[p] = five.other;
            bin.lod3_T[p] = three.event;
            bin.lod3_C[p] = three.other;
        }
        out.bins.push_back(bin);
    }
    log_info("Pass 0: damage split model (" + std::to_string(reads_scanned) +
             " reads; method=" + method +
             "; n_bins=" + std::to_string(n_bins) +
             "; workers=" + std::to_string(n_workers) + ") in " + path);
    return out;
}
