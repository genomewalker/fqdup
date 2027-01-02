#pragma once

// Standard Phase 3 heuristic. B1 admits A↔T and C↔G substitutions only.
// Count distinct candidate parent bundles per substitution, end-distance
// and occupancy bin. The shrunken frequency is a recurrence proxy. Bundles
// need not be independent, and the bin does not identify a particular locus
// or measure the probability of a biological variant.
//
// B2 adds one abundance term and one dispersion term per sequence pair.
// No part of the resulting score is a calibrated posterior.

#include "fqdup/lr_score.hpp"  // phred_to_perr

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <string>
#include <unordered_set>
#include <vector>

namespace fqdup::errcor_emp {

// ── Bin axes ────────────────────────────────────────────────────────────────

// Substitution class collapsed by strand complement (6 classes):
//   0: C>T / G>A   (deamination channel for DS aDNA)
//   1: A>G / T>C   (transition, non-damage)
//   2: C>A / G>T   (oxidation-related transversion)
//   3: A>C / T>G   (transversion)
//   4: C>G / G>C   (transversion)
//   5: A>T / T>A   (transversion)
constexpr int kNumSubstClasses = 6;
constexpr int kNumTermDistBins = 4;   // d in [0..2], [3..5], [6..10], [11..]
constexpr int kNumOccBins      = 6;   // [1], [2..3], [4..7], [8..15], [16..63], [64..]
// Preserve the historical snapshot layout. Only even slots are used by B1.
// Odd slots were reserved for terminal transitions, which B1 excludes.
constexpr int kNumDamageBins   = 2;
constexpr int kNumBins =
    kNumSubstClasses * kNumTermDistBins * kNumOccBins * kNumDamageBins;

// 2-bit nucleotide encoding (A=0,C=1,G=2,T=3) → substitution class.
// Returns -1 if parent==alt (no mismatch) or invalid input.
inline int subst_class(uint8_t parent_2b, uint8_t alt_2b) {
    if (parent_2b == alt_2b) return -1;
    if (parent_2b > 3 || alt_2b > 3) return -1;
    // Canonicalize by complement: A<->T (0<->3), C<->G (1<->2).
    auto comp = [](uint8_t x) -> uint8_t { return static_cast<uint8_t>(3u - x); };
    uint8_t p = parent_2b, a = alt_2b;
    // Map each unordered complement-equivalent pair to one canonical pair.
    // Pick the pair where p is the "lower-by-canonical-key" of {p, comp(p)}.
    // Encoding table (canonical p,a → class):
    //   (C,T)=>0  (1,3) ; (G,A) maps via comp to (C,T)
    //   (A,G)=>1  (0,2) ; (T,C) maps via comp to (A,G)
    //   (C,A)=>2  (1,0) ; (G,T) maps via comp to (C,A)
    //   (A,C)=>3  (0,1) ; (T,G) maps via comp to (A,C)
    //   (C,G)=>4  (1,2) ; (G,C) maps via comp to (C,G)
    //   (A,T)=>5  (0,3) ; (T,A) maps via comp to (A,T)
    // To canonicalize: if p in {G,T} (i.e. p>=2) flip both via comp.
    if (p >= 2) { p = comp(p); a = comp(a); }
    // Now p in {A=0, C=1}. 8 valid (p,a) cells.
    static constexpr int kTable[2][4] = {
        // p=A: a=A,C,G,T
        { -1,  3,  1,  5 },
        // p=C: a=A,C,G,T
        {  2, -1,  4,  0 },
    };
    return kTable[p][a];
}

inline int term_dist_bin(int pos, int len) {
    if (len <= 0) return 0;
    int d = std::min(pos, len - 1 - pos);
    if (d < 0)  d = 0;
    if (d <= 2)  return 0;
    if (d <= 5)  return 1;
    if (d <= 10) return 2;
    return 3;
}

inline int occ_bin(uint64_t occ) {
    if (occ <= 1)  return 0;
    if (occ <= 3)  return 1;
    if (occ <= 7)  return 2;
    if (occ <= 15) return 3;
    if (occ <= 63) return 4;
    return 5;
}

inline int bin_index(int subst, int term, int occ) {
    return ((subst * kNumTermDistBins + term) * kNumOccBins + occ) * kNumDamageBins;
}

// ── Feature records ─────────────────────────────────────────────────────────

struct EdgeMmFeatures {
    uint16_t pos;          // full-length position
    uint8_t  parent_2b;
    uint8_t  alt_2b;
    uint8_t  qual;
};

struct EdgeCandidate {
    uint32_t child_id;
    uint32_t parent_id;
    uint64_t bundle_key;   // raw bundle hash; used for distinct-bundle counting
    uint16_t child_len;
    uint64_t bundle_occ;   // occupancy at bundle_key
    uint8_t  n_mm;         // 1 or 2 for B2, zero for pure gaps
    EdgeMmFeatures mm[2];
    // T8.6: indel channel for the rescue path. Defaults are zero so existing
    // (substitution-only) paths are unaffected. `indel_in_mask` is set when
    // any indel event lies within the damage-mask zone.
    uint8_t  n_ins        = 0;
    uint8_t  n_del        = 0;
    uint8_t  indel_in_mask = 0;
};

// Existing operating penalties for the optional gap paths.
struct IndelScoreParams {
    double alpha_ins = 2.0;
    double alpha_del = 2.0;
    double mask_bonus = 1.0;  // added to S when indel_in_mask is set
};

// Fixed heuristic offset in natural-log units. Exponentiating gives
// exp(3) ≈ 20.09. This factor has no calibrated prior-odds interpretation.
// Pure gaps use this same offset even when B1 produces no substitutions.
constexpr double kScoreIntercept = 3.0;

// Selected candidate bundles give one presence/absence per bin.
// The half-count predictive frequency is defined even for an empty bin.
// Weight is a decision cost. It is not extra data or a variant probability.
constexpr double kRecurrenceWeight = 1.0 / 101.0;
inline double recurrence_weight(uint64_t seen, uint64_t total) {
    return kRecurrenceWeight * ((static_cast<double>(seen) + 0.5) /
                                (static_cast<double>(total) + 1.0));
}

// ── Cached log lookups (avoid per-mismatch pow/log in score()) ──────────────
// log(P(specific err base) / 1) = log(p_err / 3) for q in [0..60]. Singleton
// table built at first call, never freed. phred_to_perr clamps q to [1,60];
// q=0 maps to the same lower clamp as q=1.
inline const std::array<double, 61>& log_p_err_over3_table() {
    static const std::array<double, 61> t = []() {
        std::array<double, 61> a{};
        for (int q = 0; q < 61; ++q) {
            double p_err = lr::phred_to_perr(static_cast<uint8_t>(q == 0 ? 1 : q));
            a[q] = std::log(p_err / 3.0);
        }
        return a;
    }();
    return t;
}
inline double log_p_err_over3(uint8_t q) {
    if (q > 60) q = 60;
    return log_p_err_over3_table()[q];
}

// ── Model ───────────────────────────────────────────────────────────────────

struct ErrCorEmpiricalModel {
    // Historical p_real names refer to smoothed bundle frequencies.
    std::array<double, kNumBins> p_real_bin{};
    // Cached log(p_real_bin[b]); populated at end of fit(). score() reads
    // this directly, eliminating per-mismatch std::log().
    std::array<double, kNumBins> log_p_real_bin{};
    double log_p_real_global = std::log(recurrence_weight(0, 0));

    double p_real_global = recurrence_weight(0, 0);
    bool fitted = false;

    // Cross-bundle accumulator (WIN 1): bundles_per_bin_[b] = the set of
    // distinct bundle_keys observed in bin b. fit_accumulate() streams edges
    // into it so the full edge vector never has to be materialized;
    // fit_finalize() consumes it. Sized kNumBins on first use.
    std::vector<std::unordered_set<uint64_t>> bundles_per_bin_;

    // Build from collected edges. `total_distinct_bundles` is the number of
    // distinct bundle_keys observed across all edges (used as the recurrence
    // denominator).
    void fit(const std::vector<EdgeCandidate>& edges,
             uint64_t total_distinct_bundles);

    // WIN 1 streaming fit. accumulate_edge() folds one edge's mismatches into
    // `acc` (kNumBins sets); it is const and takes a caller-owned accumulator
    // so parallel workers can each fill a private accumulator and then merge —
    // set-union is order-independent, so the finalized tables are bit-identical
    // to the single-pass fit().
    void accumulate_edge(std::vector<std::unordered_set<uint64_t>>& acc,
                         const EdgeCandidate& e) const;
    void fit_accumulate(const EdgeCandidate& e);
    void fit_merge(const std::vector<std::unordered_set<uint64_t>>& other);
    void fit_finalize(uint64_t total_distinct_bundles);

    // Intercept plus one log(error probability / 3) minus log(recurrence)
    // term per mismatch. B2 also uses the sequence counts below.
    double score(const EdgeCandidate& e) const;

    // B2 observes one pair of sequence counts, even when two sites differ.
    // The add-one predictive masses have ratio (parent+1)/(child+1).
    // Only the site-specific terms in score() depend on mismatch count.
    double substitution_score(const EdgeCandidate& e, uint64_t parent, uint64_t child,
                              double dispersion) const {
        const double ratio = (static_cast<double>(parent) + 1.0) /
                             (static_cast<double>(child) + 1.0);
        return score(e) + std::log(ratio) + dispersion;
    }

    // Both gap paths supply pure gaps, so only the intercept and the
    // requested gap penalties and mask bonus contribute.
    double score_with_indel(const EdgeCandidate& e,
                            const IndelScoreParams& ip) const {
        double S = score(e);
        S -= ip.alpha_ins * static_cast<double>(e.n_ins);
        S -= ip.alpha_del * static_cast<double>(e.n_del);
        if (e.indel_in_mask) S += ip.mask_bonus;
        return S;
    }

    // JSON snapshot of the fitted model for run logs.
    std::string to_json() const;
};

inline double ErrCorEmpiricalModel::score(const EdgeCandidate& e) const {
    const int o_bin = occ_bin(e.bundle_occ);
    double S = kScoreIntercept;
    for (int i = 0; i < e.n_mm; ++i) {
        const auto& m = e.mm[i];
        int s = subst_class(m.parent_2b, m.alt_2b);
        int t = term_dist_bin(m.pos, e.child_len);
        const double log_p_pcr = log_p_err_over3(m.qual);
        const double log_p_real = fitted && s >= 0
            ? log_p_real_bin[bin_index(s, t, o_bin)]
            : log_p_real_global;
        S += log_p_pcr - log_p_real;
    }
    return S;
}

// ── Fit ─────────────────────────────────────────────────────────────────────
//
// A bundle contributes at most once to each bin, including when a single
// H=2 edge has both mismatches in that bin.
inline void ErrCorEmpiricalModel::accumulate_edge(
        std::vector<std::unordered_set<uint64_t>>& acc,
        const EdgeCandidate& e) const {
    for (int i = 0; i < e.n_mm; ++i) {
        const auto& m = e.mm[i];
        int s = subst_class(m.parent_2b, m.alt_2b);
        if (s < 0) continue;
        int t = term_dist_bin(m.pos, e.child_len);
        int o = occ_bin(e.bundle_occ);
        acc[bin_index(s, t, o)].insert(e.bundle_key);
    }
}

inline void ErrCorEmpiricalModel::fit_accumulate(const EdgeCandidate& e) {
    if (bundles_per_bin_.size() != static_cast<size_t>(kNumBins))
        bundles_per_bin_.assign(kNumBins, {});
    accumulate_edge(bundles_per_bin_, e);
}

inline void ErrCorEmpiricalModel::fit_merge(
        const std::vector<std::unordered_set<uint64_t>>& other) {
    if (bundles_per_bin_.size() != static_cast<size_t>(kNumBins))
        bundles_per_bin_.assign(kNumBins, {});
    const int n = std::min<int>(kNumBins, static_cast<int>(other.size()));
    for (int b = 0; b < n; ++b)
        bundles_per_bin_[b].insert(other[b].begin(), other[b].end());
}

inline void ErrCorEmpiricalModel::fit(const std::vector<EdgeCandidate>& edges,
                                      uint64_t total_distinct_bundles) {
    bundles_per_bin_.assign(kNumBins, {});
    for (const auto& e : edges) accumulate_edge(bundles_per_bin_, e);
    fit_finalize(total_distinct_bundles);
}

inline void ErrCorEmpiricalModel::fit_finalize(uint64_t total_distinct_bundles) {
    // Zero bundles provide no fit. An empty streaming fit may have no
    // accumulator at all. Reset any earlier fit but keep the fixed offset.
    if (total_distinct_bundles == 0 || bundles_per_bin_.empty()) {
        *this = ErrCorEmpiricalModel{};
        return;
    }
    for (int b = 0; b < kNumBins; ++b) {
        const double weight = recurrence_weight(bundles_per_bin_[b].size(),
                                                total_distinct_bundles);
        p_real_bin[b] = weight;
        log_p_real_bin[b] = std::log(weight);
    }
    fitted = true;
}

inline std::string ErrCorEmpiricalModel::to_json() const {
    char buf[64];
    std::string s = "{\"fitted\":";
    s += fitted ? "true" : "false";
    auto fmt = [&](double v) {
        std::snprintf(buf, sizeof(buf), "%.6g", v);
        return std::string(buf);
    };
    s += ",\"p_real_global\":" + fmt(p_real_global);
    s += ",\"score_intercept_nats\":" + fmt(kScoreIntercept);
    // Retain legacy snapshot keys for readers of earlier versions.
    s += ",\"log_pi_ratio_global\":" + fmt(kScoreIntercept);
    s += ",\"log_pi_ratio_occ\":[";
    for (int o = 0; o < kNumOccBins; ++o) {
        if (o) s += ",";
        s += fmt(kScoreIntercept);
    }
    s += "],\"p_real_bin\":[";
    for (int b = 0; b < kNumBins; ++b) {
        if (b) s += ",";
        s += fmt(p_real_bin[b]);
    }
    s += "]}";
    return s;
}

} // namespace fqdup::errcor_emp
