#pragma once
// Per-cluster index/arena types and Phase 3 stat counters used by derep.cpp.
// Internal to derep.cpp.

#include "encoding.hpp"
#include "fqdup/logger.hpp"

#include <algorithm>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <fcntl.h>
#include <unistd.h>

namespace fqdup::derep_detail {

// ---------------------------------------------------------------------------
// Block-chunked storage for the derep arenas.
//
// std::vector grows by doubling: it allocates the new buffer, copies into it,
// then frees the old one — so both are resident at the same instant. The number
// of unique reads cannot be known before Pass 1 (it depends on the duplication
// rate), so the reserve() heuristic in derep.cpp is routinely low and every
// arena overflows it. On a 355 M-unique library that single mechanism cost
// ~63 GB transient on the quality bytes and ~16 GB on the packed sequence — the
// bulk of the derep peak. Blocks are allocated once and never move, so peak
// residency equals what is actually stored and growth costs exactly one block.
//
// Element blocks are fixed-count; the byte arena below is fixed-size. Neither
// type offers reserve(): growth never copies, so an undersized estimate costs
// nothing and there is no capacity left to overshoot.
template <typename T, unsigned Shift = 18>  // 256 Ki elements per block
class ChunkedVec {
  public:
    static constexpr size_t kPerBlock = size_t{1} << Shift;
    static constexpr size_t kMask     = kPerBlock - 1;

    void push_back(const T& v) {
        const size_t bi = n_ >> Shift;
        if (bi >= blocks_.size()) blocks_.emplace_back(new T[kPerBlock]());
        blocks_[bi][n_ & kMask] = v;
        ++n_;
    }

    T&       operator[](size_t i)       { return blocks_[i >> Shift][i & kMask]; }
    const T& operator[](size_t i) const { return blocks_[i >> Shift][i & kMask]; }
    size_t   size()  const { return n_; }
    bool     empty() const { return n_ == 0; }
    uint64_t bytes_alloc() const {
        return static_cast<uint64_t>(blocks_.size()) * kPerBlock * sizeof(T);
    }

  private:
    std::vector<std::unique_ptr<T[]>> blocks_;
    size_t                            n_ = 0;
};

// Variable-length byte spans, addressed by a virtual offset. Same no-realloc
// property as ChunkedVec, plus two guarantees the consumers depend on:
//
//   * A record's bytes never straddle a block, so at(off) hands back a pointer
//     the caller can read the whole record through (decode_range and
//     extract_packed_part both take a raw uint8_t* and walk it).
//   * Every block keeps kSlack readable trailing bytes, because
//     extract_packed_part (packed_ops.hpp:261) deliberately loads one byte past
//     the record it is decoding. That byte's bits are always masked off again at
//     :265, so its value cannot reach the output — but it must be addressable.
//     This replaces the single trailing pad byte the vector layout needed.
//
// A record that will not fit in the current block's remainder skips to the next
// block; at ~100 bp reads the abandoned tail averages well under a kilobyte.
//
// Four MiB bounds the unused tail of each arena. The longest supported
// record and its trailing pad fit in one block.
class BlockBytes {
  public:
    static constexpr unsigned kShift = 22;  // 4 MiB blocks
    static constexpr uint64_t kBlock = uint64_t{1} << kShift;
    static constexpr uint64_t kMask  = kBlock - 1;
    static constexpr uint64_t kSlack = 8;

    // Zeroed span for the caller to fill in place (SeqArena packs 2-bit lanes
    // straight into it). Returns the virtual offset.
    uint64_t alloc(uint64_t n) {
        if ((cur_ & kMask) + n + kSlack > kBlock) cur_ = (cur_ & ~kMask) + kBlock;
        const size_t bi = static_cast<size_t>(cur_ >> kShift);
        while (blocks_.size() <= bi) blocks_.emplace_back(new uint8_t[kBlock]());
        const uint64_t off = cur_;
        cur_ += n;
        return off;
    }

    uint64_t append(const uint8_t* src, uint64_t n) {
        const uint64_t off = alloc(n);
        if (n) std::memcpy(at(off), src, n);
        return off;
    }

    uint8_t*       at(uint64_t off)       { return blocks_[off >> kShift].get() + (off & kMask); }
    const uint8_t* at(uint64_t off) const { return blocks_[off >> kShift].get() + (off & kMask); }

    uint64_t bytes_used() const { return cur_; }

    uint64_t bytes_alloc() const {
        return static_cast<uint64_t>(blocks_.size()) * kBlock;
    }

  private:
    std::vector<std::unique_ptr<uint8_t[]>> blocks_;
    uint64_t                                cur_ = 0;
};

struct ErrCorParams {
    bool     quality_families   = false;
    bool     capture_families   = false;
    std::string mate1, mate2, mate_evidence;
    bool     oriented_families  = false;
    bool     enabled            = false;
    double   snp_threshold      = 0.20;
    uint32_t snp_min_count      = 1;
    // Singleton high-Q SNP veto: block H=1/H=2 absorption when child carries a
    // mismatch base with quality >= this and the mismatch is not damage-bypass.
    // Rationale: empirical S>0 still permits absorption of singleton (sig=1)
    // SNP-bearing reads at low-coverage variant loci. A high-Q non-damage base
    // is direct sequence-divergence evidence; blocking costs at most one dup.
    uint8_t  singleton_qual_min = 25;
    uint32_t snp_low_cov_cutoff = 10;
    double   snp_low_cov_factor = 1.75;
    uint32_t bucket_cap         = 0;
    // Entropy-aware bucket cap: when true, the cap is applied ONLY to buckets whose
    // representative interior is low-complexity (repetitive/technical). High-complexity
    // buckets — genuinely abundant real biology — keep every posting. This confines the
    // candidate-explosion fix to the sequences that cause it (homopolymer/STR/telomere/
    // minisatellite runs) and preserves absorption for real duplicates. Data-derived,
    // no per-library tuning. Off → the cap is blanket (all oversized buckets capped).
    bool     bucket_cap_lowcomplexity_only = false;
    // Distinct-4mer fraction below which a representative interior is called
    // low-complexity (distinct_4mers / (ilen-3)). Real DNA ~0.8+; STR/telomere <0.3.
    double   bucket_cap_complexity_frac    = 0.5;
    double   pcr_phi            = 5.3e-7;
    double   pcr_rate           = 0.0;
    uint32_t max_h2_count       = 2;
    unsigned threads            = 0;  // 0 = hardware_concurrency (default)
    // T5.8: empirical posterior-odds decision rule. The model fits per-bin
    // P(real | subst×term×occ×damage) and per-occ-bin log(π_pcr/π_real)
    // from B1 candidate edges, then absorbs iff posterior log-odds S > 0.
    // No calibrated threshold — the rule is the definition of posterior odds.
    // Set legacy_veto=true to bypass the empirical model and use the older
    // SNP-veto path instead (kept for ablation studies).
    bool     empirical          = true;
    bool     legacy_veto        = false;  // legacy SNP-only path (no LR/posterior)
    // B1 damage-adjusted Hamming: terminal C→T (5') and G→A (3', DS only) mismatches
    // are not counted toward the H≤2 admission threshold. h_adj=1 pairs are recorded
    // as H=1 (non-damage mismatch only); h_adj=0 pairs (both terminal damage) are
    // skipped here and require tag-folding to reach Phase 3.
    // Set false for ablation to restore old transversion-only H=2 behaviour.
    bool     b1_damage_adjust       = true;
    // Protect Channel G (C↔G) and Channel H (A↔T) substitutions from H=1/H=2
    // PCR-error absorption. Off by default; enable with --protect-transversions
    // for high-oxidative-damage libraries.
    bool     protect_transversions  = false;
    // Calibration-free LRT for interior C↔T / G↔A candidates admitted by
    // b1_damage_adjust. Bypasses the empirical model for this subclass.
    // f0 = expected child fraction under PCR error (cycle 3-4 ≈ 0.10),
    // f1 = under real variant (0.50). Absorb if log(P(H0)/P(H1)) > log(lrt_T).
    // Hard absorb when parent/child > lrt_hard_ratio regardless of LRT.
    // SNP veto uses Wilson-95 lower CI bound instead of raw frequency.
    // κ gate: ratio of interior C↔T mismatches to interior transversions.
    // κ≈1 → no excess above PCR floor → suppress absorption.
    // κ≥b1_kappa_min → genuine interior deamination signal → allow absorption.
    // Cross-strand veto: child cluster with reads from both orientations (≥cs_min_total total)
    // is treated as a real SNP (strand-symmetric) and protected from absorption.
    double   b1_kappa_min        = 2.0;
    uint32_t b1_cs_min_total     = 3;
    double   lrt_f0              = 0.10;
    double   lrt_f1              = 0.50;
    double   lrt_T               = 10.0;
    double   lrt_hard_ratio      = 30.0;
    double   snp_cp_lb_threshold = 0.10;
    bool     adj_len_probe      = false;  // T5.6: adjacent-length (L±1) probe
    // T8: opt-in indel-rescue path (syncmer-indexed, banded ed≤2).
    bool     rescue_indels      = false;
    int32_t  rescue_min_hits    = 0;      // 0 = auto (3 for cap=16, 2 for cap=8)
    uint32_t rescue_topk        = 32;
    uint32_t rescue_bundle_hot  = 50;
    uint32_t rescue_hash_hot    = 4096;
    double   rescue_alpha_ins   = 2.0;
    double   rescue_alpha_del   = 2.0;
    double   rescue_mask_bonus  = 1.0;
    // Phase B3: damage-aware H>2 merge for heavily damaged ancient DNA.
    // Pairs that differ only in deamination at near-terminal positions
    // (p_damage > b3_deam_threshold) are merged when 3 ≤ H ≤ b3_max_hamming
    // and the count LRT confirms PCR-error origin.
    bool     b3_enabled             = true;
    // Gate: skip B3 if fewer than b3_min_n_elig interior positions have
    // P(damage) > b3_deam_threshold, OR if their sum (expected deamination
    // events in unmasked interior) < b3_min_mass. Both are derived from the
    // fitted profile — no magic d_max cutoff needed.
    int      b3_min_n_elig          = 3;     // min eligible positions (= H_min)
    float    b3_min_mass            = 0.1f;  // min sum(P(damage)) over eligible positions
    float    b3_deam_threshold      = 0.01f; // P(damage) threshold for normalization
    int      b3_max_hamming         = 5;     // max H to consider in B3
    double   b3_count_ratio         = 5.0;   // min parent/child count ratio
};

struct Phase3Stats {
    // The five *_ms below are SAMPLED (1 child in kTimingStride=64) and multiplied back
    // up, and they are SUMMED ACROSS THREADS. They are CPU-ms estimates, not wall. Dividing
    // by n_threads and comparing to the Phase-3 wall is the only way to read them: on a
    // 354 M-unique library they summed to ~847 CPU-s against a 616.7 s wall on 8 threads,
    // i.e. they account for ~17% of the phase. The *_wall_ms below cover the rest.
    double decode_hash_parent_ms = 0;
    double insert_ms             = 0;
    double decode_hash_child_ms  = 0;
    double query_ms              = 0;
    double check_ms              = 0;
    // True wall clocks, single-threaded regions unless noted.
    double bundle_wall_ms        = 0;  // serial: decode all + sort N keys
    double order_wall_ms         = 0;  // serial: sort N (ilen,id) pairs
    double b1_build_wall_ms      = 0;  // serial: build_shard over all ilen segments
    double b1_worker_wall_ms     = 0;  // parallel: the b1_worker fan-out
    double b2_sort_wall_ms       = 0;  // serial: sort the B1 edge list by parent count
    double b2_model_wall_ms      = 0;  // parallel fit, serial merge: T5.8 empirical model
    double b2_interior_wall_ms   = 0;  // serial: b1_damage_adjust interior-recurrence loop (subset of b2_model)
    double b2_fit_wall_ms        = 0;  // parallel: edge_worker fit fan-out (subset of b2_model)
    double b2_prefetch_wall_ms   = 0;  // serial: offset-sorted bulk qual prefetch before absorption
    double b2_absorb_wall_ms     = 0;  // serial: directed-ascent absorption loop
    double b3_wall_ms            = 0;  // serial: damage-aware H>2 merge (b3_enabled)
    uint64_t total_candidates    = 0;
    uint64_t bucket_overflow_drops = 0;
    uint64_t children_scanned    = 0;
    uint64_t parents_indexed     = 0;
    uint64_t children_found      = 0;
    uint64_t h2_dmg_veto         = 0;
    uint64_t snp_protected       = 0;
    uint64_t absorbed            = 0;
    // Damage audit (log-only). Of the edges actually absorbed, how many carry a
    // deamination-compatible mismatch in a terminal zone, and of those, how many
    // have the CHILD as the damaged read -- those are the ones where absorption
    // emits the undamaged parent and destroys the damage signal.
    uint64_t absorb_dmg_zone     = 0;
    uint64_t absorb_child_dmg    = 0;
    uint64_t short_brute_parents   = 0;
    uint64_t short_brute_evaluated = 0;
    uint64_t short_brute_found     = 0;
    uint64_t short_too_small_skipped = 0;
    // Shadow LR stats — accumulated for every absorption decision (T5.1).
    // Used to calibrate the LR threshold (T5.4) before flipping the decision rule.
    double   lr_sum_absorbed = 0.0;
    uint64_t lr_n_absorbed   = 0;
    double   lr_sum_protected = 0.0;
    uint64_t lr_n_protected  = 0;
    // T5.5: edge-reason classification. Set in B2.
    uint64_t edge_lr_absorbed   = 0;  // absorbed because LR > threshold
    uint64_t edge_lr_protected  = 0;  // protected because LR <= threshold
    // Per-occupancy-bin absorption breakdown (caveat-check: are absorptions
    // concentrated in high-occ bins where the prior favors PCR?).
    std::array<uint64_t, 6> edge_lr_absorbed_by_occ{};
    std::array<uint64_t, 6> edge_lr_protected_by_occ{};
    uint64_t edge_legacy_absorb = 0;  // absorbed under legacy SNP-veto path
    uint64_t edge_legacy_veto   = 0;  // protected under legacy SNP-veto path
    uint64_t edge_damage_bypass = 0;  // damage-channel bypass fired
    // T5.6 adjacent-length probe stats.
    uint64_t adj_len_evaluated = 0;
    uint64_t adj_len_matched   = 0;  // banded check passed (1-indel, 0-sub)
    uint64_t adj_len_absorbed  = 0;
    uint64_t adj_len_protected = 0;  // matched but LR ≤ threshold (or legacy mode)
    // H=3 shadow: near-boundary H=2 edges (|S| < 1.0 nat). Flag-only, never absorbed.
    // Tracks LR score distribution near zero to inform future H=3 absorption threshold.
    uint64_t h3_shadow_absorbed_near_boundary  = 0;
    uint64_t h3_shadow_protected_near_boundary = 0;
    // T8.9 indel-rescue counters (--errcor-rescue-indels).
    double   rescue_index_size_mb     = 0.0;
    uint64_t rescue_index_overflow    = 0;
    uint64_t rescue_indexed_parents   = 0;
    uint64_t rescue_children_examined = 0;
    uint64_t rescue_skip_bundle_hot   = 0;
    uint64_t rescue_index_queries     = 0;
    uint64_t rescue_topk_truncated    = 0;
    uint64_t rescue_pairs_banded      = 0;
    uint64_t rescue_banded_reject     = 0;
    std::array<uint64_t, 3> rescue_banded_ed{};   // ed=0/1/2
    uint64_t rescue_absorbed          = 0;
    uint64_t rescue_protected         = 0;        // S ≤ 0
    std::array<uint64_t, 6> rescue_absorbed_by_occ{};
    // Phase B3 counters.
    uint64_t b3_candidates             = 0;
    uint64_t b3_absorbed               = 0;
    uint64_t b3_protected              = 0;
    uint64_t b3_cross_bundle_protected = 0;
    void log() const {
        auto f = [](double ms){ return std::to_string(static_cast<int>(ms)) + " ms"; };
        log_info("Phase 3 timing (WALL, single-threaded unless marked):");
        log_info("  Bundle keys+occ    : " + f(bundle_wall_ms)    + "  [serial]");
        log_info("  Order sort         : " + f(order_wall_ms)     + "  [serial]");
        log_info("  B1 build_shard     : " + f(b1_build_wall_ms)  + "  [serial]");
        log_info("  B1 workers         : " + f(b1_worker_wall_ms) + "  [parallel]");
        log_info("  B2 edge sort       : " + f(b2_sort_wall_ms)   + "  [serial]");
        log_info("  B2 empirical model : " + f(b2_model_wall_ms)  + "  [parallel fit]");
        log_info("    . interior loop  : " + f(b2_interior_wall_ms)+ "  [serial]");
        log_info("    . fit fan-out    : " + f(b2_fit_wall_ms)     + "  [parallel]");
        log_info("  B2 qual prefetch   : " + f(b2_prefetch_wall_ms)+ "  [serial]");
        log_info("  B2 absorption      : " + f(b2_absorb_wall_ms) + "  [serial]");
        log_info("  B3 H>2 merge       : " + f(b3_wall_ms)        + "  [serial]");
        log_info("Phase 3 timing (SAMPLED 1/64, extrapolated, summed over threads -> CPU-ms,"
                 " NOT wall; divide by thread count before comparing to the wall figures above):");
        log_info("  Parent primary key : " + f(decode_hash_parent_ms));
        log_info("  Parent index build : " + f(insert_ms));
        log_info("  Child decode+hash  : " + f(decode_hash_child_ms));
        log_info("  Child query        : " + f(query_ms));
        log_info("  Candidate check    : " + f(check_ms));
        log_info("  Parents indexed    : " + std::to_string(parents_indexed));
        log_info("  Children scanned   : " + std::to_string(children_scanned));
        log_info("  Children found     : " + std::to_string(children_found));
        log_info("  SNP protected      : " + std::to_string(snp_protected));
        log_info("  Absorbed           : " + std::to_string(absorbed));
        log_info("  Short brute parents: " + std::to_string(short_brute_parents));
        log_info("  Short brute evaluated: " + std::to_string(short_brute_evaluated));
        log_info("  Short brute found  : " + std::to_string(short_brute_found));
        log_info("  Short too small    : " + std::to_string(short_too_small_skipped));
        log_info("  Total candidates   : " + std::to_string(total_candidates));
        if (children_scanned > 0)
            log_info("  Avg cand/child     : " +
                     std::to_string(static_cast<double>(total_candidates)/children_scanned));
        log_info("  Bucket overflow drops: " + std::to_string(bucket_overflow_drops));
        if (lr_n_absorbed + lr_n_protected > 0) {
            auto fmt = [](double v){ char b[32]; std::snprintf(b,sizeof(b),"%.3f",v); return std::string(b); };
            double mean_abs = lr_n_absorbed  ? lr_sum_absorbed  / lr_n_absorbed  : 0.0;
            double mean_pro = lr_n_protected ? lr_sum_protected / lr_n_protected : 0.0;
            log_info("  Shadow LR (absorbed) : mean=" + fmt(mean_abs) + "  n=" + std::to_string(lr_n_absorbed));
            log_info("  Shadow LR (protected): mean=" + fmt(mean_pro) + "  n=" + std::to_string(lr_n_protected));
        }
        if (edge_lr_absorbed + edge_lr_protected + edge_legacy_absorb + edge_legacy_veto + edge_damage_bypass > 0) {
            log_info("Phase 3 edge reasons:");
            log_info("  LR absorbed       : " + std::to_string(edge_lr_absorbed));
            log_info("  LR protected      : " + std::to_string(edge_lr_protected));
            for (int o = 0; o < 6; ++o) {
                log_info("    occ_bin[" + std::to_string(o) + "] absorbed/protected = " +
                         std::to_string(edge_lr_absorbed_by_occ[o]) + " / " +
                         std::to_string(edge_lr_protected_by_occ[o]));
            }
            log_info("  Legacy absorbed   : " + std::to_string(edge_legacy_absorb));
            log_info("  Legacy SNP veto   : " + std::to_string(edge_legacy_veto));
            log_info("  Damage bypass     : " + std::to_string(edge_damage_bypass));
        }
        if (adj_len_evaluated > 0) {
            log_info("Phase 3 adjacent-length probe (T5.6):");
            log_info("  Pairs evaluated   : " + std::to_string(adj_len_evaluated));
            log_info("  1-indel matched   : " + std::to_string(adj_len_matched));
            log_info("  Absorbed          : " + std::to_string(adj_len_absorbed));
            log_info("  Protected (LR/legacy): " + std::to_string(adj_len_protected));
        }
        if (h3_shadow_absorbed_near_boundary + h3_shadow_protected_near_boundary > 0) {
            log_info("H=3 shadow (near-boundary H=2, |S|<1.0 nat):");
            log_info("  Absorbed  near-boundary: " + std::to_string(h3_shadow_absorbed_near_boundary));
            log_info("  Protected near-boundary: " + std::to_string(h3_shadow_protected_near_boundary));
        }
        if (rescue_pairs_banded > 0 || rescue_indexed_parents > 0) {
            char b[64];
            std::snprintf(b, sizeof(b), "%.2f", rescue_index_size_mb);
            log_info("Phase 3 indel rescue (T8):");
            log_info("  Index size (MB)   : " + std::string(b));
            log_info("  Index parents     : " + std::to_string(rescue_indexed_parents));
            log_info("  Index hot drops   : " + std::to_string(rescue_index_overflow));
            log_info("  Children examined : " + std::to_string(rescue_children_examined));
            log_info("  Skipped (bundle hot): " + std::to_string(rescue_skip_bundle_hot));
            log_info("  Index queries     : " + std::to_string(rescue_index_queries));
            log_info("  Topk truncated    : " + std::to_string(rescue_topk_truncated));
            log_info("  Pairs banded      : " + std::to_string(rescue_pairs_banded));
            log_info("  Banded reject     : " + std::to_string(rescue_banded_reject));
            log_info("  Banded ed=0/1/2   : " + std::to_string(rescue_banded_ed[0]) +
                     " / " + std::to_string(rescue_banded_ed[1]) +
                     " / " + std::to_string(rescue_banded_ed[2]));
            log_info("  Absorbed          : " + std::to_string(rescue_absorbed));
            log_info("  Protected (S<=0)  : " + std::to_string(rescue_protected));
            for (int o = 0; o < 6; ++o) {
                log_info("    occ_bin[" + std::to_string(o) + "] absorbed = " +
                         std::to_string(rescue_absorbed_by_occ[o]));
            }
        }
        if (bucket_overflow_drops > 0)
            log_warn("Phase 3: " + std::to_string(bucket_overflow_drops) +
                     " pair-key entries dropped — some PCR error candidates were not evaluated. "
                     "Set --errcor-bucket-cap 0 (default) to disable the cap entirely.");
    }
};

// record_index and count are both bounded by the number of reads in the input:
// record_index is a read's position in it, count is how many reads collapsed onto
// this fingerprint. Holding them as uint64_t was pure headroom -- the largest clay
// library is 435 M reads, three orders of magnitude below the uint32_t ceiling.
//
// The width matters far out of proportion to the field, because this struct is
// replicated across every slot of the dedup index. Narrowing both takes
// sherwood_v3_entry<pair<SequenceFingerprint, IndexEntry>> from 64 B to 56 B,
// which is 4.3 GB off a 355 M-unique library. No stored value changes.
//
// ceiling: inputs above UINT32_MAX (4.29 G) reads; upgrade: widen record_index and
// count back to uint64_t. kMaxRecords below makes that a loud error, not a wrap.
struct IndexEntry {
    uint32_t record_index;
    uint32_t count;
    uint32_t seq_id;
    uint32_t fwd_count;      // reads arriving in canonical (fwd) orientation
    uint8_t  damage_score;

    static constexpr uint64_t kMaxRecords = std::numeric_limits<uint32_t>::max();

    static uint32_t narrow(uint64_t v) {
        if (v > kMaxRecords)
            throw std::runtime_error(
                "derep: input exceeds 4.29 G reads — IndexEntry.record_index/count "
                "are uint32_t; widen them to uint64_t to support this input");
        return static_cast<uint32_t>(v);
    }

    IndexEntry() : record_index(0), count(1), seq_id(0), fwd_count(0), damage_score(0) {}
    explicit IndexEntry(uint64_t idx)
        : record_index(narrow(idx)), count(1), seq_id(0), fwd_count(0), damage_score(0) {}
};

// 2-bit packed sequence arena. ~4× memory reduction vs ASCII.
// Non-ACGT bases are encoded as A=0 and the sequence is flagged ineligible
// so Phase 3 skips it.
struct SeqArena {
    BlockBytes             packed;
    ChunkedVec<uint64_t>   offsets;
    ChunkedVec<uint16_t>   lengths;
    ChunkedVec<uint8_t>    eligible;  // 1 byte/read, no proxy bit-extract

    uint32_t append(const std::string& seq) {
        if (seq.size() > 65535u)
            throw std::runtime_error("Sequence too long for arena (>65535 bp)");
        if (offsets.size() >= static_cast<size_t>(std::numeric_limits<uint32_t>::max()))
            throw std::runtime_error("SeqArena overflow: more than 4 G unique sequences");
        uint32_t id    = static_cast<uint32_t>(offsets.size());
        uint16_t L     = static_cast<uint16_t>(seq.size());
        int      nbytes = (L + 3) / 4;
        uint64_t off   = packed.alloc(static_cast<uint64_t>(nbytes));
        offsets.push_back(off);
        lengths.push_back(L);
        uint8_t* dst = packed.at(off);
        bool ok = true;
        int i = 0, byte = 0;
        while (i < L) {
            uint8_t v = 0;
            for (int lane = 0; lane < 4 && i < L; ++lane, ++i) {
                uint8_t b = kEnc2bit[static_cast<uint8_t>(seq[i])];
                if (b == 0xFFu) { ok = false; b = 0; }
                v |= static_cast<uint8_t>(b << (6 - 2 * lane));
            }
            dst[byte++] = v;
        }
        eligible.push_back(ok ? uint8_t{1} : uint8_t{0});
        return id;
    }

    uint32_t append_chars(const char* data_in, int L) {
        if (L > 65535)
            throw std::runtime_error("Sequence too long for arena (>65535 bp)");
        if (offsets.size() >= static_cast<size_t>(std::numeric_limits<uint32_t>::max()))
            throw std::runtime_error("SeqArena overflow: more than 4 G unique sequences");
        uint32_t id    = static_cast<uint32_t>(offsets.size());
        int      nbytes = (L + 3) / 4;
        uint64_t off   = packed.alloc(static_cast<uint64_t>(nbytes));
        offsets.push_back(off);
        lengths.push_back(static_cast<uint16_t>(L));
        uint8_t* dst = packed.at(off);
        bool ok = true;
        int i = 0, byte = 0;
        while (i < L) {
            uint8_t v = 0;
            for (int lane = 0; lane < 4 && i < L; ++lane, ++i) {
                uint8_t b = kEnc2bit[static_cast<uint8_t>(data_in[i])];
                if (b == 0xFFu) { ok = false; b = 0; }
                v |= static_cast<uint8_t>(b << (6 - 2 * lane));
            }
            dst[byte++] = v;
        }
        eligible.push_back(ok ? uint8_t{1} : uint8_t{0});
        return id;
    }

    const uint8_t* data(uint32_t id)        const { return packed.at(offsets[id]); }
    uint16_t       length(uint32_t id)      const { return lengths[id]; }
    bool           is_eligible(uint32_t id) const { return eligible[id]; }
    size_t         size()                   const { return offsets.size(); }

    void decode_range(uint32_t id, int start, int count, uint8_t* out) const {
        const uint8_t* p = data(id);
        int i = 0;
        int pos = start;

        while (i < count && (pos & 3) != 0) {
            out[i++] = kDec2bit[(p[pos >> 2] >> (6 - 2 * (pos & 3))) & 0x3u];
            ++pos;
        }

        while (i + 4 <= count) {
            const auto& d = kDec4[p[pos >> 2]];
            std::memcpy(out + i, d.data(), 4);
            i += 4;
            pos += 4;
        }

        while (i < count) {
            out[i++] = kDec2bit[(p[pos >> 2] >> (6 - 2 * (pos & 3))) & 0x3u];
            ++pos;
        }
    }
};

// Raw-byte quality arena, parallel to SeqArena. Stores Phred+33 ASCII, written
// straight to a spill file in Pass 1 and served from it by pread() in Phase 3.
// The bytes are never resident.
//
// This was previously dense in RAM, on the reasoning "Phase 3 LR scoring reads
// qualities only at mismatch positions, so the random-access cost dominates
// pack/unpack savings — keep it simple and dense". The premise is correct and
// the conclusion does not follow from it: scoring touching only mismatch
// positions is precisely the reason the bytes do not belong in RAM.
//
// Measured on a 354,647,264-unique clay library: the byte store held 21.46 GB —
// the second largest structure in the run — to answer 3.7 M single-byte q_at()
// lookups (EdgeCandidate::mm holds at most two per edge). That is ~3,600
// resident bytes for every byte ever read. offsets+lengths stay in RAM (3.30 GB
// combined); only the byte store moves out.
//
// pread(), not mmap(): Phase 3 B1 is multi-threaded and pread is thread-safe
// (it carries its own offset, so there is no shared file position to race on).
// A mapping would fault a whole 4 KiB page per scattered lookup back into the
// process RSS — exactly the cost being removed. Page cache still absorbs the
// reads, but it is kernel-side and reclaimable under pressure.
//
// Byte-identical by construction: q_at() returns the same byte for EVERY id.
// It deliberately makes no attempt to predict WHICH ids get queried. Storing
// quality only for reads in an occupancy>=2 bundle is tempting and is WRONG —
// B1 discovers edges through FlatPairIndex k-mer seeds, so a child can pair
// with a parent from a different bundle, and any read wrongly excluded would
// silently score as kNoQual instead of failing.
//
// Indexed by the same uint32_t id returned by SeqArena.append(). Append must
// occur in lockstep with the seq arena.
class QualArena {
  public:
    ChunkedVec<uint64_t> offsets;
    ChunkedVec<uint16_t> lengths;

    QualArena() = default;
    QualArena(const QualArena&)            = delete;
    QualArena& operator=(const QualArena&) = delete;
    QualArena(QualArena&& o) noexcept { steal(o); }
    QualArena& operator=(QualArena&& o) noexcept {
        if (this != &o) { close_spill(); steal(o); }
        return *this;
    }
    ~QualArena() { close_spill(); }

    // Open the spill file. Call once, before Pass 1, only when Phase 3 will run.
    // Unlinked the moment it exists: the fd keeps it alive, so it cannot outlive
    // the process even on a crash and there is nothing to clean up afterwards.
    void open_spill(const std::string& dir) {
        std::string tmpl = dir + "/fqdup_qual.XXXXXX";
        std::vector<char> path(tmpl.begin(), tmpl.end());
        path.push_back('\0');
        fd_ = ::mkstemp(path.data());
        if (fd_ < 0)
            throw std::runtime_error("QualArena: cannot create quality spill file in " +
                                     dir + ": " + std::strerror(errno));
        ::unlink(path.data());
        buf_.reserve(kWriteBuf + 65536);
    }

    uint32_t append(const std::string& qual) {
        return append_chars(qual.data(), static_cast<int>(qual.size()));
    }

    uint32_t append_chars(const char* data_in, int L) {
        if (L > 65535)
            throw std::runtime_error("Quality too long for arena (>65535 bp)");
        uint32_t id = static_cast<uint32_t>(offsets.size());
        offsets.push_back(write_pos_);
        lengths.push_back(static_cast<uint16_t>(L));
        buf_.insert(buf_.end(), data_in, data_in + L);
        write_pos_ += static_cast<uint64_t>(L);
        if (buf_.size() >= kWriteBuf) flush();
        return id;
    }

    // Push a placeholder when the caller has no qual (e.g. .fa input).
    // Returns id; q_at() will yield kNoQual.
    uint32_t append_empty() {
        uint32_t id = static_cast<uint32_t>(offsets.size());
        offsets.push_back(write_pos_);
        lengths.push_back(0);
        return id;
    }

    // Flush the write buffer. MUST be called at the end of Pass 1: Phase 3 reads
    // through the fd, and anything still buffered would read back as zeroes.
    void seal() { flush(); }

    static constexpr uint8_t kNoQual = 0;  // Phred 0 → P(err)=1.0; LR will fall back to neutral

    // Phred+33 → integer Q at a single position. Bounds-checked: out-of-range
    // returns kNoQual rather than UB so Phase 3 short-interior fallbacks are safe.
    uint8_t q_at(uint32_t id, int pos) const {
        if (id >= lengths.size()) return kNoQual;
        if (lengths[id] == 0 || pos < 0 || pos >= lengths[id]) return kNoQual;
        const uint64_t off = offsets[id] + static_cast<uint64_t>(pos);
        uint8_t v;
        // Served from the prefetch cache when one is loaded (Phase 3): the bytes
        // were read once in file-offset order, so this is a memory lookup instead
        // of a scattered cold single-byte NFS pread. Falls back to pread for any
        // offset not prefetched.
        if (!pf_off_.empty()) {
            auto it = std::lower_bound(pf_off_.begin(), pf_off_.end(), off);
            v = (it != pf_off_.end() && *it == off)
                ? pf_byte_[static_cast<size_t>(it - pf_off_.begin())]
                : pread_raw(off);
        } else {
            v = pread_raw(off);
        }
        return v >= 33 ? static_cast<uint8_t>(v - 33) : kNoQual;
    }

    // Use one positional read for a full quality vector. Length bins may
    // be processed concurrently, so the file offset must remain private.
    void read_sequence(uint32_t id, std::string& out) const {
        out.resize(lengths[id]);
        size_t done = 0;
        while (done < out.size()) {
            const ssize_t n = ::pread(fd_, out.data() + done, out.size() - done,
                                      static_cast<off_t>(offsets[id] + done));
            if (n < 0 && errno == EINTR) continue;
            if (n <= 0) throw std::runtime_error("Incomplete derep quality spill");
            done += static_cast<size_t>(n);
        }
    }

    // Prefetch the raw spill bytes for a set of (id,pos) accesses into a resident
    // cache, read ONCE in ascending file-offset order. Replaces the millions of
    // scattered cold single-byte preads Phase 3 would otherwise issue (each a
    // syscall that serializes on one fd and stalls on flaky NFS) with a forward
    // sequential sweep the page cache / NFS readahead can serve cheaply. q_at()
    // returns the identical byte whether served from cache or pread, so output is
    // byte-identical. Accesses are filtered by the SAME guard q_at applies, so the
    // cache covers exactly the bytes q_at will fetch.
    void prefetch(const std::vector<std::pair<uint32_t, uint32_t>>& accesses) {
        pf_off_.clear();
        pf_byte_.clear();
        if (fd_ < 0 || accesses.empty()) return;
        std::vector<uint64_t> offs;
        offs.reserve(accesses.size());
        for (const auto& [id, pos] : accesses) {
            if (id >= lengths.size()) continue;
            if (lengths[id] == 0 || pos >= lengths[id]) continue;
            offs.push_back(offsets[id] + static_cast<uint64_t>(pos));
        }
        if (offs.empty()) return;
        std::sort(offs.begin(), offs.end());
        offs.erase(std::unique(offs.begin(), offs.end()), offs.end());
        pf_off_ = std::move(offs);
        pf_byte_.resize(pf_off_.size());
        // Coalesce accesses within kGap into one pread: bytes closer than a page
        // are cheaper to read together than as two syscalls, and the over-read is
        // bounded by kGap per gap. Wider gaps stay separate but still ascend, so
        // readahead keeps them warm.
        constexpr uint64_t kGap = 4096;
        std::vector<uint8_t> chunk;
        size_t i = 0, n = pf_off_.size();
        while (i < n) {
            uint64_t start = pf_off_[i], end = start + 1;
            size_t j = i + 1;
            while (j < n && pf_off_[j] - end < kGap) { end = pf_off_[j] + 1; ++j; }
            size_t len = static_cast<size_t>(end - start);
            chunk.resize(len);
            size_t got = 0;
            while (got < len) {
                ssize_t r = ::pread(fd_, chunk.data() + got, len - got,
                                    static_cast<off_t>(start + got));
                if (r < 0) { if (errno == EINTR) continue;
                    throw std::runtime_error(std::string("QualArena::prefetch pread: ") +
                                             std::strerror(errno)); }
                if (r == 0)
                    throw std::runtime_error("QualArena::prefetch: short read at offset " +
                                             std::to_string(start + got));
                got += static_cast<size_t>(r);
            }
            for (size_t k = i; k < j; ++k)
                pf_byte_[k] = chunk[static_cast<size_t>(pf_off_[k] - start)];
            i = j;
        }
    }

    uint16_t length(uint32_t id) const { return id < lengths.size() ? lengths[id] : 0; }
    size_t   size()              const { return offsets.size(); }

    // Resident bytes. The spilled byte store is deliberately absent.
    uint64_t bytes_resident() const {
        return offsets.bytes_alloc() + lengths.bytes_alloc();
    }
    uint64_t bytes_spilled() const { return write_pos_; }

  private:
    static constexpr size_t kWriteBuf = 8u << 20;  // 8 MiB

    void flush() {
        const uint8_t* p = buf_.data();
        size_t n = buf_.size();
        while (n) {
            ssize_t w = ::write(fd_, p, n);
            if (w < 0) {
                if (errno == EINTR) continue;
                throw std::runtime_error(std::string("QualArena: quality spill write failed: ") +
                                         std::strerror(errno));
            }
            p += w;
            n -= static_cast<size_t>(w);
        }
        buf_.clear();
    }

    void close_spill() {
        if (fd_ >= 0) ::close(fd_);
        fd_ = -1;
    }

    // Single raw byte at a file offset. Loud on short read: scoring an edge
    // against a quality we did not read is worse than aborting.
    uint8_t pread_raw(uint64_t off) const {
        uint8_t v = 0;
        ssize_t n;
        do { n = ::pread(fd_, &v, 1, static_cast<off_t>(off)); } while (n < 0 && errno == EINTR);
        if (n != 1)
            throw std::runtime_error("QualArena: quality spill read failed at offset " +
                                     std::to_string(off) + ": " +
                                     (n < 0 ? std::strerror(errno) : "short read"));
        return v;
    }

    void steal(QualArena& o) {
        offsets    = std::move(o.offsets);
        lengths    = std::move(o.lengths);
        buf_       = std::move(o.buf_);
        pf_off_    = std::move(o.pf_off_);
        pf_byte_   = std::move(o.pf_byte_);
        fd_        = o.fd_;
        write_pos_ = o.write_pos_;
        o.fd_        = -1;
        o.write_pos_ = 0;
    }

    std::vector<uint8_t> buf_;
    // Prefetch cache: sorted file offsets and their raw bytes, filled by
    // prefetch(). Empty outside Phase 3, so q_at() preads as before.
    std::vector<uint64_t> pf_off_;
    std::vector<uint8_t>  pf_byte_;
    uint64_t             write_pos_ = 0;
    int                  fd_        = -1;
};

struct FlatPairIndex {
    std::vector<uint64_t> keys;
    std::vector<uint32_t> offsets;
    std::vector<uint32_t> ids;

    // Open-addressing directory over `keys`, indexed by key (keys are already
    // mixed by the projection hash or pair_key, so the low bits are uniform — no re-hash).
    // Each slot stores the key INLINE alongside idx_plus1 (ki+1 into
    // keys/offsets; 0 = empty). Built once after the CSR is filled, read-only
    // during parallel B1. Inlining the key means a probe reads a single cache
    // line — the previous slots[h]→keys[s-1] pair was TWO dependent cold loads
    // (the 34% child-query cost). The found idx and ids[] emission order are
    // identical, so dedup output is byte-for-byte unchanged.
    // Slot stores a 32-bit fingerprint (key>>32) instead of the full 64-bit key:
    // 8B/slot vs the 16B a {u64,u32} pays after alignment padding, halving `dir`.
    // The low bits of `key` drive the bucket; the high 32 bits are an independent
    // fingerprint. A fp match is only a candidate — query() verifies keys[idx]==key
    // (one load into the resident keys[]) before emitting, so fingerprint collisions
    // cost an extra probe, never an extra candidate. Output is byte-for-byte
    // unchanged. keys[] is already resident, so verification adds no new structure.
    struct Slot {
        uint32_t fp;          // key >> 32; valid only when idx_plus1 != 0
        uint32_t idx_plus1;   // 0 = empty; real idx 0 maps to idx_plus1 == 1
    };
    std::vector<Slot> dir;
    uint64_t slot_mask = 0;

    void build_directory() {
        size_t cap = 8;
        while (cap < keys.size() * 2) cap <<= 1;
        slot_mask = cap - 1;
        dir.assign(cap, Slot{0, 0});
        for (size_t ki = 0; ki < keys.size(); ++ki) {
            size_t h = keys[ki] & slot_mask;
            while (dir[h].idx_plus1) h = (h + 1) & slot_mask;
            dir[h] = Slot{static_cast<uint32_t>(keys[ki] >> 32),
                          static_cast<uint32_t>(ki + 1)};
        }
    }

    // A hit returns the two adjacent CSR offsets. The directory is immutable
    // for the lifetime of a length shard, including during parallel queries.
    const uint32_t* range(uint64_t key) const {
        const uint32_t fp = static_cast<uint32_t>(key >> 32);
        for (size_t h = key & slot_mask;; h = (h + 1) & slot_mask) {
            const Slot& sl = dir[h];
            if (!sl.idx_plus1) return nullptr;
            if (sl.fp == fp && keys[sl.idx_plus1 - 1] == key)
                return offsets.data() + sl.idx_plus1 - 1;
        }
    }

    template <typename F>
    void query(uint64_t key, F&& fn) const {
        if (const auto* r = range(key))
            for (uint32_t i = r[0]; i < r[1]; ++i) fn(ids[i]);
    }
};

}  // namespace fqdup::derep_detail
