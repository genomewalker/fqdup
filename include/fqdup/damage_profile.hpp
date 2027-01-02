#pragma once

// DamageProfile and the LSD helpers live in libtaph (taph/damage_profile.hpp) with the
// library profiler that fits them. fqdup's derep/extend/split use them through these
// aliases; the estimators below are fqdup's own.

#include <memory>
#include <string_view>
#include "fqdup/logger.hpp"
#include "taph/damage_profile.hpp"

using taph::kOxChannelZDetect;
using taph::LsdLlrBinAccum;
using taph::LsdClassifyParams;
using taph::LengthBinOptions;
using taph::lsd_llr_score;
using taph::lsd_classify_read;
using taph::lsd_accumulate;
using taph::lsd_accumulate_soft;
using taph::compute_lsd_edges;
using taph::LSD_L_MIN;
using taph::LSD_L_MAX;
using taph::LSD_HIST_BINS;
using taph::LSD_MIN_READS_PER_BIN;
using taph::lsd_hist_bin;
using taph::Damage3PrimeMode;
using taph::make_lsd_classify_params;
using taph::LsdPrebuilt;
using DamageProfile                 = taph::BulkDamageProfile;
using LengthBinDamageProfile        = taph::LengthBinDamageProfile;
using LengthStratifiedDamageProfile = taph::LengthStratifiedDamageProfile;

// Run deamination damage estimation on a FASTQ file and return a populated DamageProfile.
// max_reads: stop after this many reads (0 = use all reads).
DamageProfile estimate_damage(
    const std::string& path,
    double mask_threshold,
    taph::SampleDamageProfile::LibraryType forced_lib =
        taph::SampleDamageProfile::LibraryType::UNKNOWN,
    int64_t max_reads = 0);

// ── Unified estimation + adapter/hexamer QC -----------------------------------
// T6.2: shared damage path used by `damage`, `derep`, and `extend` subcommands.

enum class DamageClipPolicy { Off, ReportOnly, Refit };

struct DamageEstimateOptions {
    double  mask_threshold      = 0.05;
    taph::SampleDamageProfile::LibraryType forced_lib =
        taph::SampleDamageProfile::LibraryType::UNKNOWN;
    int64_t max_reads           = 0;
    size_t  threads             = 1;
    bool    qc_enabled          = true;
    int64_t adapter_scan_reads  = 1'000'000;
    DamageClipPolicy clip_policy = DamageClipPolicy::ReportOnly;
    // T6.2 fix (Bug 2): when true, run the input scan and populate QC tables
    // but skip the deamination damage-fit emission — DamageProfile returned has
    // enabled=false and all zeros. Callers that want QC without committing
    // to damage-aware hashing (the common derep default) should set this.
    bool    skip_deam_fit       = false;
};

struct DamageQcReport {
    bool                       enabled              = false;
    bool                       profile_clipped      = false;
    int64_t                    adapter_reads_scanned = 0;
    taph::AdapterStubs         adapter;
    taph::HexStats             hex_stats;
    taph::LibraryQcFlags       flags;
    taph::PreservationSummary  preservation;
    double                     short_read_frac      = 0.0;
    std::vector<std::string>   flag_names;
};

struct DamageEstimate {
    DamageProfile  profile;
    DamageQcReport qc;
    // Log-length histogram accumulated during the primary scan.
    // Passed as prebuilt_hist to estimate_damage_by_length() to skip its
    // own histogram sub-pass (saves one full file read).
    std::vector<uint64_t> lsd_hist;
    // Total records READ in the scan (incl. length-filtered short reads). Equals max_reads
    // when the cap bound the scan -> more reads exist; < max_reads means EOF was reached.
    // Used to decide full-depth escalation without being fooled by short-read filtering.
    int64_t reads_seen = 0;
};

// Report mode can share an existing read stream. Call observe in raw
// input order, then accumulate each sampled sequence once before RC.
// Each worker owns a distinct slot across batches. Finish after joining.
class DamageReportSample {
    struct State;
    std::unique_ptr<State> state_;
public:
    explicit DamageReportSample(const DamageEstimateOptions& opts);
    ~DamageReportSample();
    bool observe(const std::string& seq);
    void accumulate(std::string_view seq, size_t worker);
    DamageEstimate finish(const std::string& path);
};

DamageEstimate estimate_damage_with_qc(const std::string& path,
                                       const DamageEstimateOptions& opts);
   // when set, skip FASTQ reader entirely

// Stripped-down per-bin T/TC accumulator for DamageSplitModel.
// Avoids all CpG/oxoG/base-composition tracking and eliminates log() calls from
// the read loop by precomputing additive LLR coefficients from the bulk model.
// Use instead of estimate_damage_by_length() when only the split model is needed.
struct DamageSplitModel;
DamageSplitModel estimate_damage_split_model(
    const std::string& path,
    const DamageProfile& bulk,
    const std::vector<uint64_t>* prebuilt_hist = nullptr,
    int n_workers = 4, int min_length = 0, int max_length = 0);

// FQDM files include diagnostic length bins. Read classification uses the
// sample-level fit stored in fallback, including when bins are present.
struct DamageSplitModel {
    struct Bin {
        int   lo = 0, hi = 0;
        bool  ss_mode = false;
        // lod_T[i] = log(p_dam[i] / p_und[i])   (observe T at 5' pos i → ancient)
        // lod_C[i] = log((1-p_dam[i])/(1-p_und[i])) (observe C → modern)
        std::array<float, LengthBinDamageProfile::N_POS> lod5_T{};
        std::array<float, LengthBinDamageProfile::N_POS> lod5_C{};
        std::array<float, LengthBinDamageProfile::N_POS> lod3_T{};
        std::array<float, LengthBinDamageProfile::N_POS> lod3_C{};
        // FQDM compatibility fields mirror the 5' estimates. This pass does not fit CpG separately.
        std::array<float, LengthBinDamageProfile::N_POS> lod5_T_cpg{};
        std::array<float, LengthBinDamageProfile::N_POS> lod5_C_cpg{};
    };

    std::vector<Bin> bins;
    DamageProfile    fallback;
};
