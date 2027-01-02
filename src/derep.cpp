#include "extension_groups.hpp"
#include "fqdup/profile_cli.hpp"
#include <sys/stat.h>
#include "cli_help.hpp"
#include "named_arg.hpp"
// derep.cpp
// Single-file FASTQ deduplication with damage-aware hashing and PCR error correction.
// Operates on sorted originals, optionally grouped by extension first.
//
// ID joins require sorted input. Merge evidence follows physical row order.
//
// Strategy:
//   Pass 0 (optional): Estimate ancient DNA damage parameters from input
//   Pass 1: Stream input, build hash → position index with damage masking
//   Phase 3 (optional): PCR error correction via 4-way pigeonhole H≤2 Hamming search
//   Pass 2: Stream again, write representative unique records
//
// Memory: ~16 bytes per input record + seq arena if --error-correct is used.

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <future>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <string_view>
#include <thread>
#include <unordered_map>
#include <vector>
#include <zlib.h>

#include "taph/frame_selector_decl.hpp"

#ifdef __AVX2__
#include <immintrin.h>
#endif

#ifdef __linux__
#include <malloc.h>
#endif

#ifdef __GLIBC__
extern "C" {
    int mallctl(const char *name, void *oldp, size_t *oldlenp,
                void *newp, size_t newlen) __attribute__((weak));
}
#endif

#include "fqdup/lr_score.hpp"
#include "fqdup/errcor_empirical.hpp"
#include "fqdup/bundle_key.hpp"

// fastq_common.hpp provides: FastqRecord, FastqReader, FastqReaderIgzip,
// FastqWriter, SequenceFingerprint, SequenceFingerprintHash, canonical_hash,
// revcomp, trim_id, shell_escape_path, GZBUF_SIZE — all in anonymous namespace.
#include "fqdup/cluster_format.hpp"
#include "fqdup/version.hpp"
#include "fqdup/damage_profile.hpp"
#include "fqdup/fastq_common.hpp"
#include "fqdup/logger.hpp"
#include "flat_hash_map.hpp"
#include "derep_detail/sharded_index.hpp"

#include "derep_detail/encoding.hpp"
#include "derep_detail/packed_ops.hpp"
#include "derep_detail/projection.hpp"
#include "derep_detail/arena.hpp"
#include "derep_detail/oriented.hpp"
#include "derep_detail/mate_guard.hpp"
#include "derep_detail/pair_links.hpp"
#include "derep_detail/capture_evidence.hpp"
#include "derep_detail/damage_keys.hpp"
#include "derep_detail/banded_ed.hpp"
#include "derep_detail/syncmer_index.hpp"
#include "derep_detail/b3_deam_merge.hpp"
#include "fqdup/syncmer.hpp"

// All file-local types are in an anonymous namespace to give their member
// functions internal linkage, avoiding ODR violations with other TUs.
namespace cf = fqdup::clusterfmt;

namespace {

using namespace fqdup::derep_detail;

// ============================================================================
// DerepEngine — single-file two-pass deduplication
// ============================================================================

// Detect replacement or mutation of the regular input across the two reads.
// Row counts alone cannot detect an equal-size replacement.
struct InputSnapshot {
    struct stat initial{};
    explicit InputSnapshot(const std::string& path) {
        if (::stat(path.c_str(), &initial))
            throw std::runtime_error("Cannot stat input: " + path);
        if (!S_ISREG(initial.st_mode) && path != "/dev/null")
            throw std::invalid_argument("derep needs a replayable regular input: " + path);
    }
    void verify(const std::string& path) const {
        if (!S_ISREG(initial.st_mode)) return;
        struct stat now{};
        if (::stat(path.c_str(), &now) || initial.st_dev != now.st_dev ||
            initial.st_ino != now.st_ino || initial.st_size != now.st_size ||
            initial.st_mtime != now.st_mtime || initial.st_ctime != now.st_ctime
#ifdef __linux__
            || initial.st_mtim.tv_nsec != now.st_mtim.tv_nsec
            || initial.st_ctim.tv_nsec != now.st_ctim.tv_nsec
#endif
        ) throw std::runtime_error("Input changed during derep: " + path);
    }
};

// Keep old destinations reachable until the whole batch publishes. This
// handles a late rename error, not a process crash across filesystems.
static void publish_outputs(std::initializer_list<std::pair<profile_cli::PendingOutput*,
                                                            std::string>> files) {
    namespace fs = std::filesystem;
    struct Target {
        profile_cli::PendingOutput* file;
        fs::path destination, backup;
        bool published = false;
    };
    std::vector<Target> targets;
    targets.reserve(files.size());
    try {
        for (const auto& [file, dest] : files) {
            if (file->path() == dest) continue;  // unset or device
            targets.push_back({file, dest, {}});
            if (fs::exists(dest)) {
                const auto backup = fs::path(file->path()).parent_path() / "previous";
                const auto path = backup == file->path() ? backup.parent_path() / "previous.1" : backup;
                fs::create_hard_link(dest, path);
                targets.back().backup = path;
            }
        }
        for (auto& t : targets) {
            t.file->publish();
            t.published = true;
        }
    } catch (...) {
        for (const auto& t : targets) {
            std::error_code ec;
            if (t.published) {
                if (t.backup.empty()) fs::remove(t.destination, ec);
                else fs::rename(t.backup, t.destination, ec);
            } else if (!t.backup.empty()) fs::remove(t.backup, ec);
            if (ec) std::cerr << "Cannot roll back " << t.destination
                              << " (backup " << t.backup << ") " << ec.message() << '\n';
        }
        throw;
    }
    for (const auto& t : targets) if (!t.backup.empty()) {
        std::error_code ec;
        fs::remove(t.backup, ec);
        if (ec) log_warn("Old output remains at " + t.backup.string());
    }
}

class Phase3Runner;  // re-parents phase3_error_correct's body (phase3_runner.hpp)

class DerepEngine {
    friend class Phase3Runner;
public:
    DerepEngine(bool use_revcomp, bool write_clusters,
                const DamageProfile& profile = DamageProfile{},
                const ErrCorParams& errcor = ErrCorParams{},
                bool /*errcor_mode_explicit*/ = false,
                bool bucket_cap_explicit = false,
                std::string fqcl_path = "",
                std::string input_fastq = "",
                std::string prior_fqcl_path = "")
        : use_revcomp_(use_revcomp), write_clusters_(write_clusters),
          profile_(profile), errcor_(errcor),
          bucket_cap_explicit_(bucket_cap_explicit),
          fqcl_path_(std::move(fqcl_path)),
          fqcl_input_fastq_(std::move(input_fastq)),
          prior_fqcl_path_(std::move(prior_fqcl_path)),
          total_reads_(0), errcor_absorbed_(0), n_unique_clusters_(0) {}

    // Where the Phase-3 quality spill lives. $TMPDIR when set — on this cluster it
    // points at node-local scratch, and /tmp does not persist across nodes (so it is
    // never used as a fallback). Otherwise sit next to the INPUT: it is a real file in
    // a writable directory holding this run's data, whereas the output may be a
    // non-writable special path (e.g. -o /dev/null, whose directory is /dev). If the
    // input's directory is not writable, open_spill raises a clear error and the caller
    // sets TMPDIR. The file is unlinked as soon as it is created (arena.hpp), so nothing
    // is left behind even if the run dies.
    static std::string spill_dir(const std::string& in_path) {
        if (const char* t = std::getenv("TMPDIR"))
            if (*t) return std::string(t);
        const auto slash = in_path.find_last_of('/');
        return slash == std::string::npos ? std::string(".") : in_path.substr(0, slash);
    }

    using clk = std::chrono::steady_clock;
    static std::string fmt_secs(clk::duration d) {
        char b[64];
        std::snprintf(b, sizeof(b), "%.1f s", std::chrono::duration<double>(d).count());
        return b;
    }

    void build_index(const std::string& in_path, DamageReportSample* sample) {
        log_info("=== Two-pass single-file deduplication ===");
        if (!prior_fqcl_path_.empty()) load_prior_fqcl(prior_fqcl_path_);
        log_info("Pass 1: Build lightweight index");
        // The "Decompression: ..." line moved into pass1(), where the reader actually
        // exists. Here it was derived from #ifdef HAVE_RAPIDGZIP -- whether rapidgzip was
        // COMPILED IN, not whether it was SELECTED -- so it printed "rapidgzip" on every
        // ISA-L run. make_fastq_reader() has defaulted to ISA-L since d1f732d.

        // Phase-3 qualities are spilled, not held: 21.46 GB of Phred bytes on the
        // 354 M-unique clay library existed to serve ~3.7 M single-byte q_at()
        // lookups. Opened only when Phase 3 will actually run, since that is the
        // only consumer (the emit pass re-reads qualities from the input).
        if (errcor_.enabled) qual_arena_.open_spill(spill_dir(in_path));

        auto t_pass1_begin = clk::now();
        pass1(in_path, sample);
        std::vector<uint32_t>().swap(group_counts_);
        if (errcor_.enabled) qual_arena_.seal();
        auto t_pass1_end = clk::now();
        log_info(std::string(sample ? "Phase timer: Pass 1 + QC accumulation = " : "Phase timer: Pass 1 = ")
                 + fmt_secs(t_pass1_end - t_pass1_begin));
        if (errcor_.enabled)
            log_info("Quality spill: " +
                     std::to_string(qual_arena_.bytes_spilled() / (1024ull * 1024ull)) +
                     " MB on disk, " +
                     std::to_string(qual_arena_.bytes_resident() / (1024ull * 1024ull)) +
                     " MB resident (offsets+lengths)");
    }

    void resolve_and_write(const std::string& in_path, const std::string& out_path,
                           const std::string& cluster_path, const DamageProfile& profile,
                           std::string qc_json, std::string library_type) {
        // Report mode learns the complete profile during indexing. Even
        // without masking, correction and FQCL use its strand and mask data.
        profile_ = profile;
        qc_json_ = std::move(qc_json);
        library_type_resolved_ = std::move(library_type);
        const auto slots = index_.bucket_count();
        const auto slots_mib = slots * sizeof(std::pair<SequenceFingerprint, IndexEntry>) >> 20;
        log_info("Index: " + std::to_string(slots) + " slots (" +
                 std::to_string(slots_mib) + " MiB key/value capacity, excluding overhead) for " +
                 std::to_string(total_reads_) + " reads");

        if (errcor_.enabled) {
            // Pass 1 has fixed the unique count, and Phase 3 has not allocated yet:
            // the only point where the run can refuse a doomed peak cheaply.
            preflight_memory();

            // Compute D_eff from duplication ratio.  Used both for PCR rate estimation
            // and coverage regime auto-detection.
            // Under PCR kinetics: D_eff = log2(total_reads / unique_reads).
            // This is exact for uniform amplification; a lower bound when starting
            // copy number varies (conservative: under-estimates errors, avoids
            // false absorptions).
            double d_eff = 0.0;
            if (total_reads_ > index_.size() && index_.size() > 0) {
                d_eff = std::log2(static_cast<double>(total_reads_) /
                                  static_cast<double>(index_.size()));
            }
            if (!errcor_.quality_families && errcor_.pcr_rate == 0.0 &&
                errcor_.pcr_phi > 0.0 && d_eff > 0.0) {
                errcor_.pcr_rate = errcor_.pcr_phi * d_eff;
                log_info("Phase 3: D_eff=" +
                         std::to_string(d_eff).substr(0, 5) +
                         " estimated from duplication ratio " +
                         std::to_string(total_reads_) + "/" +
                         std::to_string(index_.size()) +
                         " (use --pcr-cycles for explicit value)");
            }

            log_info(errcor_.oriented_families ? "Phase 3: oriented families" :
                     errcor_.quality_families ? "Phase 3: automatic quality families"
                                              : "Phase 3: parent-centric mismatch pattern detection");
            auto t_p3_begin = clk::now();
            phase3_error_correct();
            log_info("Phase timer: Phase 3 = " + fmt_secs(clk::now() - t_p3_begin));
        }

        // Free arena_ + qual_arena_ — only needed for phase3, not pass2.
        { SeqArena  empty; std::swap(arena_,      empty); }
        { QualArena empty; std::swap(qual_arena_, empty); }

        // Return freed phase3 structures (build_map, shards, id_count, acc_count)
        // to the OS before pass2 allocates records_to_write.  Without this,
        // jemalloc holds freed pages in its arenas and they count toward RSS.
#ifdef __linux__
        if (mallctl != nullptr) {
            try {
                mallctl("thread.tcache.flush", nullptr, nullptr, nullptr, 0);
                mallctl("arena.0.purge", nullptr, nullptr, nullptr, 0);
            } catch (...) {}
        }
        malloc_trim(0);
#endif

        log_info("Pass 2: Write unique records");

        auto t_pass2_begin = clk::now();
        pass2(in_path, out_path, cluster_path);
        log_info("Phase timer: Pass 2 = " + fmt_secs(clk::now() - t_pass2_begin));

        print_stats();
    }

private:
    // Thread-safe canonical hash: all scratch is passed in, so worker threads
    // may call it concurrently during parallel Pass-1. Byte-identical to the
    // former member body (same LUTs, same masking, same canonical tiebreak).
    static XXH128_hash_t compute_hash_impl(std::string_view seq,
                                           const DamageProfile& profile,
                                           bool use_revcomp, bool& is_forward,
                                           std::vector<char>& s1, std::vector<char>& s2) {
        int L = static_cast<int>(seq.size());
        if (profile.enabled) {
            if (s1.size() < seq.size()) s1.resize(seq.size());
            if (s2.size() < seq.size()) s2.resize(seq.size());
            apply_damage_mask_inplace(seq, profile, s1.data());
            XXH128_hash_t h1 = XXH3_128bits(s1.data(), L);
            if (!use_revcomp) { is_forward = true; return h1; }
            for (int i = 0; i < L; ++i)
                s2[i] = static_cast<char>(
                    lut::kCompCase[static_cast<unsigned char>(seq[L - 1 - i])]);
            for (int i = 0; i < L; ++i) {
                char cu = static_cast<char>(lut::kUpper[static_cast<unsigned char>(s2[i])]);
                bool in_5zone = (i         < DamageProfile::MASK_POSITIONS) && profile.mask_pos[i];
                bool in_3zone = (L - 1 - i < DamageProfile::MASK_POSITIONS) && profile.mask_pos[L - 1 - i];
                if (profile.ss_mode) {
                    if ((in_5zone || in_3zone) && (cu == 'C' || cu == 'T')) s2[i] = '\x01';
                    else if ((in_5zone || in_3zone) && (cu == 'G' || cu == 'A')) s2[i] = '\x02';
                } else {
                    if (in_5zone && (cu == 'C' || cu == 'T')) s2[i] = '\x01';
                    else if (in_3zone && (cu == 'G' || cu == 'A')) s2[i] = '\x02';
                }
            }
            XXH128_hash_t h2 = XXH3_128bits(s2.data(), L);
            is_forward = (h1.high64 < h2.high64 ||
                          (h1.high64 == h2.high64 && h1.low64 <= h2.low64));
            return is_forward ? h1 : h2;
        }
        XXH128_hash_t h1 = XXH3_128bits(seq.data(), seq.size());
        if (!use_revcomp) { is_forward = true; return h1; }
        if (s1.size() < seq.size()) s1.resize(seq.size());
        for (int i = 0; i < L; ++i)
            s1[i] = static_cast<char>(
                lut::kCompCase[static_cast<unsigned char>(seq[L - 1 - i])]);
        XXH128_hash_t h2 = XXH3_128bits(s1.data(), L);
        is_forward = (h1.high64 < h2.high64 ||
                      (h1.high64 == h2.high64 && h1.low64 <= h2.low64));
        return is_forward ? h1 : h2;
    }

    XXH128_hash_t compute_hash(const std::string& seq, bool& is_forward) const {
        return compute_hash_impl(seq, profile_, use_revcomp_, is_forward,
                                 scratch1_, scratch2_);
    }

    // Count terminal damage markers: T at masked 5' positions + A at masked 3' positions.
    // Higher score = more terminal deamination signal = more likely to be authentic ancient DNA.
    // Used to select the most-damaged read as cluster representative, maximising the
    // damage signal in the output.

    static uint8_t compute_damage_score(std::string_view seq,
                                        const DamageProfile& prof) {
        int score = 0;
        int L = static_cast<int>(seq.size());
        for (int p = 0; p < DamageProfile::MASK_POSITIONS && p < L; ++p) {
            if (!prof.mask_pos[p]) continue;
            if (lut::kUpper[static_cast<unsigned char>(seq[p])]     == 'T') ++score;
            if (lut::kUpper[static_cast<unsigned char>(seq[L-1-p])] == 'A') ++score;
        }
        return static_cast<uint8_t>(std::min(score, 255));
    }

    // v1 hashes the exact FASTQ fields written in pass 2. Newlines delimit
    // fields unambiguously. Neither the canonical root nor the masked hash
    // identifies an emitted row (notably for N, reverse strands and swaps).
    XXH128_hash_t representative_hash(const FastqRecord& rec) {
        rep_scratch_.assign(rec.header);
        rep_scratch_.push_back('\n');
        rep_scratch_.append(rec.seq);
        rep_scratch_.push_back('\n');
        rep_scratch_.append(rec.qual);
        return XXH3_128bits(rep_scratch_.data(), rep_scratch_.size());
    }

    static constexpr char kRepPrefix[] = "fqdup:rep:v1:";

    static std::string representative_id(XXH128_hash_t h) {
        char hex[33];
        std::snprintf(hex, sizeof(hex), "%016llx%016llx",
                      static_cast<unsigned long long>(h.high64),
                      static_cast<unsigned long long>(h.low64));
        return std::string(kRepPrefix) + hex;
    }

    static SequenceFingerprint prior_key(const cf::ClusterRecord& rec) {
        constexpr size_t prefix = sizeof(kRepPrefix) - 1;
        if (rec.member_ids.empty() || rec.member_ids.front().size() != prefix + 32 ||
            rec.member_ids.front().compare(0, prefix, kRepPrefix) != 0)
            throw std::runtime_error("--prior-fqcl: missing v1 representative identity, regenerate history");
        auto half = [](const char* start) {
            uint64_t value = 0;
            auto result = std::from_chars(start, start + 16, value, 16);
            if (result.ec != std::errc{} || result.ptr != start + 16)
                throw std::runtime_error("--prior-fqcl: invalid representative identity");
            return value;
        };
        const char* hex = rec.member_ids.front().data() + prefix;
        XXH128_hash_t hash{};
        hash.high64 = half(hex);
        hash.low64 = half(hex + 16);
        return SequenceFingerprint(hash, rec.parent_seq_len);
    }

    void load_prior_fqcl(const std::string& path) {
        cf::Reader rdr(path);
        prior_counts_.reserve(rdr.n_clusters());
        cf::ClusterRecord rec;
        for (std::uint64_t i = 0; i < rdr.n_clusters(); ++i) {
            rdr.read_cluster(i, rec);
            if (rec.cluster_id != i || rec.n_members == 0)
                throw std::runtime_error("--prior-fqcl: invalid cluster ordinal or zero weight");
            if (!prior_counts_.emplace(prior_key(rec), rec.n_members).second)
                throw std::runtime_error("--prior-fqcl: duplicate representative identity");
        }
        log_info("Prior fqcl loaded: " + std::to_string(rdr.n_clusters()) + " representatives");
    }

    uint32_t consume_prior(const FastqRecord& rec, XXH128_hash_t hash, uint64_t row) {
        auto it = prior_counts_.find(SequenceFingerprint(hash, rec.seq.size()));
        if (it == prior_counts_.end())
            throw std::runtime_error("--prior-fqcl: unmatched or repeated input row " +
                                     std::to_string(row + 1));
        const uint32_t weight = it->second;
        prior_counts_.erase(it);
        return weight;
    }

    // Insertion order is arena order. A damage swap changes only the
    // emitted identity, not the canonical sequence used for correction.
    void remember_representative(const IndexEntry& entry, bool inserted,
                                 uint64_t row, XXH128_hash_t hash) {
        if (inserted) {
            fqcl_reps_.push_back(hash);
            fqcl_weights_.push_back(entry.count);
        } else {
            if (entry.record_index == row) fqcl_reps_.at(entry.seq_id) = hash;
            fqcl_weights_.at(entry.seq_id) = entry.count;
        }
    }

    // index_ slot = sherwood_v3_entry<pair<SequenceFingerprint,IndexEntry>> = 64 B.
    // At ska's default max_load_factor 0.5 a 355 M-unique library needs 2^30 slots
    // = 68.7 GB, only 33 % occupied — ~46 GB of empty table, the single largest term
    // in the derep peak (measured: 68.7 of 179 GB VmHWM). Robin-hood probing holds up
    // well past 0.5, so raise the ceiling and let 355 M entries live in 2^29 slots
    // (34.4 GB, load 0.66).
    //
    // Must be applied via rehash(), NOT reserve(): flat_hash_map.hpp:805 sizes
    // reserve() with min(0.5, _max_load_factor), so reserve() silently ignores any
    // load factor above 0.5. rehash() (…:626) and the growth check (…:827) both
    // honour it.
    //
    // Byte-identical: index_ is iterated at two sites, and neither lets slot order
    // reach the output. pass2 sorts the iterated result by record_index immediately.
    // Phase 3 (phase3_error_correct.inc, index_.for_each) writes only indexed slots
    // -- id_count[seq_id], id_fwd_count[seq_id], seq_entry[seq_id] -- so each entry
    // lands in its own cell and the visit order is irrelevant. Any layout/load-factor
    // change is therefore output-neutral; adding an order-DEPENDENT iteration (an
    // accumulation, a first-wins, a push_back) would break that and the gold md5s.
    static constexpr float kIndexMaxLoad = 0.75f;

    void pass1(const std::string& in_path, DamageReportSample* sample) {
        index_.max_load_factor(kIndexMaxLoad);

        // Pre-reserve the hash map based on input file size. Without this,
        // ska::flat_hash_map regrows ~26 times to reach 100M entries, and each
        // regrow is a full re-hash of the existing data. On a 6.3 GB compressed
        // input this single change saves ~30 minutes of wall time.
        //
        // The arenas need no equivalent: they are block-chunked (arena.hpp), so
        // growth appends a block rather than reallocating, and an estimate this
        // rough would only mislead them. It is necessarily rough — the number of
        // *unique* reads depends on the duplication rate, which is not knowable
        // before Pass 1 runs. On the clay libraries it lands 1.7× low.
        //
        // Estimate: ~250 B per uncompressed FASTQ record (typical aDNA SE).
        // Compressed gz is ~5×, so compressed_bytes / 50 ≈ records.
        // Use 0.6× safety factor.
        try {
            std::error_code ec;
            auto fsize = std::filesystem::file_size(in_path, ec);
            if (!ec && fsize > 0) {
                bool gz = in_path.size() >= 3 &&
                          in_path.compare(in_path.size() - 3, 3, ".gz") == 0;
                size_t est_records = gz ? static_cast<size_t>(fsize / 50)
                                        : static_cast<size_t>(fsize / 250);
                est_records = static_cast<size_t>(est_records * 0.6);
                est_records = std::min(est_records, size_t{500'000'000});
                if (est_records >= 100'000) {
                    log_info("Pass 1: pre-reserving index capacity for ~" +
                             std::to_string(est_records) +
                             " entries (heuristic from input size " +
                             std::to_string(fsize / (1024 * 1024)) + " MB)");
                    index_.rehash(static_cast<size_t>(
                        std::ceil(est_records / static_cast<double>(kIndexMaxLoad))));
                }
            }
        } catch (...) {
            // reserve is best-effort; any failure just means we fall back to
            // the regrow path.
        }

        // Parallel Pass-1 offloads the pure per-read work (canonical hash, RC
        // build, damage score) to a worker pool; a single committer replays the
        // exact serial insert in record order -> byte-identical index_/arena_.
        // Disabled when a cluster file prior is loaded (that path needs raw seq
        // in the committer) or when only one thread is available.
        const unsigned n_threads = errcor_.threads;
        bool want_par = n_threads > 1 && prior_fqcl_path_.empty();
        if (const char* e = std::getenv("FQDUP_PASS1_SERIAL"))
            if (e[0] == '1') want_par = false;

        if (!errcor_.mate_evidence.empty()) mate_guard_ = std::make_unique<MateGuard>(errcor_.mate_evidence);
        else if (!errcor_.mate1.empty()) mate_guard_ = std::make_unique<MateGuard>(errcor_.mate1, errcor_.mate2);
        if (want_par) pass1_parallel(in_path, n_threads, sample);
        else          pass1_serial(in_path, sample);
        if (mate_guard_) mate_guard_->finish();
        if (track_pairs_ && pair_groups_.empty() && (n_below_min_length_ || n_above_max_length_))
            throw std::invalid_argument("--pair-links requires at least one merged row to pass derep length filters");

        if (!prior_counts_.empty())
            throw std::runtime_error("--prior-fqcl: " + std::to_string(prior_counts_.size()) +
                                     " representatives missing from input");
        if (!prior_fqcl_path_.empty()) prior_counts_ = PriorCounts{};

        if (n_below_min_length_ > 0)
            log_info("--min-length " + std::to_string(lengths_.minimum) + ": dropped " +
                     std::to_string(n_below_min_length_) + " reads shorter than " +
                     std::to_string(lengths_.minimum) + " bp");
        if (n_above_max_length_ > 0)
            log_info("--max-length " + std::to_string(lengths_.maximum) + ": dropped " +
                     std::to_string(n_above_max_length_) + " reads longer than " +
                     std::to_string(lengths_.maximum) + " bp");
    }

    static void validate_read(const FastqRecord& rec) {
        profile_cli::check_record(rec);
        if (rec.seq.empty()) throw std::invalid_argument("Empty FASTQ sequence: " + rec.header);
    }

    bool retain_length(size_t length) {
        if (!lengths_.contains(length)) {
            if (length < lengths_.minimum) ++n_below_min_length_;
            else ++n_above_max_length_;
            return false;
        }
        if (length > UINT16_MAX)
            throw std::invalid_argument("derep supports reads up to 65535 bp after length filtering");
        return true;
    }

    void check_oriented_bin(uint32_t id, std::string_view seq) {
        // The raw hash is case sensitive. Keep non-ACGT bins exact-only.
        if (errcor_.oriented_families && seq.find_first_not_of("ACGT") != std::string_view::npos)
            arena_.eligible[id] = 0;
    }

    void store_qualities(const char* data, int length) {
        if (errcor_.oriented_families || !length || (errcor_.quality_families && !quality_families::needs_qualities(data, length)))
            qual_arena_.append_empty();
        else
            qual_arena_.append_chars(data, length);
    }

    void pass1_serial(const std::string& in_path, DamageReportSample* sample) {
        auto reader = make_fastq_reader(in_path);
        log_info("Decompression: " + std::string(reader->backend_name()));
        FastqRecord rec;
        uint64_t record_idx = 0;

        while (reader->read(rec)) {
            validate_read(rec);
            if (sample && sample->observe(rec.seq)) sample->accumulate(rec.seq, 0);
            // Match the complete source, even rows excluded by length gates.
            XXH128_hash_t rep{};
            if (!prior_fqcl_path_.empty() || !fqcl_path_.empty()) rep = representative_hash(rec);
            const uint32_t weight = prior_fqcl_path_.empty() ? 1u : consume_prior(rec, rep, record_idx);
            // Length gate: advance the physical index (emit pass re-reads by position)
            // but skip indexing so dropped reads never become a cluster representative.
            if (!retain_length(rec.seq.size())) {
                if (!errcor_.mate_evidence.empty()) mate_guard_->encode(rec, rec.qual.data());
                ++record_idx;
                continue;
            }
            bool is_forward = true;
            XXH128_hash_t h = compute_hash(rec.seq, is_forward);
            SequenceFingerprint fp(h, rec.seq.size());

            auto [it, inserted] = index_.emplace(fp, IndexEntry(record_idx));
            if (inserted) {
                it->second.count = weight;
                if (profile_.enabled)
                    it->second.damage_score = compute_damage_score(rec.seq, profile_);
                if (errcor_.enabled) {
                    if (is_forward) {
                        it->second.seq_id = arena_.append(rec.seq);
                        check_oriented_bin(it->second.seq_id, rec.seq);
                        store_qualities(rec.qual.data(), static_cast<int>(rec.qual.size()));
                    } else {
                        // Store in canonical orientation so Phase 3 comparisons are correct.
                        // Sequence: reverse-complement; quality: reverse only.
                        int L = static_cast<int>(rec.seq.size());
                        if (rc_buf_.size()  < static_cast<size_t>(L)) rc_buf_.resize(L);
                        if (rc_qbuf_.size() < static_cast<size_t>(L)) rc_qbuf_.resize(L);
                        for (int i = 0; i < L; ++i)
                            rc_buf_[i] = static_cast<char>(
                                lut::kCompUpper[static_cast<unsigned char>(rec.seq[L - 1 - i])]);
                        it->second.seq_id = arena_.append_chars(rc_buf_.data(), L);
                        if (!rec.qual.empty()) {
                            for (int i = 0; i < L; ++i) rc_qbuf_[i] = rec.qual[L - 1 - i];
                            store_qualities(rc_qbuf_.data(), L);
                        } else {
                            qual_arena_.append_empty();
                        }
                    }
                }
            } else {
                it->second.count = IndexEntry::narrow(uint64_t(it->second.count) + weight);
                // Maximize the ancient damage signal in the output: when a new read
                // in this cluster carries more terminal C→T / G→A than the current
                // representative, swap to it.  seq_id is intentionally kept pointing
                // to the first-occurrence sequence so Phase-3 EC is unaffected.
                if (profile_.enabled) {
                    uint8_t score = compute_damage_score(rec.seq, profile_);
                    if (score > it->second.damage_score) {
                        it->second.record_index = IndexEntry::narrow(record_idx);
                        it->second.damage_score = score;
                    }
                }
            }
            if (errcor_.capture_families)
                quality_families::add_support(capture_support_, it->second.seq_id, rec.qual.data(), rec.qual.size());
            if (mate_guard_) {
                mate_guard_->encode(rec, rec.qual.data());
                mate_guard_->add(it->second.seq_id, rec.qual.data(), rec.qual.size());
            }
            if (evidence_) evidence_->remember(it->second.seq_id, is_forward);
            if (track_pairs_) pair_groups_.push_back(it->second.seq_id);
            add_group_weight(it->second, record_idx);
            // Count replay has no historical strand histogram. Attribute the
            // whole weight to the observed representative's orientation.
            if (is_forward) it->second.fwd_count += weight;
            if (!fqcl_path_.empty())
                remember_representative(it->second, inserted, record_idx, rep);

            record_idx++;
            total_reads_++;

            if ((total_reads_ % 1000000) == 0) {
                size_t unique = index_.size();
                double dup_pct = 100.0 * (1.0 - (double)unique / total_reads_);
                std::cerr << "\r[Pass 1] " << total_reads_ << " reads, "
                          << unique << " unique, "
                          << std::fixed << std::setprecision(1) << dup_pct << "% dedup"
                          << std::flush;
            }
        }

        std::cerr << "\r";
        log_info("Pass 1 complete: " + std::to_string(total_reads_) + " reads indexed");
    }

    // Byte-identical parallel variant of pass1_serial (see want_par guard).
    void pass1_parallel(const std::string& in_path, unsigned n_threads,
                        DamageReportSample* sample) {
        // A report-only fit is independent of index insertion. Split the same
        // memory budget between two slots so filling and committing one can
        // overlap the other slot's QC and hashing. Leave one CPU to the reader.
        const bool overlap = sample != nullptr;
        const unsigned slots = overlap ? 2 : 1;
        const unsigned workers = overlap ? n_threads - 1 : n_threads;
        const size_t max_bases = ((size_t{1} << 23) + UINT16_MAX) / slots - UINT16_MAX;
        const size_t max_rows = (size_t{1} << 17) / slots;
        struct Batch {
            std::vector<char> seqbuf, qualbuf;
            std::vector<uint32_t> off, rows;
            std::vector<XXH128_hash_t> hh, reps;
            std::vector<uint8_t> fwd, dsc;
            size_t sampled = 0;
        };
        Batch batches[2];
        for (unsigned i = 0; i < slots; ++i) {
            // The final record can cross the limit by at most UINT16_MAX bases.
            batches[i].seqbuf.reserve(max_bases + UINT16_MAX);
            if (errcor_.enabled) batches[i].qualbuf.reserve(max_bases + UINT16_MAX);
        }

        auto reader = make_fastq_reader(in_path);
        log_info("Decompression: " + std::string(reader->backend_name()));
        FastqRecord rec;
        uint64_t record_idx = 0;

        auto worker = [&](Batch* batch, unsigned t, size_t lo, size_t hi) {
            auto& [seqbuf, qualbuf, off, rows, hh, reps, fwd, dsc, sampled] = *batch;
            std::vector<char> s1, s2;            // thread-local hash scratch
            for (size_t i = lo; i < hi; ++i) {
                const auto L = off[i + 1] - off[i];
                auto* bases = seqbuf.data() + off[i];
                const std::string_view seq(bases, L);
                if (i < sampled) sample->accumulate(seq, t + 1);
                bool forward = true;
                hh[i] = compute_hash_impl(seq, profile_, use_revcomp_, forward, s1, s2);
                fwd[i] = forward;
                if (profile_.enabled) dsc[i] = compute_damage_score(seq, profile_);
                // Workers own disjoint spans. Once hashed, only the canonical
                // sequence and matching quality are used by the committer.
                if (errcor_.enabled && !forward) {
                    auto* qual = qualbuf.data() + off[i];
                    std::reverse(qual, qual + L);
                    for (size_t j = 0; j < (L + 1) / 2; ++j) {
                        auto& a = bases[j];
                        auto& b = bases[L - 1 - j];
                        const char c = lut::kCompUpper[static_cast<unsigned char>(a)];
                        a = lut::kCompUpper[static_cast<unsigned char>(b)];
                        b = c;
                    }
                }
            }
        };

        auto fill = [&](Batch& batch) {
            auto& [seqbuf, qualbuf, off, rows, hh, reps, fwd, dsc, sampled] = batch;
            seqbuf.clear(); qualbuf.clear(); off.clear(); rows.clear();
            reps.clear();
            sampled = 0;
            off.push_back(0);
            size_t n = 0;
            while (n < max_rows && seqbuf.size() < max_bases && reader->read(rec)) {
                validate_read(rec);
                const auto row = record_idx++;
                const bool observe = sample && sample->observe(rec.seq);
                if (!retain_length(rec.seq.size())) {
                    if (!errcor_.mate_evidence.empty()) mate_guard_->encode(rec, rec.qual.data());
                    // Slot zero is reserved for filtered reads on the reader.
                    if (observe) sample->accumulate(rec.seq, 0);
                    continue;
                }
                // A raw prefix remains a prefix after stable filtering.
                if (observe) ++sampled;
                rows.push_back(IndexEntry::narrow(row));
                if (!fqcl_path_.empty()) reps.push_back(representative_hash(rec));
                seqbuf.insert(seqbuf.end(), rec.seq.begin(), rec.seq.end());
                if (mate_guard_) mate_guard_->encode(rec, rec.qual.data());
                if (errcor_.enabled)
                    qualbuf.insert(qualbuf.end(), rec.qual.begin(), rec.qual.end());
                off.push_back(static_cast<uint32_t>(seqbuf.size()));
                ++n;
            }
            if (n == 0) return false;
            hh.resize(n); fwd.resize(n);
            if (profile_.enabled) dsc.resize(n);
            return true;
        };

        // Only this thread mutates the index, representatives and spill files.
        auto commit = [&](Batch& batch) {
            auto& [seqbuf, qualbuf, off, rows, hh, reps, fwd, dsc, sampled] = batch;
            const size_t n = rows.size();
            for (size_t i = 0; i < n; ++i) {
                const int L = off[i + 1] - off[i];
                SequenceFingerprint fp(hh[i], static_cast<size_t>(L));
                auto [it, inserted] = index_.emplace(fp, IndexEntry(rows[i]));
                if (inserted) {
                    if (profile_.enabled) it->second.damage_score = dsc[i];
                    if (errcor_.enabled) {
                        it->second.seq_id = arena_.append_chars(seqbuf.data() + off[i], L);
                        check_oriented_bin(it->second.seq_id, {seqbuf.data() + off[i], size_t(L)});
                        store_qualities(qualbuf.data() + off[i], L);
                    }
                } else {
                    it->second.count = IndexEntry::narrow(uint64_t(it->second.count) + 1);
                    if (profile_.enabled && dsc[i] > it->second.damage_score) {
                        it->second.record_index = rows[i];
                        it->second.damage_score = dsc[i];
                    }
                }
                if (errcor_.capture_families)
                    quality_families::add_support(capture_support_, it->second.seq_id, qualbuf.data() + off[i], L);
                if (mate_guard_) mate_guard_->add(it->second.seq_id, qualbuf.data() + off[i], L);
                if (evidence_) evidence_->remember(it->second.seq_id, fwd[i]);
                if (track_pairs_) pair_groups_.push_back(it->second.seq_id);
                add_group_weight(it->second, rows[i]);
                if (fwd[i]) it->second.fwd_count++;
                if (!fqcl_path_.empty())
                    remember_representative(it->second, inserted, rows[i], reps[i]);
                ++total_reads_;
                if ((total_reads_ % 1000000) == 0) {
                    size_t uniq = index_.size();
                    double dup_pct = 100.0 * (1.0 - (double)uniq / total_reads_);
                    std::cerr << "\r[Pass 1] " << total_reads_ << " reads, "
                              << uniq << " unique, " << std::fixed << std::setprecision(1)
                              << dup_pct << "% dedup" << std::flush;
                }
            }
        };

        // A forced-async future joins on destruction, including on partial
        // launch or read/commit failure. Destroy it before the worker and slots.
        std::vector<std::future<void>> tasks;
        auto join = [&] {
            for (auto& task : tasks) task.get();
            tasks.clear();
        };
        Batch* pending = nullptr;
        unsigned next = 0;
        while (fill(batches[next])) {
            join();
            auto* batch = &batches[next];
            const size_t n = batch->rows.size();
            const size_t nw = std::min<size_t>(workers, n);
            const size_t per = (n + nw - 1) / nw;
            for (unsigned t = 0; t < nw; ++t) {
                const size_t lo = size_t(t) * per;
                if (lo >= n) break;
                tasks.emplace_back(std::async(std::launch::async, worker, batch, t,
                                             lo, std::min(n, lo + per)));
            }
            if (overlap) {
                if (pending) commit(*pending);
                pending = batch;
                next ^= 1;
            } else {
                join();
                commit(*batch);
            }
        }
        join();
        if (pending) commit(*pending);

        std::cerr << "\r";
        log_info("Pass 1 complete: " + std::to_string(total_reads_) +
                 " reads indexed (parallel x" + std::to_string(n_threads) + ")");
    }

    // Candidates need strictly greater support than their children.
    void phase3_error_correct();  // out-of-line via Phase3Runner (phase3_runner.hpp)

    // Phase 3 compares the masked interiors. Rebuild every substitution in
    // root coordinates, composing relative strand flips along the path.
    // Each intermediate edit is synthetic. Only the last node is the child.
    uint32_t write_edits(cf::ClusterRecord& rec, const ChildMismatch& cm,
                         uint32_t node, bool parent_rc, bool child_rc, uint32_t mass) const {
        const int length = arena_.length(cm.parent_id);
        if (arena_.length(cm.child_id) != length || rec.parent_seq_len != uint32_t(length))
            throw std::runtime_error("FQCL: unequal lengths on a substitution edge");
        const auto [left, right] = damage_zone_bounds(length, profile_);
        const int end = length - right;
        auto base = [left, end](const uint8_t* packed, int pos, bool rc) {
            const int i = rc ? left + end - 1 - pos : pos;
            const int code = (packed[i >> 2] >> (6 - 2 * (i & 3))) & 3;
            return static_cast<uint8_t>(rc ? (code ^ 3) : code);
        };
        const auto* parent = arena_.data(cm.parent_id);
        const auto* child = arena_.data(cm.child_id);
        int edits = 0;
        for (int pos = left; pos < end; ++pos) {
            const auto ref = base(parent, pos, parent_rc);
            const auto alt = base(child, pos, child_rc);
            if (ref == alt) continue;
            cf::Edge edge{};
            edge.from_node = node;
            edge.to_node = IndexEntry::narrow(rec.edges.size() + 1);
            edge.pos = static_cast<uint16_t>(pos);
            edge.from_base = ref;
            edge.to_base = alt;
            edge.n_reads = mass;
            if (edits == 0) edge.score = cm.lr_score;
            rec.edges.push_back(edge);
            node = edge.to_node;
            ++edits;
        }
        if (!edits || edits != cm.hamming)
            throw std::runtime_error("FQCL: inconsistent substitution count");
        return node;
    }

    // Build per-cluster genealogy and emit .fqcl. Must run BEFORE arena_ is freed.
    void write_fqcl_(const std::vector<IndexEntry*>& seq_entry) {
        namespace cf = fqdup::clusterfmt;

        const uint32_t N = static_cast<uint32_t>(arena_.size());
        // The effective root used for count accumulation can differ from
        // the actual parent used for the alignment. Traverse the latter.
        std::unordered_map<uint32_t, std::vector<size_t>> children;
        children.reserve(fqcl_mismatches_.size());
        std::vector<bool> linked(N, false);
        for (size_t i = 0; i < fqcl_mismatches_.size(); ++i) {
            const auto& cm = fqcl_mismatches_[i];
            if (cm.parent_id >= N || cm.child_id >= N || !is_error_[cm.child_id] ||
                linked[cm.child_id])
                throw std::runtime_error("FQCL: invalid or duplicate child");
            linked[cm.child_id] = true;
            children[cm.parent_id].push_back(i);
        }
        struct Node {
            uint32_t id;
            size_t parent;
            size_t mismatch;
            uint32_t mass;
            uint32_t terminal;
            bool rc;
        };
        std::vector<Node> tree;
        size_t visited = 0;

        // Build cluster_id mapping over surviving roots: dense u64 in seq_id order.
        cf::WriterMetadata meta;
        meta.tool_version  = FQDUP_VERSION;
        if (!errcor_.mate1.empty() || !errcor_.mate_evidence.empty()) meta.tool_version += "+family-guarded";
        else if (errcor_.oriented_families) meta.tool_version += "+family-oriented";
        else if (errcor_.quality_families) meta.tool_version += errcor_.capture_families ? "+family-capture" : "+family-auto";
        meta.input_fastq   = fqcl_input_fastq_;
        // total_reads_ counts only indexed survivors (gates continue before the
        // increment); add length-filtered drops to report true physical input.
        meta.n_input_reads = total_reads_ + n_below_min_length_ + n_above_max_length_;
        // Bug 1 fix: report the resolved library type from the user flag
        // (or "auto" when truly auto-detected). Previously this read
        // profile_.enabled, which is false whenever deamination fit didn'''t converge (small
        // input, --no-damage-auto, manual dmax=0…), wiping the user's
        // explicit --library-type ds/ss request from the header.
        if (!library_type_resolved_.empty()) {
            meta.library_type = library_type_resolved_;
        } else {
            meta.library_type = profile_.ss_mode ? "ss"
                : (profile_.enabled ? "ds" : "auto");
        }
        meta.d_max_5       = profile_.d_max_5prime;
        meta.d_max_3       = profile_.d_max_3prime;
        meta.lambda_5      = profile_.lambda_5prime;
        meta.lambda_3      = profile_.lambda_3prime;
        // Count mask positions actually used.
        int mp5 = 0, mp3 = 0;
        for (int p = 0; p < DamageProfile::MASK_POSITIONS; ++p)
            if (profile_.mask_pos[p]) { mp5++; mp3++; }
        meta.mask_pos_5 = mp5;
        meta.mask_pos_3 = mp3;
        meta.snp_threshold = errcor_.snp_threshold;
        meta.snp_min_count = static_cast<int>(errcor_.snp_min_count);
        meta.bucket_cap    = static_cast<int>(errcor_.bucket_cap);
        meta.qc_json                 = qc_json_;
        meta.bucket_overflow_drops   = loss_bucket_overflow_drops_;
        meta.short_interior_skipped  = loss_short_interior_skipped_;
        meta.short_brute_evaluated   = loss_short_brute_evaluated_;
        meta.short_brute_found       = loss_short_brute_found_;
        meta.short_too_small_skipped = loss_short_too_small_skipped_;
        // v2: singletons are always written — never silently dropped.

        cf::Writer writer(fqcl_path_, meta);
        writer.reserve_clusters(seq_entry.size());

        std::uint64_t cluster_id = 0;
        cf::ClusterRecord rec;
        for (uint32_t r = 0; r < N; ++r) {
            if (is_error_[r]) continue;             // absorbed root
            if (!seq_entry[r]) throw std::runtime_error("FQCL: missing root entry");
            const IndexEntry* e = seq_entry[r];

            // v2: emit every surviving root, including pure singletons.
            // Only singletons with representable flags can use tiny blocks.
            const uint16_t L      = arena_.length(r);
            const int      nbytes = (L + 3) / 4;

            rec.cluster_id     = cluster_id++;
            rec.flags          = cf::kFlagHasMemberIds;
            if (!arena_.is_eligible(r)) rec.flags |= cf::kFlagUnkeyable;
            rec.n_members      = static_cast<uint32_t>(e->count);
            rec.n_after_damage = 1;
            rec.parent_seq_len = L;
            rec.parent_seq.assign(arena_.data(r), arena_.data(r) + nbytes);
            rec.parent_qual.clear();
            rec.edges.clear();
            rec.member_ids.clear();
            // Damage track left zero in v0.1; per-cluster terminal counts not yet tracked.
            std::memset(rec.damage.term_5, 0, cf::kTermWindow);
            std::memset(rec.damage.term_3, 0, cf::kTermWindow);

            rec.member_ids.push_back(representative_id(fqcl_reps_.at(r)));
            if (children.find(r) != children.end()) {
                tree.clear();
                tree.push_back({r, 0, 0, fqcl_weights_.at(r), 0, false});
                for (size_t p = 0; p < tree.size(); ++p) {
                    auto it = children.find(tree[p].id);
                    if (it == children.end()) continue;
                    for (size_t idx : it->second) {
                        const auto& cm = fqcl_mismatches_[idx];
                        const bool rc = tree[p].rc != cm.child_rc;
                        tree.push_back({cm.child_id, p, idx, fqcl_weights_.at(cm.child_id), 0, rc});
                    }
                }
                // Children follow parents, so reverse order sums full subtrees.
                for (size_t i = tree.size() - 1; i > 0; --i) {
                    auto& mass = tree[tree[i].parent].mass;
                    mass = IndexEntry::narrow(uint64_t(mass) + tree[i].mass);
                }
                if (tree.front().mass != rec.n_members)
                    throw std::runtime_error("FQCL: inconsistent cluster mass");
                rec.n_after_damage = IndexEntry::narrow(tree.size());
                for (size_t i = 1; i < tree.size(); ++i) {
                    auto& child = tree[i];
                    const auto& parent = tree[child.parent];
                    const auto& cm = fqcl_mismatches_[child.mismatch];
                    child.terminal = write_edits(rec, cm, parent.terminal, parent.rc,
                                                 child.rc, child.mass);
                    if (cm.child_rc) rec.flags |= cf::kFlagRevcompUsed;
                    rec.member_ids.push_back(std::to_string(child.id) + "@" +
                                             std::to_string(child.terminal));
                }
            }
            visited += rec.n_after_damage;

            writer.write_cluster(rec);
        }

        if (visited != N)
            throw std::runtime_error("FQCL: orphaned or cyclic correction history");
        writer.close();
        log_info("Cluster-format file written: " + fqcl_path_ +
                 " (" + std::to_string(writer.n_clusters()) + " clusters; "
                 "singletons stored as tinyblocks)");

        // Free temporaries.
        std::vector<ChildMismatch>().swap(fqcl_mismatches_);
        std::vector<uint32_t>().swap(fqcl_parent_chain_);
        std::vector<XXH128_hash_t>().swap(fqcl_reps_);
        std::vector<uint32_t>().swap(fqcl_weights_);
    }

    void pass2(const std::string& in_path,
               const std::string& out_path,
               const std::string& cluster_path) {
        // Robust to atomic-rename temp suffixes (out.fq.gz.tmp): output_wants_gzip strips a known
        // temp suffix before the .gz check, so a write-then-rename does not silently emit plain
        // fastq behind a .gz name. (fqdup issue: KapK derep wrote 38 plain "dedup.fq.gz" this way.)
        bool compress = output_wants_gzip(out_path);

        // Multi-thread compressed output via BGZF (htslib). Cap at 16: BGZF
        // throughput plateaus there and extra threads just steal from the read
        // loop. Without HAVE_BGZF or with threads<=1, FastqWriter falls back to
        // single-thread zlib.
        unsigned writer_threads = errcor_.threads;
        if (writer_threads == 0)
            writer_threads = std::max(1u, std::thread::hardware_concurrency());
        writer_threads = std::min(writer_threads, 16u);

        std::unique_ptr<FastqWriter> writer_dam, writer_und;
        if (!out_damaged_path_.empty()) {
            writer_dam = std::make_unique<FastqWriter>(
                out_damaged_path_, output_wants_gzip(out_damaged_path_),
                static_cast<int>(writer_threads));
        }
        if (!out_undamaged_path_.empty()) {
            writer_und = std::make_unique<FastqWriter>(
                out_undamaged_path_, output_wants_gzip(out_undamaged_path_),
                static_cast<int>(writer_threads));
        }
        bool do_split = writer_dam || writer_und;

        FastqWriter writer(out_path, compress, static_cast<int>(writer_threads));

        gzFile cluster_gz = nullptr;
#ifdef HAVE_BGZF
        BGZF*  cluster_bgz = nullptr;
#endif
        if (write_clusters_ && !cluster_path.empty()) {
#ifdef HAVE_BGZF
            if (writer_threads > 1) {
                cluster_bgz = bgzf_open(cluster_path.c_str(), "w");
                if (!cluster_bgz)
                    throw std::runtime_error("Cannot open cluster file: " + cluster_path);
                bgzf_mt(cluster_bgz, static_cast<int>(writer_threads), 0);
                static const char* hdr = "hash\tseq_len\tcount\n";
                if (bgzf_write(cluster_bgz, hdr, std::strlen(hdr)) < 0)
                    throw std::runtime_error("bgzf_write failed writing cluster header");
            } else
#endif
            {
                cluster_gz = gzopen(cluster_path.c_str(), "wb6");
                if (!cluster_gz)
                    throw std::runtime_error("Cannot open cluster file: " + cluster_path);
                gzbuffer(cluster_gz, GZBUF_SIZE);
                if (gzprintf(cluster_gz, "hash\tseq_len\tcount\n") < 0)
                    throw std::runtime_error("gzprintf failed while writing cluster header");
            }
        }

        // Only the count report needs the 128-bit hash. With FASTQ-only
        // output, collect and sort just the physical input row numbers.
        struct WriteEntry {
            uint64_t hash_lo;
            uint64_t hash_hi;
            uint32_t record_index;
            uint32_t count;
        };
        static_assert(sizeof(WriteEntry) == 24, "WriteEntry must stay 24 B: it is "
                                                "reserved once per unique read");
        std::vector<WriteEntry> records_to_write;
        std::vector<uint32_t> selected;
        if (write_clusters_) records_to_write.reserve(index_.size());
        else selected.reserve(index_.size());
        index_.for_each([&](const SequenceFingerprint& fingerprint,
                            const IndexEntry& entry) {
            if (!is_error_.empty() && is_error_[entry.seq_id]) return;
            if (!write_clusters_) { selected.push_back(entry.record_index); return; }
            records_to_write.push_back({fingerprint.hash_lo, fingerprint.hash_hi,
                                        entry.record_index, entry.count});
        });
        std::sort(records_to_write.begin(), records_to_write.end(),
                  [](const WriteEntry& a, const WriteEntry& b) {
                      return a.record_index < b.record_index;
                  });
        std::sort(selected.begin(), selected.end());
        const size_t n_to_write = write_clusters_ ? records_to_write.size() : selected.size();
        n_unique_clusters_ = n_to_write;

        // Free index_ and is_error_ — no longer needed; records_to_write has everything.
        // index_ is the largest single structure in the run (32 GB measured on a
        // 355 M-unique library at kIndexMaxLoad), so this is the biggest drop before
        // the write loop begins.
        index_.release();
        { std::vector<bool> tmp; std::swap(is_error_, tmp); }
#ifdef __linux__
        if (mallctl != nullptr) {
            try {
                mallctl("thread.tcache.flush", nullptr, nullptr, nullptr, 0);
                mallctl("arena.0.purge", nullptr, nullptr, nullptr, 0);
            } catch (...) {}
        }
        malloc_trim(0);
#endif

        auto reader = make_fastq_reader(in_path);
        FastqRecord rec;
        uint64_t record_idx = 0;
        size_t written = 0;
        size_t next_write = 0;

        while (reader->read(rec)) {
            validate_read(rec);
            if (evidence_ && lengths_.contains(rec.seq.size()))
                evidence_->observe(rec.seq, rec.qual);
            if (next_write < n_to_write &&
                (write_clusters_ ? records_to_write[next_write].record_index
                                 : selected[next_write]) == record_idx) {
                writer.write(rec);
                if (do_split) {
                    const float llr = static_cast<float>(taph::lsd_llr_score(rec.seq, split_params_));
                    if (llr >= split_threshold_) {
                        if (writer_dam) writer_dam->write(rec);
                    } else {
                        if (writer_und) writer_und->write(rec);
                    }
                }

                if (cluster_gz) {
                    const auto& entry = records_to_write[next_write];
                    if (gzprintf(cluster_gz, "%016lx%016lx\t%lu\t%lu\n",
                                 static_cast<unsigned long>(entry.hash_hi),
                                 static_cast<unsigned long>(entry.hash_lo),
                                 static_cast<unsigned long>(rec.seq.size()),
                                 static_cast<unsigned long>(entry.count)) < 0)
                        throw std::runtime_error(
                            "gzprintf failed while writing cluster record");
                }
#ifdef HAVE_BGZF
                else if (cluster_bgz) {
                    const auto& entry = records_to_write[next_write];
                    char buf[80];
                    int n = std::snprintf(buf, sizeof(buf), "%016lx%016lx\t%lu\t%lu\n",
                                          static_cast<unsigned long>(entry.hash_hi),
                                          static_cast<unsigned long>(entry.hash_lo),
                                          static_cast<unsigned long>(rec.seq.size()),
                                          static_cast<unsigned long>(entry.count));
                    if (n <= 0 || bgzf_write(cluster_bgz, buf, static_cast<size_t>(n)) < 0)
                        throw std::runtime_error("bgzf_write failed writing cluster record");
                }
#endif

                written++;
                next_write++;
                if ((written % 100000) == 0) {
                    std::cerr << "\r[Pass 2] " << written << " / " << n_to_write
                              << " unique records written" << std::flush;
                }
            }
            record_idx++;
        }

        writer.close();
        if (writer_dam) writer_dam->close();
        if (writer_und) writer_und->close();
        if (written != n_to_write ||
            record_idx != total_reads_ + n_below_min_length_ + n_above_max_length_)
            throw std::runtime_error("Incomplete derep replay, input or representative count changed");
        if (cluster_gz && gzclose(cluster_gz) != Z_OK)
            throw std::runtime_error("gzclose failed writing cluster file");
#ifdef HAVE_BGZF
        if (cluster_bgz && bgzf_close(cluster_bgz) < 0)
            throw std::runtime_error("bgzf_close failed writing cluster file");
#endif
        std::cerr << "\r";
        if (evidence_) evidence_->finish();
        log_info("Pass 2 complete: " + std::to_string(written) + " unique reads written");
    }

    void print_stats() const {
        log_info("=== Final Statistics ===");
        log_info("Total reads processed: " + std::to_string(total_reads_));
        log_info("Unique clusters (dedup): " + std::to_string(n_unique_clusters_));

        if (total_reads_ > 0) {
            double dup_rate = 100.0 * (1.0 - (double)n_unique_clusters_ / total_reads_);
            log_info("Deduplication rate: " + std::to_string(dup_rate) + "%");
        }

        if (errcor_.enabled) {
            size_t output = n_unique_clusters_;
            if (errcor_.oriented_families)
                log_info("Oriented bins absorbed: " + std::to_string(errcor_absorbed_));
            else if (errcor_.quality_families)
                log_info("Quality family sequences removed: " + std::to_string(errcor_absorbed_));
            else
                log_info("PCR error sequences removed: " + std::to_string(errcor_absorbed_) +
                     " (snp_threshold=" + std::to_string(errcor_.snp_threshold) +
                     ", snp_min_count=" + std::to_string(errcor_.snp_min_count) + ")");
            log_info("Output sequences: " + std::to_string(output));
            if (n_unique_clusters_ + errcor_absorbed_ > 0) {
                double ecr = 100.0 * errcor_absorbed_ / (n_unique_clusters_ + errcor_absorbed_);
                log_info("Error correction rate: " + std::to_string(ecr) + "%");
            }
        }

#ifdef __linux__
        if (mallctl != nullptr) {
            try {
                mallctl("thread.tcache.flush", nullptr, nullptr, nullptr, 0);
                mallctl("arena.0.purge", nullptr, nullptr, nullptr, 0);
            } catch (...) {}
        }
        malloc_trim(0);
#endif
    }

    bool use_revcomp_;
    bool write_clusters_;
    DamageProfile profile_;
    ErrCorParams  errcor_;
    bool bucket_cap_explicit_;
    std::string fqcl_path_;
    std::string fqcl_input_fastq_;
    std::string qc_json_;
    std::string library_type_resolved_;
    std::vector<ChildMismatch> fqcl_mismatches_;
    std::vector<uint32_t>      fqcl_parent_chain_;
    std::vector<XXH128_hash_t> fqcl_reps_;
    std::vector<uint32_t>      fqcl_weights_;  // group mass before correction
    std::string                rep_scratch_;

    fqdup::derep_detail::ShardedIndex<SequenceFingerprint, IndexEntry,
                                      SequenceFingerprintHash> index_;

    // Phase 3 error correction state (populated only when errcor_.enabled)
    SeqArena          arena_;
    std::unique_ptr<MateGuard> mate_guard_;
    std::vector<uint64_t> capture_support_;
    QualArena         qual_arena_;
    std::unique_ptr<capture_evidence::Report> evidence_;
    std::vector<bool> is_error_;
    bool track_pairs_ = false;
    std::vector<uint32_t> pair_groups_;

    // Reusable scratch buffers for allocation-free damage masking/hashing.
    // Grown lazily to max sequence length seen; never shrunk.
    mutable std::vector<char> scratch1_;
    mutable std::vector<char> scratch2_;
    mutable std::vector<char> rc_buf_;   // unmasked revcomp for canonical arena storage
    mutable std::vector<char> rc_qbuf_;  // reversed qual paired with rc_buf_

    uint64_t total_reads_;
    uint64_t errcor_absorbed_;
    size_t   n_unique_clusters_;  // saved before index_ is freed in pass2

    // Prior counts from a previously exported cluster file.
    // Maps XXH3_64(raw_seq) → n_members so Phase 1 seeds the correct count.
    std::string prior_fqcl_path_;
    std::vector<uint32_t> group_counts_;

    // Distinct extension groups may choose identical originals. Sum the weights
    // of their actual representatives, never a sequence-keyed approximation.
    void add_group_weight(IndexEntry& entry, uint64_t row) const {
        if (group_counts_.empty()) return;
        entry.count = IndexEntry::narrow(uint64_t(entry.count) + group_counts_.at(row) - 1);
    }
    using PriorCounts = ska::flat_hash_map<SequenceFingerprint, uint32_t, SequenceFingerprintHash>;
    PriorCounts prior_counts_;

    // Optional split outputs: damaged / undamaged reads (LLR threshold = 0).
    std::string out_damaged_path_;
    std::string out_undamaged_path_;
    float split_threshold_ = 0.0f;
    taph::LsdClassifyParams split_params_{};
    LengthRange lengths_;
    uint64_t n_below_min_length_ = 0;  // Pass-1 --min-length drops (never indexed/emitted)
    uint64_t n_above_max_length_ = 0;  // Pass-1 --max-length drops (never indexed/emitted)

    double max_mem_gb_ = 0.0;  // 0 = disabled

    // Preflight the run's peak once Pass 1 has fixed the unique count, and abort
    // there rather than letting the run discover the ceiling by being OOM-killed
    // several hours in. This is the only point where the count is known and Phase 3
    // has not allocated yet.
    //
    //   base = max( VmHWM already reached, VmRSS now + Phase-3 growth )
    //
    // Both halves are needed. VmHWM covers a peak the process has ALREADY survived
    // in Pass 1 (reader buffers, index growth) -- on a 6 M-read library that peak is
    // 2.27 GB while RSS at this point is only 1.14 GB, so an RSS-based estimate
    // would promise a run fits in less memory than it has already used. The RSS term
    // covers the opposite regime: at 355 M uniques Phase 3 is the peak and Pass 1
    // never came near it.
    //
    // Phase-3 growth counts only the allocations that are pure functions of N. The
    // rest -- the largest ilen's shard and postings, the mismatch records, the
    // bundle-occupancy maps, the fit accumulators -- is B1-derived and, with
    // bucket_cap=0, formally unbounded. kPeakFactor covers those plus allocator
    // slack: it is the ratio of measured VmHWM to this base on the reference runs
    // (355 M uniques: 83.68 / 69.4 = 1.21; 6 M: 2.27 / 2.27 = 1.00).
    //
    // ceiling: kPeakFactor is calibrated on two libraries. A library with an
    // unusually dominant single ilen, or --bucket-cap 0 on low-complexity data,
    // can exceed it -- this is an estimate, not a guarantee.
    // upgrade: log measured VmHWM / base from each run and widen to the observed max.
    void preflight_memory() const {
        if (max_mem_gb_ <= 0.0) return;
        constexpr double kPeakFactor = 1.25;
        constexpr double kGiB        = 1073741824.0;

        unsigned long rss_kb = 0, hwm_kb = 0;
        if (FILE* f = std::fopen("/proc/self/status", "r")) {
            char line[256];
            while (std::fgets(line, sizeof(line), f)) {
                std::sscanf(line, "VmRSS: %lu kB", &rss_kb);
                std::sscanf(line, "VmHWM: %lu kB", &hwm_kb);
            }
            std::fclose(f);
        }
        const uint64_t N = index_.size();
        // Phase-3 per-unique allocations, all sized N (phase3_error_correct.inc):
        //   id_count(4) + id_fwd_count(4) + seq_entry(8, IndexEntry*) + acc_count(4)
        //   + bundle_key_of(8) + rank_of(4)                                    = 32
        //   + rescue_bundle_key_of(8) when the rescue-indel path allocates it.
        // id_fwd_count and seq_entry were omitted, so this understated Phase 3 by
        // 12 B/unique -- ~7.4 GB on a 615 M-unique library. --max-mem then blessed a
        // run that OOMed anyway, which is the one thing this guard exists to prevent.
        const bool rescue = errcor_.rescue_indels && !errcor_.legacy_veto;
        const uint64_t per_read = evidence_ ? 256ull : mate_guard_ ? 104ull : errcor_.capture_families ? 128ull :
                                  errcor_.quality_families ? 96ull : 32ull + (rescue ? 8ull : 0ull);
        const double rss_gb = static_cast<double>(rss_kb) * 1024.0 / kGiB;
        const double hwm_gb = static_cast<double>(hwm_kb) * 1024.0 / kGiB;
        const double p3_gb  = rss_gb + static_cast<double>(N * per_read) / kGiB;
        const double base_gb = std::max(hwm_gb, p3_gb);
        const double est_gb  = base_gb * kPeakFactor;

        char msg[256];
        std::snprintf(msg, sizeof(msg),
                      "--max-mem %.1f GB: estimated peak=%.2f GB "
                      "= max(VmHWM %.2f, resident %.2f + %llu B/read x %llu uniques "
                      "= %.2f) x %.2f",
                      max_mem_gb_, est_gb, hwm_gb, rss_gb,
                      static_cast<unsigned long long>(per_read),
                      static_cast<unsigned long long>(N), p3_gb, kPeakFactor);
        log_info(msg);
        if (est_gb > max_mem_gb_)
            throw std::runtime_error(
                "estimated peak " + std::to_string(est_gb).substr(0, 6) +
                " GB exceeds --max-mem " + std::to_string(max_mem_gb_).substr(0, 6) +
                " GB. Raise --max-mem, or lower the peak with --no-error-correct "
                "(skips Phase 3 entirely).");
    }

public:
    void track_pairs() { track_pairs_ = true; }
    const std::vector<uint32_t>& pair_groups() const { return pair_groups_; }
    void set_evidence(const std::string& path) {
        if (!path.empty()) evidence_ = std::make_unique<capture_evidence::Report>(path);
    }
    void set_max_mem(double gb) { max_mem_gb_ = gb; }
    void set_group_counts(std::vector<uint32_t> counts) { group_counts_ = std::move(counts); }

    void set_length_filter(LengthRange range) { lengths_ = range; }
    void set_split_paths(std::string damaged, std::string undamaged,
                         float threshold, const DamageProfile& profile) {
        out_damaged_path_   = std::move(damaged);
        out_undamaged_path_ = std::move(undamaged);
        split_threshold_    = threshold;
        split_params_       = make_lsd_classify_params(profile);
    }
private:

    // Loss counters surfaced into .fqcl metadata (T1.3, T1.2, T3.1).
    uint64_t loss_bucket_overflow_drops_   = 0;
    uint64_t loss_short_interior_skipped_  = 0;
    uint64_t loss_short_brute_evaluated_   = 0;
    uint64_t loss_short_brute_found_       = 0;
    uint64_t loss_short_too_small_skipped_ = 0;
};

// Phase3Runner needs the complete DerepEngine type; include after the class,
// then define the thin wrapper. Body remains byte-identical (baseline af3ac4e1).
#include "derep_detail/phase3_runner.hpp"
void DerepEngine::phase3_error_correct() {
    if (!errcor_.quality_families) {
        Phase3Runner(*this).run();
        return;
    }
    if (profile_.enabled || arena_.size() > UINT32_MAX)
        throw std::runtime_error("Automatic families require unmasked reads and 32-bit group IDs");
    const auto n = arena_.size();
    std::vector<IndexEntry*> entries(n, nullptr);
    index_.for_each([&](const SequenceFingerprint&, IndexEntry& e) {
        entries.at(e.seq_id) = &e;
    });
    is_error_.assign(n, false);
    std::vector<quality_families::Link> links(n);
    if (errcor_.oriented_families)
        oriented::resolve(arena_, entries, errcor_.threads, links);
    else
        quality_families::resolve(arena_, qual_arena_, entries, use_revcomp_, errcor_.threads, links,
                              errcor_.capture_families ? &capture_support_ : nullptr);
    if (mate_guard_) {
        auto kept = mate_guard_->refine(arena_, entries, links);
        log_info("Mate-supported bins retained: " + std::to_string(kept));
        mate_guard_.reset();
    }
    std::vector<uint64_t>().swap(capture_support_);
    for (uint32_t i = 0; i < n; ++i) {
        const auto& edge = links[i];
        if (!edge.distance) continue;
        auto& root = *entries.at(edge.parent);
        if ((!errcor_.oriented_families && (entries[i]->count != 1 || root.count < 2)) ||
            links[edge.parent].distance || edge.parent == i)
            throw std::runtime_error("Invalid automatic family graph");
        root.count = IndexEntry::narrow(uint64_t(root.count) + entries[i]->count);
        is_error_[i] = true;
        ++errcor_absorbed_;
        if (!fqcl_path_.empty()) {
            ChildMismatch cm{};
            cm.parent_id = edge.parent;
            cm.child_id = i;
            cm.child_rc = edge.reverse;
            cm.hamming = edge.distance;
            cm.lr_score = edge.log_bf;
            fqcl_mismatches_.push_back(cm);
        }
    }
    if (errcor_.oriented_families)
        log_info("Oriented families: " + std::to_string(errcor_absorbed_) + " exact bins assigned");
    else log_info("Automatic families: " + std::to_string(errcor_absorbed_) + " singletons assigned to repeated templates");
    if (track_pairs_) {
        // Same dense root order as write_fqcl_. Oriented edges are one hop.
        std::vector<uint32_t> root_group(n);
        uint32_t next = 0;
        for (size_t i = 0; i < n; ++i)
            if (!is_error_[i]) root_group[i] = next++;
        for (auto& id : pair_groups_)
            id = root_group.at(is_error_.at(id) ? links.at(id).parent : id);
    }
    if (!fqcl_path_.empty()) write_fqcl_(entries);
    if (evidence_) {
        std::vector<quality_families::Link>().swap(links);
        std::vector<IndexEntry*>().swap(entries);
        auto conflicts = evidence_->prepare(arena_, is_error_, use_revcomp_);
        log_info("Capture evidence: excluded " + std::to_string(conflicts) +
                 " exact groups with inconsistent strand assignments");
    }
}

}  // anonymous namespace

// ============================================================================
// Public entry point
// ============================================================================

int derep_main(int argc, char** argv) try {
    if (argc < 2) {
        fqdup::command_help(std::cerr, "derep");
        return 1;
    }

    std::string in_path, out_path, cluster_path, fqcl_path, prior_fqcl_path, extensions;
    bool build_extensions = false;
    std::string out_damaged_path, out_undamaged_path;
    float split_threshold = 0.0f;
    int   min_length = 16;  // default 16 bp; 0=disabled (no lower cap)
    int   max_length = 0;   // 0=disabled (no upper cap)
    double max_mem_gb = 0.0;  // 0=disabled; preflight-abort ceiling for the Phase-3 peak
    bool use_revcomp = true;

    ErrCorParams errcor;
    errcor.enabled = true;
    bool bucket_cap_explicit  = false;   // default on: aDNA primary use case

    std::string family_model, incompatible_model_flag, evidence_path, pair_path;
    bool   damage_auto    = false;  // default off: damage-aware hashing distorts
                                    // downstream damage analysis (e.g. deamination fit) when
                                    // run on fqdup output. Use --damage-auto explicitly.
    bool    damage_qc_enabled    = true;
    int64_t damage_qc_scan_reads = 1'000'000;
    // deamination model fit sample cap. 0 = use all reads (was the silent default,
    // which scans the entire input before Pass 1 even starts). 5M is plenty
    // for stable d_max/lambda estimates and saves a full input pass on large
    // libraries.
    int64_t damage_deam_max_reads = 5'000'000;
    DamageClipPolicy damage_clip_policy = DamageClipPolicy::ReportOnly;
    taph::SampleDamageProfile::LibraryType forced_library_type =
        taph::SampleDamageProfile::LibraryType::UNKNOWN;  // auto-detect by default
    auto amplitude = [](const std::string& value) {
        const double x = profile_cli::number(value);
        if (x < 0 || x > 1) throw std::invalid_argument("--damage-dmax must be in [0,1]");
        return x;
    };
    double damage_dmax5   = -1.0;
    double damage_dmax3   = -1.0;
    double damage_lambda5 = 0.5;
    double damage_lambda3 = 0.5;
    double damage_bg      = 0.02;
    double mask_threshold = 0.05;
    int    pcr_cycles     = 0;
    double pcr_efficiency = 1.0;
    double pcr_phi        = 5.3e-7;
    std::string subst_in_path;  // optional bsubst: inherit merge-declared library type

    for (int i = 1; i < argc; ++i) {
        std::string arg(argv[i]);
        if (arg.rfind("--errcor-", 0) == 0 ||
            arg.rfind("--b3-", 0) == 0 || arg.rfind("--pcr-", 0) == 0 ||
            arg == "--protect-transversions" ||
            arg == "--no-error-correct")
            incompatible_model_flag = arg;
        if (arg == "-h" || arg == "--help") {
            fqdup::command_help(std::cout, "derep", false);
            return 0;
        } else if (arg == "--help-advanced") {
            fqdup::command_help(std::cout, "derep", true);
            return 0;
        } else if (arg == "-i" || arg == "--input") {
            fqdup::take_once(i, argc, argv, in_path);
        } else if (arg == "-o" || arg == "--output") {
            fqdup::take_once(i, argc, argv, out_path);
        } else if (arg == "--extend") {
            if (build_extensions) throw std::invalid_argument("Repeated --extend");
            build_extensions = true;
        } else if (arg == "-e" || arg == "--extended") {
            fqdup::take_once(i, argc, argv, extensions);
        } else if (arg == "--out-damaged" && i + 1 < argc) {
            out_damaged_path = argv[++i];
        } else if (arg == "--out-undamaged" && i + 1 < argc) {
            out_undamaged_path = argv[++i];
        } else if (arg == "--split-threshold" && i + 1 < argc) {
            split_threshold = profile_cli::number(argv[++i]);
        } else if (arg == "--min-length" && i + 1 < argc) {
            min_length = profile_cli::integer(argv[++i]);
        } else if (arg == "--max-length" && i + 1 < argc) {
            max_length = profile_cli::integer(argv[++i]);
        } else if (arg == "--max-mem" && i + 1 < argc) {
            max_mem_gb = profile_cli::number(argv[++i]);
        } else if ((arg == "-c" || arg == "--cluster-stats") && i + 1 < argc) {
            cluster_path = argv[++i];
        } else if (arg == "--prior-fqcl" && i + 1 < argc) {
            prior_fqcl_path = argv[++i];
        } else if (arg == "--cluster-format" && i + 1 < argc) {
            fqcl_path = argv[++i];
        } else if (arg == "--no-revcomp") {
            use_revcomp = false;
        } else if (arg == "--pair-links") {
            if (!pair_path.empty() || ++i >= argc || !argv[i][0] || argv[i][0] == '-')
                throw std::invalid_argument("Provide --pair-links once with a TSV file path");
            pair_path = argv[i];
            if (output_wants_gzip(pair_path))
                throw std::invalid_argument("--pair-links writes plain TSV");
        } else if (arg == "--capture-evidence") {
            if (!evidence_path.empty() || ++i >= argc || !argv[i][0] || argv[i][0] == '-')
                throw std::invalid_argument("Provide --capture-evidence once with a TSV file path");
            evidence_path = argv[i];
            if (output_wants_gzip(evidence_path))
                throw std::invalid_argument("--capture-evidence writes plain TSV, use an uncompressed file path");
        } else if (arg == "--evidence") {
            if (!errcor.mate_evidence.empty() || ++i >= argc || !argv[i][0] || argv[i][0] == '-')
                throw std::invalid_argument("Provide --evidence once with the evidence.bin file from merge");
            errcor.mate_evidence = argv[i];
        } else if (arg == "--mate1" || arg == "--mate2") {
            auto& path = arg == "--mate1" ? errcor.mate1 : errcor.mate2;
            if (!path.empty() || ++i >= argc || !argv[i][0] || argv[i][0] == '-')
                throw std::invalid_argument("Provide " + arg + " once with a FASTQ path");
            path = argv[i];
        } else if (arg == "--family-model") {
            if (!family_model.empty() || ++i >= argc)
                throw std::invalid_argument("Provide --family-model once with standard, auto, capture, oriented or guarded");
            family_model = argv[i];
            if (family_model != "standard" && family_model != "auto" && family_model != "capture" && family_model != "oriented" && family_model != "guarded")
                throw std::invalid_argument("--family-model must be standard, auto, capture, oriented or guarded");
        } else if (arg == "--error-correct") {
            errcor.enabled = true;
        } else if (arg == "--no-error-correct") {
            errcor.enabled = false;
        } else if (arg == "--errcor-snp-threshold" && i + 1 < argc) {
            errcor.snp_threshold = profile_cli::number(argv[++i]);
        } else if (arg == "--errcor-snp-min-count" && i + 1 < argc) {
            long v = profile_cli::integer(argv[++i], 0, UINT32_MAX);
            if (v < 0) { std::cerr << "Error: --errcor-snp-min-count must be >= 0, got " << v << "\n"; return 1; }
            errcor.snp_min_count = static_cast<uint32_t>(v);
        } else if (arg == "--errcor-bucket-cap" && i + 1 < argc) {
            long v = profile_cli::integer(argv[++i], 0, UINT32_MAX);
            if (v < 0) { std::cerr << "Error: --errcor-bucket-cap must be >= 0 (0 = unlimited), got " << v << "\n"; return 1; }
            errcor.bucket_cap = static_cast<uint32_t>(v);
            bucket_cap_explicit = true;
        } else if (arg == "--errcor-bucket-cap-lowcomplexity") {
            errcor.bucket_cap_lowcomplexity_only = true;
        } else if (arg == "--errcor-bucket-cap-complexity-frac" && i + 1 < argc) {
            errcor.bucket_cap_complexity_frac = profile_cli::number(argv[++i]);
        } else if (arg == "--errcor-snp-cutoff" && i + 1 < argc) {
            long v = profile_cli::integer(argv[++i], 0, UINT32_MAX);
            if (v < 1) { std::cerr << "Error: --errcor-snp-cutoff must be >= 1, got " << v << "\n"; return 1; }
            errcor.snp_low_cov_cutoff = static_cast<uint32_t>(v);
        } else if (arg == "--errcor-snp-factor" && i + 1 < argc) {
            errcor.snp_low_cov_factor = profile_cli::number(argv[++i]);
        } else if (arg == "--errcor-empirical") {
            errcor.legacy_veto = false;
        } else if (arg == "--errcor-legacy-veto") {
            errcor.legacy_veto = true;
        } else if (arg == "--protect-transversions") {
            errcor.protect_transversions = true;
        } else if (arg == "--errcor-adj-len") {
            errcor.adj_len_probe = true;
        } else if (arg == "--errcor-rescue-indels") {
            errcor.rescue_indels = true;
        } else if (arg == "--rescue-min-hits" && i + 1 < argc) {
            int v = profile_cli::integer(argv[++i]);
            if (v < 1) { std::cerr << "Error: --rescue-min-hits must be >= 1, got " << v << "\n"; return 1; }
            errcor.rescue_min_hits = v;
        } else if (arg == "--rescue-topk" && i + 1 < argc) {
            int v = profile_cli::integer(argv[++i]);
            if (v < 1) { std::cerr << "Error: --rescue-topk must be >= 1, got " << v << "\n"; return 1; }
            errcor.rescue_topk = static_cast<uint32_t>(v);
        } else if (arg == "--rescue-bundle-hot" && i + 1 < argc) {
            int v = profile_cli::integer(argv[++i]);
            if (v < 2) { std::cerr << "Error: --rescue-bundle-hot must be >= 2, got " << v << "\n"; return 1; }
            errcor.rescue_bundle_hot = static_cast<uint32_t>(v);
        } else if (arg == "--rescue-hash-hot" && i + 1 < argc) {
            int v = profile_cli::integer(argv[++i]);
            if (v < 1) { std::cerr << "Error: --rescue-hash-hot must be >= 1, got " << v << "\n"; return 1; }
            errcor.rescue_hash_hot = static_cast<uint32_t>(v);
        } else if (arg == "--rescue-alpha-ins" && i + 1 < argc) {
            errcor.rescue_alpha_ins = profile_cli::number(argv[++i]);
        } else if (arg == "--rescue-alpha-del" && i + 1 < argc) {
            errcor.rescue_alpha_del = profile_cli::number(argv[++i]);
        } else if (arg == "--rescue-mask-bonus" && i + 1 < argc) {
            errcor.rescue_mask_bonus = profile_cli::number(argv[++i]);
        } else if (arg == "--b3-disable") {
            errcor.b3_enabled = false;
        } else if (arg == "--b3-min-n-elig" && i + 1 < argc) {
            errcor.b3_min_n_elig = profile_cli::integer(argv[++i]);
        } else if (arg == "--b3-min-mass" && i + 1 < argc) {
            errcor.b3_min_mass = static_cast<float>(profile_cli::number(argv[++i]));
        } else if (arg == "--b3-deam-threshold" && i + 1 < argc) {
            errcor.b3_deam_threshold = static_cast<float>(profile_cli::number(argv[++i]));
        } else if (arg == "--b3-max-hamming" && i + 1 < argc) {
            int v = profile_cli::integer(argv[++i]);
            if (v < 3 || v > fqdup::b3::kMaxDiffs) {
                std::cerr << "Error: --b3-max-hamming must be 3.." << fqdup::b3::kMaxDiffs
                          << ", got " << v << "\n";
                return 1;
            }
            errcor.b3_max_hamming = v;
        } else if (arg == "--b3-count-ratio" && i + 1 < argc) {
            errcor.b3_count_ratio = profile_cli::number(argv[++i]);
        } else if ((arg == "-p" || arg == "--threads") && i + 1 < argc) {
            int v = profile_cli::integer(argv[++i]);
            if (v < 0) { std::cerr << "Error: " << arg << " must be >= 0 (0 = auto), got " << v << "\n"; return 1; }
            errcor.threads = static_cast<unsigned>(v);
        } else if (arg == "--library-type" && i + 1 < argc) {
            std::string lt(argv[++i]);
            if (lt == "ss" || lt == "single-stranded")
                forced_library_type = taph::SampleDamageProfile::LibraryType::SINGLE_STRANDED;
            else if (lt == "ds" || lt == "double-stranded")
                forced_library_type = taph::SampleDamageProfile::LibraryType::DOUBLE_STRANDED;
            else if (lt == "auto")
                forced_library_type = taph::SampleDamageProfile::LibraryType::UNKNOWN;
            else { std::cerr << "Error: Unknown --library-type: " << lt << " (use auto, ds, ss)\n"; return 1; }
        } else if (arg == "--damage" && i + 1 < argc) {
            std::string m = argv[++i];
            if      (m == "off")      { damage_qc_enabled = false; damage_auto = false; }
            else if (m == "report")   { damage_qc_enabled = true;  damage_auto = false; }
            else if (m == "collapse") { damage_qc_enabled = true;  damage_auto = true;  }
            else { std::cerr << "Error: --damage must be off|report|collapse, got " << m << "\n"; return 1; }
        } else if (arg == "--damage-dmax" && i + 1 < argc) {
            std::string v = argv[++i];
            auto comma = v.find(',');
            if (comma != std::string::npos) {
                damage_dmax5 = amplitude(v.substr(0, comma));
                damage_dmax3 = amplitude(v.substr(comma + 1));
            } else {
                damage_dmax5 = damage_dmax3 = amplitude(v);
            }
        } else if (arg == "--damage-dmax5" && i + 1 < argc) {
            damage_dmax5 = amplitude(argv[++i]);
        } else if (arg == "--damage-dmax3" && i + 1 < argc) {
            damage_dmax3 = amplitude(argv[++i]);
        } else if (arg == "--damage-lambda" && i + 1 < argc) {
            damage_lambda5 = damage_lambda3 = profile_cli::number(argv[++i]);
        } else if (arg == "--damage-lambda5" && i + 1 < argc) {
            damage_lambda5 = profile_cli::number(argv[++i]);
        } else if (arg == "--damage-lambda3" && i + 1 < argc) {
            damage_lambda3 = profile_cli::number(argv[++i]);
        } else if (arg == "--damage-bg" && i + 1 < argc) {
            damage_bg = profile_cli::number(argv[++i]);
        } else if (arg == "--mask-threshold" && i + 1 < argc) {
            mask_threshold = profile_cli::number(argv[++i]);
        } else if (arg == "--pcr-cycles" && i + 1 < argc) {
            pcr_cycles = profile_cli::integer(argv[++i]);
        } else if (arg == "--pcr-efficiency" && i + 1 < argc) {
            pcr_efficiency = profile_cli::number(argv[++i]);
        } else if (arg == "--pcr-error-rate" && i + 1 < argc) {
            pcr_phi = profile_cli::number(argv[++i]);
        } else if (arg == "--damage-deam-sample" && i + 1 < argc) {
            long long v = profile_cli::integer(argv[++i], 0, INT64_MAX);
            if (v < 0) {
                std::cerr << "Error: --damage-deam-sample must be >= 0 (0 = scan all), got "
                          << v << "\n";
                return 1;
            }
            damage_deam_max_reads = static_cast<int64_t>(v);
        } else if (arg == "--damage-scan" && i + 1 < argc) {
            long long v = profile_cli::integer(argv[++i], 0, INT64_MAX);
            if (v < 0) {
                std::cerr << "Error: --damage-scan must be >= 0 (0 = scan all), got "
                          << v << "\n";
                return 1;
            }
            damage_qc_scan_reads = static_cast<int64_t>(v);
        } else if (arg == "--damage-clip-pass" && i + 1 < argc) {
            std::string v(argv[++i]);
            if      (v == "off")    damage_clip_policy = DamageClipPolicy::Off;
            else if (v == "report") damage_clip_policy = DamageClipPolicy::ReportOnly;
            else if (v == "refit")  damage_clip_policy = DamageClipPolicy::Refit;
            else {
                std::cerr << "Error: --damage-clip-pass must be off|report|refit, got " << v << "\n";
                return 1;
            }
        } else if (arg == "--subst-in" && i + 1 < argc) {
            subst_in_path = argv[++i];
        } else {
            std::cerr << "Error: Unexpected argument: " << arg << "\n\n";
            fqdup::command_help(std::cerr, "derep");
            return 1;
        }
    }

    if (build_extensions && !extensions.empty())
        throw std::invalid_argument("Choose either --extend or --extended FILE");
    if ((build_extensions || !extensions.empty()) && !prior_fqcl_path.empty())
        throw std::invalid_argument("Extension groups already provide counts. Use --prior-fqcl only with plain derep.");
    if (out_path.empty() && (!out_damaged_path.empty() || !out_undamaged_path.empty()))
        out_path = "/dev/null";  // allow omitting -o when only split outputs wanted
    if (in_path.empty() || out_path.empty()) {
        std::cerr << "Error: Missing required arguments (-i and -o)\n\n";
        fqdup::command_help(std::cerr, "derep");
        return 1;
    }

    // Declare-once fallback: inherit a merge-DECLARED library type from a bsubst trailer
    // when --library-type is absent (explicit --library-type wins; a merge auto-detected
    // type does not propagate). Symmetric with `profile --subst-in`.
    if (forced_library_type == taph::SampleDamageProfile::LibraryType::UNKNOWN && !subst_in_path.empty()) {
        static const uint8_t BMAGIC_V3[8] = {'B','S','U','B','S','T',0x03,0x00};
        FILE* bf = fopen(subst_in_path.c_str(), "rb");
        if (bf) {
            uint8_t m[8];  // trailer follows magic(8)+pairs(8)+bases(8)+npos(4)+fwd(3840)+rev(3840)+all(128)
            if (fread(m, 1, 8, bf) == 8 && memcmp(m, BMAGIC_V3, 8) == 0
                && fseek(bf, 8 + 8 + 4 + 3840 + 3840 + 128, SEEK_CUR) == 0) {
                uint8_t ss8 = 0, src8 = 0;  // src8: 1=declared at merge, 0=auto-detected
                if (fread(&ss8, 1, 1, bf) == 1 && fread(&src8, 1, 1, bf) == 1 && src8)
                    forced_library_type = ss8 ? taph::SampleDamageProfile::LibraryType::SINGLE_STRANDED
                                              : taph::SampleDamageProfile::LibraryType::DOUBLE_STRANDED;
            }
            fclose(bf);
        }
    }
    if (min_length < 0) {
        std::cerr << "Error: --min-length must be >= 0 (0 = disabled)\n";
        return 1;
    }
    if (max_length != 0 && max_length < min_length) {
        std::cerr << "Error: --max-length (" << max_length << ") must be 0 (disabled) or >= --min-length ("
                  << min_length << ")\n";
        return 1;
    }

    // Validate parameter ranges
    if (pcr_efficiency < 0.0 || pcr_efficiency > 1.0) {
        std::cerr << "Error: --pcr-efficiency must be in [0, 1], got "
                  << pcr_efficiency << "\n";
        return 1;
    }
    if (pcr_phi <= 0.0) {
        std::cerr << "Error: --pcr-error-rate must be > 0, got " << pcr_phi << "\n";
        return 1;
    }
    if (pcr_cycles < 0) {
        std::cerr << "Error: --pcr-cycles must be >= 0, got " << pcr_cycles << "\n";
        return 1;
    }
    if (mask_threshold <= 0.0 || mask_threshold >= 1.0) {
        std::cerr << "Error: --mask-threshold must be in (0, 1), got "
                  << mask_threshold << "\n";
        return 1;
    }
    if (errcor.snp_threshold < 0.0 || errcor.snp_threshold > 1.0) {
        std::cerr << "Error: --errcor-snp-threshold must be in [0, 1], got "
                  << errcor.snp_threshold << "\n";
        return 1;
    }
    const bool manual_damage = damage_dmax5 >= 0 || damage_dmax3 >= 0;
    if (manual_damage && !damage_auto)
        throw std::invalid_argument("--damage-dmax overrides require --damage collapse");
    if (max_mem_gb < 0 || damage_bg < 0 || damage_bg > 1)
        throw std::invalid_argument("Require --max-mem >= 0 and --damage-bg in [0,1]");
    if (damage_lambda5 <= 0.0 || damage_lambda3 <= 0.0) {
        std::cerr << "Error: --damage-lambda values must be > 0\n";
        return 1;
    }

    if (errcor.rescue_min_hits > UINT16_MAX || errcor.rescue_alpha_ins < 0 ||
        errcor.rescue_alpha_del < 0 || errcor.b3_deam_threshold < 0 ||
        errcor.b3_deam_threshold > 1 || errcor.b3_min_mass < 0 || errcor.b3_count_ratio <= 0)
        throw std::invalid_argument("Invalid indel rescue or B3 parameter");
    const bool saved_mates = !errcor.mate_evidence.empty();
    // Raw mates for the report must never trigger the mate correction model.
    std::string pair_one, pair_two;
    if (!pair_path.empty()) {
        if (family_model != "oriented" || !errcor.enabled || saved_mates ||
            errcor.mate1.empty() || errcor.mate2.empty())
            throw std::invalid_argument("--pair-links requires --family-model oriented, correction, --mate1 and --mate2");
        pair_one.swap(errcor.mate1);
        pair_two.swap(errcor.mate2);
        if (std::filesystem::equivalent(pair_one, pair_two) ||
            std::filesystem::equivalent(pair_one, in_path) ||
            std::filesystem::equivalent(pair_two, in_path))
            throw std::invalid_argument("Merged input and raw mates must be distinct");
    }
    if (saved_mates && (!errcor.mate1.empty() || !errcor.mate2.empty()))
        throw std::invalid_argument("Choose --evidence or --mate1 and --mate2");
    if (family_model.empty())
        family_model = !saved_mates && errcor.mate1.empty() && errcor.mate2.empty() ? "standard" : "guarded";
    errcor.quality_families = family_model != "standard";
    errcor.capture_families = family_model == "capture";
    errcor.oriented_families = family_model == "oriented" || family_model == "guarded";
    if (errcor.oriented_families) use_revcomp = false;
    if (saved_mates) {
        if (family_model != "guarded" || !errcor.enabled)
            throw std::invalid_argument("--evidence requires guarded families and error correction");
        if (std::filesystem::equivalent(in_path, errcor.mate_evidence))
            throw std::invalid_argument("Merged FASTQ and mate evidence must be different files");
    } else if (family_model == "guarded") {
        if (!errcor.enabled || errcor.mate1.empty() || errcor.mate2.empty())
            throw std::invalid_argument("guarded requires distinct --mate1 and --mate2 files and error correction");
        if (std::filesystem::equivalent(in_path, errcor.mate1) ||
            std::filesystem::equivalent(in_path, errcor.mate2) ||
            std::filesystem::equivalent(errcor.mate1, errcor.mate2))
            throw std::invalid_argument("Merged input and raw mates must be three distinct files");
    } else if (!errcor.mate1.empty() || !errcor.mate2.empty())
        throw std::invalid_argument("Raw mates are only compatible with --family-model guarded");
    if (!evidence_path.empty() && (!errcor.capture_families || !errcor.enabled))
        throw std::invalid_argument("--capture-evidence requires --family-model capture");
    if (errcor.quality_families) {
        if (!incompatible_model_flag.empty())
            throw std::invalid_argument("--family-model " + family_model + " conflicts with " + incompatible_model_flag);
        if (damage_auto || build_extensions || !extensions.empty() || !prior_fqcl_path.empty())
            throw std::invalid_argument("--family-model " + family_model + " requires original unmasked FASTQ, without extensions or prior counts");
    }
    if (!fqcl_path.empty() && (!errcor.enabled || errcor.adj_len_probe || errcor.rescue_indels))
        throw std::invalid_argument("--cluster-format requires substitution-only PCR correction");

    // Include the implicit log before opening it. Multiple null sinks can
    // safely discard independent streams, but no regular file may alias.
    std::vector<std::string> outputs{"fqdup-derep.log"};
    for (const auto* path : {&out_path, &cluster_path, &fqcl_path, &evidence_path, &pair_path,
                             &out_damaged_path, &out_undamaged_path})
        if (*path != "/dev/null") outputs.push_back(*path);
    profile_cli::check_paths({in_path, extensions, prior_fqcl_path, subst_in_path, errcor.mate1, errcor.mate2,
                              errcor.mate_evidence, pair_one, pair_two}, outputs);
    const InputSnapshot source(in_path);
    const InputSnapshot extra(extensions.empty() ? in_path : extensions);
    profile_cli::PendingOutput reads(out_path), counts(cluster_path), history(fqcl_path),
                               evidence(evidence_path), pair_report(pair_path),
                               damaged(out_damaged_path), undamaged(out_undamaged_path);
    init_logger("fqdup-derep.log");
    log_info("=== fqdup derep: Single-file two-pass deduplication ===");
    log_info("Input: " + in_path);
    log_info("Output: " + out_path);
    if (!cluster_path.empty())
        log_info("Cluster output: " + cluster_path);
    log_info("Reverse-complement: " + std::string(use_revcomp ? "enabled" : "disabled"));
    log_info(std::string("Damage mode: ") +
             (damage_auto ? "collapse" :
              (damage_qc_enabled ? "report" : "off")) +
             (manual_damage ? " (manual d_max override)" : ""));
    log_info("PCR error correction: " + std::string(family_model == "guarded" ? "mate-guarded families" :
             errcor.oriented_families ? "oriented families (experimental)" :
             errcor.capture_families ? "capture families (experimental)" :
             errcor.quality_families ? "automatic families (experimental)" :
             errcor.enabled ? "enabled (default)" : "disabled (--no-error-correct)"));

    // Thread polymerase error rate into Phase 3 adaptive threshold.
    // When --pcr-cycles is given, D_eff is known and pcr_rate is set directly.
    // When --pcr-cycles is not given, D_eff is estimated after Pass 1 from the
    // observed duplication ratio: D_eff = log2(total_reads / unique_reads).
    errcor.pcr_phi = pcr_phi;
    double pcr_total_rate = 0.0;
    if (pcr_cycles > 0) {
        double D_eff = pcr_cycles * std::log2(1.0 + pcr_efficiency);
        pcr_total_rate = pcr_phi * D_eff;
        errcor.pcr_rate = pcr_total_rate;
        log_info("PCR model: phi=" + std::to_string(pcr_phi) +
                 " D_eff=" + std::to_string(D_eff).substr(0, 5) +
                 " rate=" + std::to_string(pcr_total_rate));
    }

    DamageProfile profile;
    profile.mask_threshold = mask_threshold;
    profile.pcr_error_rate = pcr_total_rate;
    DamageQcReport qc_report;

    try {
        const std::string source_path = in_path;
        std::unique_ptr<fqdup::ExtensionInputs> grouped;
        if (build_extensions || !extensions.empty()) {
            grouped = std::make_unique<fqdup::ExtensionInputs>();
            grouped->prepare(in_path, extensions, use_revcomp, errcor.threads, forced_library_type);
            in_path = grouped->representatives();
        }
        // The QC slots and the index workers must share a single thread count.
        if (errcor.threads == 0)
            errcor.threads = std::max(1u, std::thread::hardware_concurrency());
        const InputSnapshot replay(in_path);
        std::unique_ptr<DamageReportSample> sample;
        auto install_fit = [&](DamageEstimate est) {
            profile = est.profile;
            profile.pcr_error_rate = pcr_total_rate;
            if (!damage_auto) profile.enabled = false;
            qc_report = std::move(est.qc);
        };
        if (damage_auto || damage_qc_enabled) {
            DamageEstimateOptions opts;
            opts.mask_threshold     = mask_threshold;
            opts.forced_lib         = forced_library_type;
            opts.qc_enabled         = damage_qc_enabled;
            opts.adapter_scan_reads = damage_qc_scan_reads;
            opts.clip_policy        = damage_qc_enabled ? damage_clip_policy
                                                        : DamageClipPolicy::Off;
            opts.skip_deam_fit      = false;
            opts.max_reads          = damage_deam_max_reads;
            opts.threads            = errcor.threads;
            if (damage_deam_max_reads > 0)
                log_info("Damage deamination fit: sampling first " +
                         std::to_string(damage_deam_max_reads) +
                         " reads (--damage-deam-sample 0 to scan all)");
            if (!damage_auto && !manual_damage && opts.clip_policy != DamageClipPolicy::Refit) {
                sample = std::make_unique<DamageReportSample>(opts);
            } else {
                const auto start = std::chrono::steady_clock::now();
                install_fit(estimate_damage_with_qc(in_path, opts));
                log_info("Phase timer: taph (deamination+QC) = " +
                         DerepEngine::fmt_secs(std::chrono::steady_clock::now() - start));
            }
        }
        if (manual_damage) {
            profile.d_max_5prime  = std::max(0.0, damage_dmax5);
            profile.d_max_3prime  = (damage_dmax3 >= 0.0) ? damage_dmax3 : damage_dmax5;
            profile.lambda_5prime = damage_lambda5;
            profile.lambda_3prime = damage_lambda3;
            profile.background    = damage_bg;
            profile.mask_threshold = mask_threshold;
            profile.pcr_error_rate = pcr_total_rate;
            profile.enabled       = (damage_dmax5 > 0.0 || damage_dmax3 > 0.0);
            profile.ss_mode       = (forced_library_type ==
                                     taph::SampleDamageProfile::LibraryType::SINGLE_STRANDED);
            profile.populate_mask_from_model();
            profile.print_info(/*typical_read_length=*/0, log_info);
        }
        if (damage_auto && errcor.enabled && !profile.enabled) {
            log_warn("WARNING: --error-correct is ON but no ancient DNA damage detected. "
                     "On modern DNA this may absorb genuine low-frequency variants. "
                     "Use --no-error-correct to disable.");
        }

        // In report mode the index can be built before the damage fit is available.
        if (!prior_fqcl_path.empty()) log_info("Prior fqcl: " + prior_fqcl_path);
        DerepEngine engine(use_revcomp, !cluster_path.empty(), profile, errcor,
                           false, bucket_cap_explicit, history.path(), source_path, prior_fqcl_path);
        if (grouped) engine.set_group_counts(std::move(grouped->counts));
        const LengthRange lengths{size_t(min_length), size_t(max_length)};
        engine.set_length_filter(lengths);
        engine.set_evidence(evidence.path());
        if (!pair_path.empty()) engine.track_pairs();
        engine.set_max_mem(max_mem_gb);
        engine.build_index(in_path, sample.get());
        if (sample) {
            const auto start = std::chrono::steady_clock::now();
            install_fit(sample->finish(in_path));
            log_info("Phase timer: QC finalization = " +
                     DerepEngine::fmt_secs(std::chrono::steady_clock::now() - start));
        }

        std::string qc_json;
        if (qc_report.enabled) {
            std::ostringstream q;
            q.precision(6);
            const char* policy_str =
                damage_clip_policy == DamageClipPolicy::Off    ? "off" :
                damage_clip_policy == DamageClipPolicy::Refit  ? "refit" : "report";
            q << "{\"enabled\":true"
              << ",\"clip_policy\":\"" << policy_str << "\""
              << ",\"profile_clipped\":" << (qc_report.profile_clipped ? "true" : "false")
              << ",\"adapter_reads_scanned\":" << qc_report.adapter_reads_scanned
              << ",\"adapter_stubs_5prime\":[";
            for (size_t i = 0; i < qc_report.adapter.stubs5.size(); ++i) {
                if (i) q << ",";
                q << "\"" << qc_report.adapter.stubs5[i] << "\"";
            }
            q << "],\"adapter_stubs_3prime\":[";
            for (size_t i = 0; i < qc_report.adapter.stubs3.size(); ++i) {
                if (i) q << ",";
                q << "\"" << qc_report.adapter.stubs3[i] << "\"";
            }
            q << "],\"hexamer_entropy_5prime\":" << qc_report.hex_stats.entropy_terminal
              << ",\"hexamer_terminal_interior_jsd\":" << qc_report.hex_stats.jsd
              << ",\"d5_hexamer_corrected\":" << qc_report.preservation.d5_hexamer_corrected
              << ",\"flags\":[";
            for (size_t i = 0; i < qc_report.flag_names.size(); ++i) {
                if (i) q << ",";
                q << "\"" << qc_report.flag_names[i] << "\"";
            }
            q << "]}";
            qc_json = q.str();
        }

        // Bug 1: resolve library_type from the user-provided CLI flag.
        // Order: explicit --library-type ds/ss > auto-detected by the deamination fit
        // (when damage_auto produced an evaluable result) > "auto".
        std::string library_type_str = "auto";
        if (forced_library_type ==
                taph::SampleDamageProfile::LibraryType::DOUBLE_STRANDED) {
            library_type_str = "ds";
        } else if (forced_library_type ==
                taph::SampleDamageProfile::LibraryType::SINGLE_STRANDED) {
            library_type_str = "ss";
        } else if (profile.enabled) {
            library_type_str = profile.ss_mode ? "ss" : "ds";
        }

        float effective_split_threshold = split_threshold;
        if (!out_damaged_path.empty() || !out_undamaged_path.empty()) {
            if (profile.d_max_5prime > 0.01f) {
                LsdClassifyParams cls = make_lsd_classify_params(profile);
                if (cls.d_anc > 0.01) {
                    double pi = std::clamp(
                        static_cast<double>(profile.d_max_5prime) / cls.d_anc,
                        1e-6, 1.0 - 1e-6);
                    double log_prior_odds = std::log(pi / (1.0 - pi));
                    effective_split_threshold = static_cast<float>(split_threshold - log_prior_odds);
                    char b[80];
                    std::snprintf(b, sizeof(b), "%.4f  (pi=%.4f  log_prior_odds=%.4f)",
                                  effective_split_threshold, pi, log_prior_odds);
                    log_info("Posterior-adjusted split threshold: " + std::string(b));
                }
            }
            engine.set_split_paths(damaged.path(), undamaged.path(), effective_split_threshold, profile);
        }
        engine.resolve_and_write(in_path, reads.path(), counts.path(), profile,
                                 std::move(qc_json), std::move(library_type_str));
        if (!pair_path.empty()) {
            const InputSnapshot one(pair_one), two(pair_two);
            report_pair_links(in_path, pair_one, pair_two, engine.pair_groups(), lengths, pair_report.path());
            one.verify(pair_one);
            two.verify(pair_two);
        }
        replay.verify(in_path);
        source.verify(source_path);
        if (!extensions.empty()) extra.verify(extensions);
        publish_outputs({{&pair_report, pair_path}, {&evidence, evidence_path}, {&history, fqcl_path}, {&counts, cluster_path},
                         {&damaged, out_damaged_path}, {&undamaged, out_undamaged_path},
                         {&reads, out_path}});
        log_info("=== Deduplication complete ===");
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    shutdown_logger();
    return 0;
}
catch (const std::exception& e) {
    std::cerr << "fqdup derep: " << e.what() << '\n';
    return 1;
}
