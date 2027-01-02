// fqdup trim — detect and remove 5'/3' adapter stubs from collapsed FASTQ
//
// Pass 1 (pre-scan, --scan-reads): hexamer frequency analysis → detect stubs
// Pass 2 (all reads):              parallel clip pipeline → ordered BGZF output
//
// Pipeline: producer (reader) → bounded clip queue → N clip workers
//                                                  → ordered output queue → writer thread

#include "fqdup/fastq_common.hpp"
#include "fqdup/trim_single.hpp"
#include "taph/library_interpretation.hpp"

#include <algorithm>
#include <array>
#include <condition_variable>
#include <cstdint>
#include <deque>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

static constexpr int BATCH_SZ = 4096;
static constexpr int kStubLength = 6;  // taph::encode_hex_at
static constexpr int kMinScanLength = 30;

// One midpoint observation per usable end. Opposite ends may have different
// usable reads, but the two histograms within a contrast always have equal mass.
struct StubCounts {
    static constexpr int words = 1 << (2 * kStubLength);
    std::array<uint64_t, words> terminal{}, interior{};

    void observe(int end, int mid) {
        if (end < 0 || mid < 0) return;
        ++terminal[end];
        ++interior[mid];
    }

    std::vector<std::string> candidates(bool five_prime) const {
        // Operating choices for automatic clipping, not confidence levels.
        constexpr uint64_t min_interior = 20;
        constexpr uint64_t fold = 8;
        constexpr size_t max_stubs = 5;
        std::vector<int> hits;
        for (int i = 0; i < words; ++i) {
            if (interior[i] >= min_interior &&
                terminal[i] > static_cast<__uint128_t>(fold) * interior[i])
                hits.push_back(i);
        }
        // Rank exact fractions. A small additive offset biases ties towards
        // higher coverage and can change whether a leading T vetoes both ends.
        std::sort(hits.begin(), hits.end(), [&](int a, int b) {
            const auto lhs = static_cast<__uint128_t>(terminal[a]) * interior[b];
            const auto rhs = static_cast<__uint128_t>(terminal[b]) * interior[a];
            return lhs == rhs ? a < b : lhs > rhs;
        });
        std::vector<std::string> out;
        for (int key : hits) {
            const auto word = taph::decode_hex(key);
            if (five_prime && word[0] == 'T') {
                if (key == hits.front()) return {};
                continue;
            }
            if (!five_prime && word[kStubLength - 1] == 'A') continue;
            out.emplace_back(word.data(), kStubLength);
            if (out.size() == max_stubs) break;
        }
        return out;
    }
};

static void count_stub_pairs(const std::string& seq, StubCounts& five, StubCounts& three) {
    const int len = static_cast<int>(seq.size());
    if (len < kMinScanLength) return;
    const int mid = taph::encode_hex_at(seq, len / 2 - kStubLength / 2);
    if (mid < 0) return;
    five.observe(taph::encode_hex_at(seq, 0), mid);
    three.observe(taph::encode_hex_at(seq, len - kStubLength), mid);
}

// ---- batch -----------------------------------------------------------------
struct TrimBatch {
    uint64_t              id        = 0;
    std::vector<FastqRecord> records;
    int64_t               n_clipped5 = 0;
    int64_t               n_clipped3 = 0;
    int64_t               n_dropped  = 0;
};

// ---- bounded clip queue (producer → workers) --------------------------------
struct ClipQueue {
    std::mutex              mtx;
    std::condition_variable cv_ne, cv_nf;
    std::deque<TrimBatch>   q;
    bool                    done      = false;
    int                     max_depth;

    explicit ClipQueue(int d) : max_depth(d) {}

    void push(TrimBatch&& b) {
        std::unique_lock lk(mtx);
        cv_nf.wait(lk, [&]{ return (int)q.size() < max_depth || done; });
        q.push_back(std::move(b));
        cv_ne.notify_one();
    }

    bool pop(TrimBatch& b) {
        std::unique_lock lk(mtx);
        cv_ne.wait(lk, [&]{ return !q.empty() || done; });
        if (q.empty()) return false;
        b = std::move(q.front());
        q.pop_front();
        cv_nf.notify_one();
        return true;
    }

    void set_done() {
        std::unique_lock lk(mtx);
        done = true;
        cv_ne.notify_all();
        cv_nf.notify_all();
    }
};

// ---- ordered output queue (workers → writer thread) -------------------------
struct OutQueue {
    std::mutex                      mtx;
    std::condition_variable         cv;
    std::map<uint64_t, TrimBatch>   pending;
    bool                            done = false;

    void push(TrimBatch&& b) {
        std::unique_lock lk(mtx);
        pending.emplace(b.id, std::move(b));
        cv.notify_one();
    }

    // Pop batch with exactly `expected_id`; returns false when done+empty.
    bool pop_ordered(uint64_t expected_id, TrimBatch& out) {
        std::unique_lock lk(mtx);
        cv.wait(lk, [&]{ return pending.count(expected_id) || done; });
        auto it = pending.find(expected_id);
        if (it == pending.end()) return false;
        out = std::move(it->second);
        pending.erase(it);
        return true;
    }

    void set_done() {
        std::unique_lock lk(mtx);
        done = true;
        cv.notify_all();
    }
};

// ---- clip worker ------------------------------------------------------------
static void clip_worker(ClipQueue& in_q, OutQueue& out_q,
                        const std::vector<std::string>& stubs5,
                        const std::vector<std::string>& stubs3,
                        bool repeat_manual_3prime, int min_length, int max_length) {
    TrimBatch batch;
    while (in_q.pop(batch)) {
        for (auto& rec : batch.records) {
            if (!stubs5.empty() && (int)rec.seq.size() >= kStubLength) {
                for (const auto& s : stubs5) {
                    if (rec.seq.compare(0, kStubLength, s) == 0) {
                        rec.seq.erase(0, kStubLength);
                        rec.qual.erase(0, kStubLength);
                        ++batch.n_clipped5;
                        break;
                    }
                }
            }
            if (!stubs3.empty()) {
                // Enrichment was measured at the original terminus only.
                // A manual --stub3 also requests removal of tandem matches.
                const size_t initial = rec.seq.size();
                size_t end = initial;
                while (end >= 2 * kStubLength) {
                    const auto match = [&](const std::string& word) {
                        return rec.seq.compare(end - kStubLength, kStubLength, word) == 0;
                    };
                    if (std::none_of(stubs3.begin(), stubs3.end(), match)) break;
                    end -= kStubLength;
                    if (!repeat_manual_3prime) break;
                }
                if (end != initial) {
                    rec.seq.resize(end);
                    rec.qual.resize(end);
                    ++batch.n_clipped3;
                }
            }
            if ((int)rec.seq.size() < min_length ||
                (max_length > 0 && (int)rec.seq.size() > max_length)) {
                ++batch.n_dropped;
                rec.seq.clear();  // sentinel: writer skips empty-seq records
            }
        }
        out_q.push(std::move(batch));
    }
}

// ---- usage -----------------------------------------------------------------
static void usage() {
    std::cerr <<
        "Usage: fqdup trim -i FILE -o FILE [options]\n\n"
        "Raw single-end mode: fqdup trim --single-end --help\n\n"
        "Detect and remove 5'/3' adapter stubs from collapsed FASTQ.\n"
        "Uses hexamer frequency analysis on the first --scan-reads reads\n"
        "to detect stubs, then clips at most one word per end.\n\n"
        "Required:\n"
        "  -i FILE          Input FASTQ (.gz or plain)\n"
        "  -o FILE          Output FASTQ (.gz)\n\n"
        "Options:\n"
        "  -p N             Threads (default: all cores)\n"
        "  --scan-reads N   Reads sampled for stub detection (default: 1000000; 0=all)\n"
        "  --min-length N   Discard trimmed reads shorter than N bp (default: 15)\n"
        "  --max-length N   Discard trimmed reads longer than N bp (default: off)\n"
        "  --stub5 SEQ      Force literal 6-base 5' stub (skip detection)\n"
        "  --stub3 SEQ      Clip repeated literal 6-base 3' stubs (skip detection)\n"
        "  -h, --help       Show this help\n";
}

// ---- main ------------------------------------------------------------------
int trim_main(int argc, char** argv) {
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--single-end") return trim_single_main(argc, argv);
        if ((a == "-i" || a == "--input" || a == "-o" || a == "--output" ||
             a == "-p" || a == "--threads" || a == "--scan-reads" ||
             a == "--min-length" || a == "--max-length" || a == "--stub5" || a == "--stub3") && i + 1 < argc) ++i;
    }
    std::string in_path, out_path;
    int64_t scan_reads = 1'000'000;
    int     min_length = 15;
    int     max_length = 0;   // 0=disabled (no upper cap)
    int     n_threads  = static_cast<int>(std::max(1u, std::thread::hardware_concurrency()));
    std::string forced_stub5, forced_stub3;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if      ((a == "-i" || a == "--input")   && i+1 < argc) { in_path  = argv[++i]; }
        else if ((a == "-o" || a == "--output")  && i+1 < argc) { out_path = argv[++i]; }
        else if ((a == "-p" || a == "--threads") && i+1 < argc) { n_threads = std::stoi(argv[++i]); }
        else if (a == "--scan-reads"             && i+1 < argc) { scan_reads = std::stoll(argv[++i]); }
        else if (a == "--min-length"             && i+1 < argc) { min_length = std::stoi(argv[++i]); }
        else if (a == "--max-length"             && i+1 < argc) { max_length = std::stoi(argv[++i]); }
        else if (a == "--stub5" || a == "--stub3") {
            const std::string stub = i + 1 < argc ? argv[++i] : "";
            if (stub.size() != kStubLength) {
                std::cerr << "Error: " << a << " requires exactly 6 bases\n";
                return 1;
            }
            if (a == "--stub5") forced_stub5 = stub;
            else forced_stub3 = stub;
        }
        else if (a == "-h" || a == "--help") { usage(); return 0; }
        else { std::cerr << "Error: unknown option '" << a << "'\n"; usage(); return 1; }
    }

    if (in_path.empty() || out_path.empty()) {
        std::cerr << "Error: -i and -o are required\n";
        usage();
        return 1;
    }

    // ---- stub detection or manual override ---------------------------------
    std::vector<std::string> stubs5, stubs3;

    // Single reader opened before detection and kept alive for the trim pass.
    // scan_buf holds records buffered during hexamer analysis (single-pass —
    // no second file open needed). Empty in the forced-stubs branch.
    std::unique_ptr<FastqReaderBase> rdr;
    std::vector<FastqRecord> scan_buf;

    if (!forced_stub5.empty() || !forced_stub3.empty()) {
        if (!forced_stub5.empty()) stubs5.push_back(forced_stub5);
        if (!forced_stub3.empty()) stubs3.push_back(forced_stub3);
        std::cerr << "Stubs (manual):";
        if (!stubs5.empty()) std::cerr << " 5'=" << stubs5[0];
        if (!stubs3.empty()) std::cerr << " 3'=" << stubs3[0];
        std::cerr << "\n";
        rdr = make_fastq_reader(in_path, static_cast<size_t>(n_threads));
    } else {
        std::cerr << "Scanning " << (scan_reads ? std::to_string(scan_reads) : "all")
                  << " reads for adapter stubs...\n";
        auto five = std::make_unique<StubCounts>();
        auto three = std::make_unique<StubCounts>();
        int64_t n = 0;

        if (scan_reads > 0)
            scan_buf.reserve(static_cast<size_t>(scan_reads));
        rdr = make_fastq_reader(in_path, static_cast<size_t>(n_threads));
        FastqRecord rec;
        // Cap BEFORE read(): `read(rec) && n < cap` short-circuits left-to-right, so the
        // iteration that hits the cap has already consumed a record -- it never lands in
        // scan_buf (body skipped) and never reaches the producer below (rdr stays open and
        // resumes after it). That record was silently missing from trim's OUTPUT.
        while ((scan_reads == 0 || n < scan_reads) && rdr->read(rec)) {
            count_stub_pairs(rec.seq, *five, *three);
            ++n;
            scan_buf.push_back(std::move(rec));
        }
        // rdr stays open — remaining records consumed in producer below.

        stubs5 = five->candidates(true);
        if (!stubs5.empty()) stubs3 = three->candidates(false);

        if (stubs5.empty() && stubs3.empty()) {
            std::cerr << "No adapter stubs detected — output will be identical to input.\n";
        } else {
            std::cerr << "Detected stubs:";
            for (const auto& s : stubs5) std::cerr << " 5'=" << s;
            for (const auto& s : stubs3) std::cerr << " 3'=" << s;
            std::cerr << "\n";
        }
    }

    // ---- parallel trim pass ------------------------------------------------
    int clip_threads  = std::max(1, n_threads - 1);  // leave 1 for writer
    int write_threads = std::min(n_threads, 16);

    ClipQueue clip_q(2 * clip_threads);
    OutQueue  out_q;

    // Writer thread: drains out_q in batch-id order, writes to BGZF output.
    int64_t n_in = 0, n_out = 0, n_clipped5 = 0, n_clipped3 = 0, n_dropped = 0;
    uint64_t total_batches = 0;  // set by producer after pushing all batches

    bool compress = output_wants_gzip(out_path);
    FastqWriter writer(out_path, compress, write_threads);

    std::thread writer_thread([&] {
        uint64_t expected = 0;
        TrimBatch batch;
        // Loop until we've consumed all batches (total_batches set by producer).
        // total_batches is written before out_q.set_done(), so the memory order
        // is guaranteed via the mutex inside set_done/pop_ordered.
        while (true) {
            if (!out_q.pop_ordered(expected, batch)) break;
            for (auto& rec : batch.records) {
                ++n_in;
                if (rec.seq.empty()) continue;  // dropped
                writer.write(rec);
                ++n_out;
            }
            n_clipped5 += batch.n_clipped5;
            n_clipped3 += batch.n_clipped3;
            n_dropped  += batch.n_dropped;
            ++expected;
        }
    });

    // Worker threads: clip batches in parallel.
    std::vector<std::thread> workers;
    workers.reserve(clip_threads);
    for (int t = 0; t < clip_threads; ++t)
        workers.emplace_back(clip_worker, std::ref(clip_q), std::ref(out_q),
                             std::cref(stubs5), std::cref(stubs3),
                             !forced_stub3.empty(), min_length, max_length);

    // Producer (main thread): drain scan_buf first (buffered during detection),
    // then continue reading remaining records from the already-open reader.
    {
        FastqRecord rec;
        std::vector<FastqRecord> batch;
        batch.reserve(BATCH_SZ);
        uint64_t batch_id = 0;

        for (auto& r : scan_buf) {
            batch.push_back(std::move(r));
            if ((int)batch.size() == BATCH_SZ) {
                TrimBatch tb;
                tb.id      = batch_id++;
                tb.records = std::move(batch);
                clip_q.push(std::move(tb));
                batch.clear();
                batch.reserve(BATCH_SZ);
            }
        }
        scan_buf.clear();
        scan_buf.shrink_to_fit();

        while (rdr->read(rec)) {
            batch.push_back(std::move(rec));
            if ((int)batch.size() == BATCH_SZ) {
                TrimBatch tb;
                tb.id      = batch_id++;
                tb.records = std::move(batch);
                clip_q.push(std::move(tb));
                batch.clear();
                batch.reserve(BATCH_SZ);
            }
        }
        if (!batch.empty()) {
            TrimBatch tb;
            tb.id      = batch_id++;
            tb.records = std::move(batch);
            clip_q.push(std::move(tb));
        }
        total_batches = batch_id;
    }

    clip_q.set_done();
    for (auto& w : workers) w.join();
    out_q.set_done();
    writer_thread.join();

    std::cerr << "Reads in:         " << n_in      << "\n"
              << "5' clipped:       " << n_clipped5 << " ("
              << (n_in ? 100.0 * n_clipped5 / n_in : 0.0) << "%)\n"
              << "3' clipped:       " << n_clipped3 << " ("
              << (n_in ? 100.0 * n_clipped3 / n_in : 0.0) << "%)\n"
              << "Dropped (<" << min_length << " bp): " << n_dropped  << "\n"
              << "Reads out:        " << n_out      << "\n";

    return 0;
}
