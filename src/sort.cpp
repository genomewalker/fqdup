// The reader fills a pool of chunks. Workers sort and write plain FASTQ.
// The final heap merge breaks ties by input chunk number.

#include "cli_help.hpp"
#include <algorithm>
#include <cerrno>
#include <charconv>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <exception>
#include <iostream>
#include <limits>
#include <memory>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <unistd.h>
#include <vector>

#include "fqdup/fastq_types.hpp"  // FastqRecord, FastqReaderBase, make_fastq_reader
#include "fqdup/logger.hpp"
#include "fqdup/fastq_writer.hpp"  // shared FastqWriter (bgzf / isa-l / zlib)

namespace {

constexpr size_t MiB = 1024 * 1024;

static size_t parse_memory_mb(std::string_view text) {
    size_t value = 0;
    const auto* end = text.data() + text.size();
    auto result = std::from_chars(text.data(), end, value);
    if (result.ec != std::errc{} || end - result.ptr > 1) return 0;
    size_t scale = 1;
    if (result.ptr != end) {
        switch (*result.ptr) {
            case 'k': case 'K': value /= 1024; break;
            case 'm': case 'M': break;
            case 'g': case 'G': scale = 1024; break;
            case 't': case 'T': scale = MiB; break;
            default: return 0;
        }
    }
    if (value > std::numeric_limits<size_t>::max() / MiB / scale) return 0;
    return value * scale;
}

// Extract read ID from header (remove @ and everything after first space/tab)
static std::string_view trim_id(std::string_view header) {
    size_t pos = (!header.empty() && header[0] == '@') ? 1 : 0;
    size_t sp = header.find_first_of(" \t", pos);
    return (sp == std::string_view::npos) ? header.substr(pos) : header.substr(pos, sp - pos);
}

// Equal-length decimal strings compare numerically in byte order. Keep one
// zero for an all-zero suffix so the bare prefix still sorts before it.
struct NaturalKey {
    std::string_view prefix, digits;

    static NaturalKey from_id(std::string_view id) {
        size_t i = id.size();
        while (i && id[i - 1] >= '0' && id[i - 1] <= '9') --i;
        auto digits = id.substr(i);
        while (digits.size() > 1 && digits.front() == '0') digits.remove_prefix(1);
        return {id.substr(0, i), digits};
    }

    int compare(NaturalKey other) const {
        if (int c = prefix.compare(other.prefix)) return c;
        if (digits.size() != other.digits.size())
            return digits.size() < other.digits.size() ? -1 : 1;
        return digits.compare(other.digits);
    }
};

// Compare the same keys within and across runs. For equal keys, the earlier
// input position wins inside a run and the earlier run wins in the heap.
static NaturalKey key_for(std::string_view header, bool natural) {
    auto id = trim_id(header);
    return natural ? NaturalKey::from_id(id) : NaturalKey{id, {}};
}

static bool precedes(NaturalKey a, size_t i, NaturalKey b, size_t j) {
    int cmp = a.compare(b);
    return cmp ? cmp < 0 : i < j;
}

struct ChunkRecord {
    std::string_view header, seq, plus, qual;
    NaturalKey key;
};

// The fixed payload arena keeps the views valid until this chunk is recycled.
// Charge each record for its four fields, metadata and one sorting index.
class ChunkBuffer {
    size_t capacity_;
    std::unique_ptr<char[]> storage_;
    size_t used_ = 0;
    std::deque<ChunkRecord> rows_;

    std::string_view store(std::string_view field) {
        char* dest = storage_.get() + used_;
        std::memcpy(dest, field.data(), field.size());
        used_ += field.size();
        return {dest, field.size()};
    }

public:
    explicit ChunkBuffer(size_t bytes) : capacity_(bytes) {}

    bool empty() const { return rows_.empty(); }

    bool append(const FastqRecord& record, bool natural) {
        constexpr size_t overhead = sizeof(ChunkRecord) + sizeof(size_t);
        size_t remaining = capacity_ - used_ - rows_.size() * overhead;
        for (size_t bytes : {overhead, record.header.size(), record.seq.size(),
                             record.plus.size(), record.qual.size()}) {
            if (bytes > remaining) {
                if (empty()) throw std::runtime_error("Record too large for chunk, increase --max-memory");
                return false;
            }
            remaining -= bytes;
        }
        if (!storage_) storage_.reset(new char[capacity_]);
        auto header = store(record.header);
        rows_.push_back({header, store(record.seq), store(record.plus), store(record.qual),
                         key_for(header, natural)});
        return true;
    }

    void write_run(const std::string& path) {
        std::vector<size_t> order(rows_.size());
        std::iota(order.begin(), order.end(), size_t{0});
        std::sort(order.begin(), order.end(), [&](size_t i, size_t j) {
            return precedes(rows_[i].key, i, rows_[j].key, j);
        });
        FastqWriter writer(path, false);
        for (size_t i : order) {
            const auto& row = rows_[i];
            writer.write_fields(row.header.data(), row.header.size(), row.seq.data(), row.seq.size(),
                                row.plus.data(), row.plus.size(), row.qual.data(), row.qual.size());
        }
        writer.close();
        rows_.clear();
        used_ = 0;
    }
};

// The caller may share the temporary directory with other sorting jobs.
struct SortWorkspace {
    std::string path;
    explicit SortWorkspace(const std::string& parent)
        : path(parent + "/.fqdup-sort-XXXXXX") {
        if (!::mkdtemp(path.data()))
            throw std::runtime_error("cannot create private sort directory in " + parent +
                                     ": " + std::strerror(errno));
    }
    SortWorkspace(const SortWorkspace&) = delete;
    SortWorkspace& operator=(const SortWorkspace&) = delete;
    ~SortWorkspace() { ::rmdir(path.c_str()); }
};

class ExternalSorter {
    size_t memory_bytes_;
    std::string temp_dir_;
    int threads_;
    bool natural_;
    std::vector<std::string> files_;

    std::string next_path() {
        files_.push_back(temp_dir_ + "/chunk_" + std::to_string(files_.size()) + ".fq");
        return files_.back();
    }

    void create_chunks(const std::string& input) {
        auto reader = make_fastq_reader(input);
        log_info("Decompression: " + std::string(reader->backend_name()));
        // One reader and up to one chunk per writer. A single thread writes inline.
        const size_t writers = threads_ - 1;
        const size_t capacity = memory_bytes_ / threads_;
        if (capacity < sizeof(ChunkRecord) + sizeof(size_t))
            throw std::runtime_error("Insufficient --max-memory for the requested thread count");
        log_info("Chunk budget: " + std::to_string(capacity) + " bytes per buffer");

        using Buffer = std::unique_ptr<ChunkBuffer>;
        struct Work { Buffer chunk; std::string path; };
        std::deque<Work> pending;
        std::vector<Buffer> free;
        std::vector<std::thread> workers;
        std::mutex mutex;
        std::condition_variable ready, recycled;
        bool done = false;
        std::exception_ptr failure;
        auto fail = [&] {
            std::lock_guard<std::mutex> lock(mutex);
            if (!failure) failure = std::current_exception();
            ready.notify_all();
            recycled.notify_all();
        };
        auto worker = [&] {
            try {
                for (;;) {
                    std::unique_lock<std::mutex> lock(mutex);
                    ready.wait(lock, [&]{ return failure || done || !pending.empty(); });
                    if (failure || pending.empty()) return;
                    auto work = std::move(pending.front());
                    pending.pop_front();
                    lock.unlock();
                    work.chunk->write_run(work.path);
                    lock.lock();
                    free.push_back(std::move(work.chunk));
                    recycled.notify_one();
                }
            } catch (...) {
                fail();
            }
        };

        // Each worker adds one reusable buffer. Start a worker only when a
        // full chunk needs a writer and no existing buffer is available.
        auto chunk = std::make_unique<ChunkBuffer>(capacity);
        auto submit = [&] {
            auto path = next_path();  // the reader assigns run numbers in input order
            if (!writers) {
                chunk->write_run(path);
                return;
            }
            std::unique_lock<std::mutex> lock(mutex);
            if (failure) std::rethrow_exception(failure);
            if (free.empty() && workers.size() < writers) {
                free.push_back(std::make_unique<ChunkBuffer>(capacity));
                workers.emplace_back(worker);
            }
            pending.push_back({std::move(chunk), std::move(path)});
            ready.notify_one();
            recycled.wait(lock, [&]{ return failure || !free.empty(); });
            if (failure) std::rethrow_exception(failure);
            chunk = std::move(free.back());
            free.pop_back();
        };

        try {
            FastqRecord rec;
            while (reader->read(rec)) {
                if (!chunk->append(rec, natural_)) {
                    submit();
                    chunk->append(rec, natural_); // empty buffer, appends or throws
                }
            }
            if (!chunk->empty()) chunk->write_run(next_path());
        } catch (...) {
            fail();
        }
        {
            std::lock_guard<std::mutex> lock(mutex);
            done = true;
        }
        ready.notify_all();
        for (auto& thread : workers) thread.join();
        if (failure) std::rethrow_exception(failure);
        log_info("Sorted runs: " + std::to_string(files_.size()));
    }

    void merge_chunks(const std::string& output) {
        const bool compress = output_wants_gzip(output);
        // A hard link publishes a single run without replacing an existing
        // destination. The sorter removes the temporary name on destruction.
        if (files_.size() == 1 && !compress && output != "-" &&
            ::link(files_.front().c_str(), output.c_str()) == 0) return;

        // Move only indices in the heap. Each head owns the strings behind its
        // key, including small strings. A key is updated while its index is out.
        struct Head {
            std::unique_ptr<FastqReaderBase> reader;
            FastqRecord record;
            NaturalKey key;
        };
        std::vector<Head> heads(files_.size());
        std::vector<size_t> heap;
        heap.reserve(heads.size());
        auto advance = [&](size_t i) {
            auto& h = heads[i];
            if (!h.reader->read(h.record)) return false;
            h.key = key_for(h.record.header, natural_);
            return true;
        };
        auto later = [&](size_t i, size_t j) {
            return precedes(heads[j].key, j, heads[i].key, i);
        };
        for (size_t i = 0; i < heads.size(); ++i) {
            heads[i].reader = make_fastq_reader(files_[i]);
            if (advance(i)) heap.push_back(i);
        }
        std::make_heap(heap.begin(), heap.end(), later);
        FastqWriter writer(output, compress, threads_);
        while (!heap.empty()) {
            std::pop_heap(heap.begin(), heap.end(), later);
            const size_t i = heap.back();
            writer.write(heads[i].record);
            if (advance(i)) std::push_heap(heap.begin(), heap.end(), later);
            else heap.pop_back();
        }
        writer.close();
    }

public:
    ExternalSorter(size_t mb, const std::string& dir, int threads, bool natural)
        : memory_bytes_(mb * MiB), temp_dir_(dir), threads_(threads), natural_(natural) {}

    ~ExternalSorter() {
        for (const auto& f : files_) std::remove(f.c_str());
    }

    void sort(const std::string& input, const std::string& output) {
        create_chunks(input);
        merge_chunks(output);
    }
};

}  // namespace

int sort_main(int argc, char** argv) {
    std::string input, output, temp_dir = ".";
    size_t max_memory_mb = 0;
    int threads = 0;
    bool natural_order = false;

    for (int i = 1; i < argc; ++i) {
        std::string arg(argv[i]);
        if ((arg == "-i" || arg == "--input") && i + 1 < argc) input = argv[++i];
        else if ((arg == "-o" || arg == "--output") && i + 1 < argc) output = argv[++i];
        else if (arg == "--max-memory" && i + 1 < argc) {
            max_memory_mb = parse_memory_mb(argv[++i]);
            if (!max_memory_mb) {
                std::cerr << "Invalid --max-memory (minimum 1M, units K, M, G or T)\n";
                return 1;
            }
        } else if ((arg == "-p" || arg == "--threads") && i + 1 < argc) {
            std::string_view text(argv[++i]);
            const auto* end = text.data() + text.size();
            auto result = std::from_chars(text.data(), end, threads);
            if (result.ec != std::errc{} || result.ptr != end || threads < 1) {
                std::cerr << "Invalid --threads (expected a positive integer)\n";
                return 1;
            }
        } else if ((arg == "-t" || arg == "--temp-dir") && i + 1 < argc) temp_dir = argv[++i];
        else if (arg == "-N" || arg == "--natural") natural_order = true;
        else if (arg == "-h" || arg == "--help" || arg == "--help-advanced") {
            fqdup::command_help(std::cout, "sort", arg == "--help-advanced");
            return 0;
        } else {
            std::cerr << "fqdup sort: Unexpected argument '" << arg << "'. See fqdup sort --help.\n";
            return 1;
        }
    }

    if (input.empty() || output.empty() || max_memory_mb == 0) {
        std::cerr << "Error: Missing required arguments\n";
        fqdup::command_help(std::cerr, "sort");
        return 1;
    }

    if (threads <= 0) {
        threads = std::thread::hardware_concurrency();
        if (threads < 1) threads = 1;
    }

    std::string log_file = temp_dir + "/fqdup-sort.log";
    init_logger(log_file.c_str());

    log_info("Input: " + input);
    log_info("Output: " + output);
    log_info("Chunk budget: " + std::to_string(max_memory_mb) + " MiB");
    log_info("Threads: " + std::to_string(threads));
    log_info("Temp dir: " + temp_dir);
    log_info("Natural order: " + std::string(natural_order ? "enabled" : "disabled"));

    try {
        SortWorkspace workspace(temp_dir);
        ExternalSorter sorter(max_memory_mb, workspace.path, threads, natural_order);
        sorter.sort(input, output);
        log_info("=== Complete ===");
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    } catch (...) {
        std::cerr << "Error: sort failed (corrupt or truncated input?)\n";
        return 1;
    }

    shutdown_logger();
    return 0;
}
