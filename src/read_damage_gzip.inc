// Ordered gzip for the optional read-damage split. A common pool
// compresses fixed byte ranges across all three routes. Only the producer
// touches files, and it drains in submission order, even after a slow block.
// Each chunk is a complete gzip member with a header, CRC and size.
#ifdef HAVE_LIBDEFLATE
#include <libdeflate.h>
#endif
#if defined(HAVE_ISAL) || defined(HAVE_LIBDEFLATE)
#include <condition_variable>
namespace {
class DamageGzip {
    static constexpr size_t bytes = 512 * 1024;
    struct Block {
        std::string plain;
        std::array<uint8_t, bytes + 4096> compressed;
        unsigned route = 0;
        size_t used = 0; // zero means compression failed
        bool ready = false;
        Block() { plain.reserve(bytes); }
    };
    struct Compressor {
#ifdef HAVE_LIBDEFLATE
        using Encoder = std::unique_ptr<libdeflate_compressor,decltype(&libdeflate_free_compressor)>;
        Encoder encoder{nullptr,libdeflate_free_compressor};
        void use_libdeflate() {
            encoder.reset(libdeflate_alloc_compressor(1));
            if (!encoder) throw std::bad_alloc();
            if (libdeflate_gzip_compress_bound(encoder.get(),bytes)>bytes+4096)
                throw std::runtime_error("libdeflate gzip output bound too large");
        }
#endif
#ifdef HAVE_ISAL
        isal_zstream stream;
        std::array<uint8_t, ISAL_DEF_LVL1_DEFAULT> level;
#endif
        void encode(Block &b) {
#ifdef HAVE_LIBDEFLATE
            if (encoder) {
                b.used=libdeflate_gzip_compress(encoder.get(),b.plain.data(),b.plain.size(),
                                               b.compressed.data(),b.compressed.size());
                return;
            }
#endif
#ifdef HAVE_ISAL
            isal_deflate_stateless_init(&stream);
            stream.level = 1;
            stream.level_buf = level.data();
            stream.level_buf_size = static_cast<uint32_t>(level.size());
            stream.gzip_flag = IGZIP_GZIP;
            stream.end_of_stream = 1;
            stream.next_in = reinterpret_cast<uint8_t *>(b.plain.data());
            stream.avail_in = static_cast<uint32_t>(b.plain.size());
            stream.next_out = b.compressed.data();
            stream.avail_out = static_cast<uint32_t>(b.compressed.size());
            b.used = isal_deflate_stateless(&stream) == COMP_OK && stream.avail_in == 0
                         ? stream.total_out : 0;
#else
            b.used=0;
#endif
        }
    };
    std::ofstream out[3];
    std::string pending[3];
    bool submitted[3]{};
    const unsigned workers;
    std::vector<Block> ring;
    std::vector<Compressor> compressors;
    std::vector<std::thread> pool;
    std::mutex mutex;
    std::condition_variable work, done;
    uint64_t issued = 0, claimed = 0, written = 0;
    bool stop = false;

    void run(unsigned id) {
        for (;;) {
            std::unique_lock<std::mutex> lock(mutex);
            work.wait(lock, [&] { return stop || claimed < issued; });
            if (stop) return;
            auto &b = ring[claimed++ % ring.size()];
            lock.unlock();
            compressors[id].encode(b);
            lock.lock();
            b.ready = true;
            lock.unlock();
            done.notify_one();
        }
    }
    void join() {
        {
            std::lock_guard<std::mutex> lock(mutex);
            stop = true;
        }
        work.notify_all();
        for (auto &t : pool)
            if (t.joinable()) t.join();
    }
    void drain() {
        auto &b = ring[written % ring.size()];
        if (workers) {
            std::unique_lock<std::mutex> lock(mutex);
            done.wait(lock, [&] { return b.ready; });
            b.ready = false;
        }
        if (!b.used) throw std::runtime_error("gzip compression failed");
        out[b.route].write(reinterpret_cast<const char *>(b.compressed.data()), b.used);
        ++written;
    }
    void submit(unsigned k) {
        if (issued - written == ring.size()) drain();
        auto &b = ring[issued % ring.size()];
        b.route = k;
        b.plain.swap(pending[k]);
        pending[k].clear();
        submitted[k] = true;
        if (workers) {
            {
                std::lock_guard<std::mutex> lock(mutex);
                ++issued;
            }
            work.notify_one();
        } else {
            compressors[0].encode(b);
            ++issued;
            drain();
        }
    }
    void field(unsigned k, const std::string &s) {
        auto &buf = pending[k];
        size_t pos = 0;
        while (pos < s.size()) {
            const size_t n = std::min(bytes - buf.size(), s.size() - pos);
            buf.append(s.data() + pos, n);
            pos += n;
            if (buf.size() == bytes) submit(k);
        }
        buf.push_back('\n');
        if (buf.size() == bytes) submit(k);
    }

  public:
    explicit DamageGzip(int threads, bool use_deflate)
        : workers(std::min(8, threads - 1)), ring(std::max(1u, workers * 2)),
          compressors(std::max(1u, workers)) {
#ifdef HAVE_LIBDEFLATE
        if (use_deflate)
            for (auto &compressor:compressors) compressor.use_libdeflate();
#else
        (void)use_deflate;
#endif
        try {
            for (unsigned i = 0; i < workers; ++i) pool.emplace_back([this, i] { run(i); });
        } catch (...) {
            join();
            throw;
        }
    }
    ~DamageGzip() { join(); }
    void open(unsigned k, const std::string &path) {
        pending[k].reserve(bytes);
        out[k].exceptions(std::ios::failbit | std::ios::badbit);
        out[k].open(path, std::ios::binary);
    }
    void write(unsigned k, const FastqRecord &r) {
        field(k, r.header);
        field(k, r.seq);
        field(k, r.plus);
        field(k, r.qual);
    }
    void close() {
        for (unsigned k = 0; k < 3; ++k)
            if (out[k].is_open() && (!submitted[k] || !pending[k].empty())) submit(k);
        while (written < issued) drain();
        join();
        for (auto &f : out)
            if (f.is_open()) f.close();
    }
};
} // namespace
#endif
