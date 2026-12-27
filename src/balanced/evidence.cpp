// Runs only for --derep-evidence. Consume the same lossless mate backing
// as guard, before the launcher's atomic publication. No second gzip pass.
#include "backing.hpp"
#include "../derep_detail/mate_evidence.hpp"
#include <iostream>
#include <deque>
#include <filesystem>
#include <future>
#include <memory>
#include <sched.h>

namespace {
namespace evidence = fqdup::derep_detail::mate_evidence;
using View = std::string_view;
struct Row {
    View header, seq, qual;
};

// Keep views into a bounded input buffer until the next call to next().
// Packed and literal rows can occur in the same gzip spool.
class Input {
    std::ifstream in_;
    std::vector<char> buffer_ = std::vector<char>(256u << 10);
    uint64_t end_;
    View rest_;
    backing::Record decoded_;

    static View line(View &data) {
        const auto i = data.find('\n');
        if (i == View::npos) throw std::runtime_error("Incomplete FASTQ in merge evidence");
        auto text = data.substr(0, i);
        data.remove_prefix(i + 1);
        return text;
    }
  public:
    explicit Input(const char *path, uint64_t offset = 0)
        : in_(path, std::ios::binary), end_(offset) {
        if (offset) in_.seekg(offset);
        if (!in_) throw std::runtime_error("Cannot open input for merge evidence");
    }
    uint64_t position() const { return end_ - rest_.size(); }
    bool next(Row &row) {
        // The native engine permits 255 bases. Leave room for annotations.
        if (rest_.size() < 4096 && !in_.eof()) {
            const size_t n = rest_.size();
            if (n) std::memmove(buffer_.data(), rest_.data(), n);
            in_.read(buffer_.data() + n, buffer_.size() - n);
            if (in_.bad() || (!in_ && !in_.eof())) throw std::runtime_error("Merge evidence read error");
            end_ += in_.gcount();
            rest_ = View(buffer_.data(), n + in_.gcount());
        }
        if (rest_.empty()) return false;
        const bool packed = backing::coded(rest_);
        View data = decoded_.materialize(rest_);
        row.header = line(data);
        row.seq = line(data);
        const auto plus = line(data);
        row.qual = line(data);
        if (row.header.empty() || row.header.front() != '@' || plus.empty() || plus.front() != '+' ||
            row.seq.empty() || row.seq.size() != row.qual.size())
            throw std::runtime_error("Invalid FASTQ in merge evidence");
        if (packed) rest_.remove_prefix(backing::bytes(rest_));
        else rest_ = data;
        return true;
    }
};

// Native anchor marks point to the two raw headers and the first merged
// base *before* late insertions. Translate them with the same inclusive
// prefix sum as Layout::translated in fused.hpp.
struct Cut { uint64_t left, right, merged; };
struct Paths { const char *left, *right, *merged; };
struct Mark { uint64_t row, offset, left, right, primary; };
struct Insertion { uint64_t before, begin, size; };

template<class T>
bool read_entry(std::ifstream &in, T &entry) {
    if (in.read(reinterpret_cast<char *>(&entry), sizeof entry)) return true;
    if (in.bad() || !in.eof() || in.gcount()) throw std::runtime_error("Invalid evidence index");
    return false;
}

std::vector<Cut> partition(Paths files, const char *ranges, const char *journal) {
    namespace fs = std::filesystem;
    const Cut end{fs::file_size(files.left), fs::file_size(files.right), fs::file_size(files.merged)};
    std::ifstream marks(ranges, std::ios::binary), changes(journal, std::ios::binary),
                  merged(files.merged, std::ios::binary);
    Mark m{};
    if (!read_entry(marks, m) || m.row || m.offset != 8)
        throw std::runtime_error("Missing initial evidence mark");
    std::vector<Cut> cuts{{0, 0, 0}};
    Insertion change{};
    bool more = read_entry(changes, change);
    uint64_t shift = 0;
    while (read_entry(marks, m)) {
        // The last mark only closes the index. Avoid a tiny final task.
        if (marks.peek() == EOF) break;
        while (more && change.before <= m.primary) {
            if (change.begin != shift || change.size > end.merged - shift)
                throw std::runtime_error("Invalid evidence insertion");
            shift += change.size;
            more = read_entry(changes, change);
        }
        if (!m.primary || m.primary >= end.merged - shift)
            throw std::runtime_error("Invalid evidence offset");
        const auto seq = m.primary + shift;
        char buf[4096];
        const auto n = std::min<uint64_t>(seq, sizeof buf);
        if (!merged.seekg(seq - n).read(buf, n) || buf[n-1] != '\n')
            throw std::runtime_error("Missing indexed merge header");
        const auto newline = View(buf, n - 1).rfind('\n');
        const auto pos = newline == View::npos ? 0 : newline + 1;
        const auto start = seq - n + pos;
        const Cut prev = cuts.back();
        if (buf[pos] != '@' || start <= prev.merged || m.left <= prev.left || m.right <= prev.right ||
            m.left >= end.left || m.right >= end.right)
            throw std::runtime_error("Invalid evidence range");
        cuts.push_back({m.left, m.right, start});
    }
    cuts.push_back(end);
    return cuts;
}

View original(View header) {
    auto i = header.rfind(" FQT=v1;ch=merged;");
    if (i == View::npos) throw std::runtime_error("Missing merge annotation");
    return header.substr(0, i);
}

template<class Emit>
void join(Paths files, Cut begin, Cut end, Emit emit) {
    Input one(files.left, begin.left), two(files.right, begin.right), final(files.merged, begin.merged);
    Row a, b, m;
    std::string previous, scores;
    View target;
    auto advance = [&] {
        // Look one row past the boundary. An earlier occurrence of the
        // next anchor in this last gap makes the assignment ambiguous.
        const auto pos = final.position();
        if (pos > end.merged || !final.next(m)) {
            if (pos != end.merged) throw std::runtime_error("Missing merged records");
            target = {};
        } else {
            target = original(m.header);
        }
        return pos < end.merged;
    };
    bool pending = advance();
    while (one.position() < end.left) {
        const bool anchor = begin.left && one.position() == begin.left;
        if (!one.next(a) || !two.next(b)) throw std::runtime_error("Missing mate");
        if (!pending || a.header != target) {
            if (anchor) throw std::runtime_error("Evidence range/header mismatch");
            if (a.header == previous || a.header == target)
                throw std::runtime_error("Ambiguous repeated R1 header for merge evidence");
            continue;
        }
        scores.resize(m.seq.size());
        evidence::encode(m.seq, a.seq, a.qual, b.seq, b.qual, scores.data(), false);
        emit(m, scores);
        previous.assign(target);
        pending = advance();
    }
    if (pending || one.position() != end.left || two.position() != end.right)
        throw std::runtime_error("Unmatched records in merge evidence");
}

// Keep the four fields of each checksum update together until its turn.
// The two lengths replace the FASTQ separators, so metadata fits in the
// input extent. Scores take at most half that extent (one per base).
class Block {
    std::unique_ptr<char[]> data_;
    size_t extent_, used_ = 0, bases_ = 0;
  public:
    explicit Block(size_t extent) : data_(new char[extent + extent / 2]), extent_(extent) {}
    void append(const Row &m, View scores) {
        const uint16_t h = m.header.size(), n = m.seq.size();
        if (h != m.header.size() || n != scores.size() || n != m.seq.size() ||
            4u + h + 2u*n > extent_ - used_ || n > extent_/2 - bases_)
            throw std::runtime_error("Evidence range overflow");
        auto put = [&](const void *bytes, size_t count) {
            std::memcpy(data_.get() + used_, bytes, count);
            used_ += count;
        };
        put(&h, 2);
        put(&n, 2);
        put(m.header.data(), h);
        put(m.seq.data(), n);
        put(m.qual.data(), n);
        std::memcpy(data_.get() + extent_ + bases_, scores.data(), n);
        bases_ += n;
    }
    void publish(uint64_t &state) const {
        const char *row = data_.get(), *scores = row + extent_;
        size_t pos = 0;
        while (row != data_.get() + used_) {
            uint16_t h, n;
            std::memcpy(&h, row, 2);
            std::memcpy(&n, row + 2, 2);
            row += 4;
            state = evidence::record(state, {row, h}, {row+h, n}, {row+h+n, n}, {scores+pos, n});
            row += h + 2*n;
            pos += n;
        }
        std::cout.write(scores, bases_);
    }
};

void write_evidence(Paths files, const char *ranges, const char *journal) {
    const auto cuts = partition(files, ranges, journal);
    cpu_set_t allowed;
    const int cpus = sched_getaffinity(0, sizeof allowed, &allowed) ? 1 : CPU_COUNT(&allowed);
    const int workers = std::min(10, cpus - 1);
    uint64_t state = 0;
    std::cout.write(evidence::magic.data(), evidence::magic.size());
    auto serial = [&](const Row &m, View scores) {
        state = evidence::record(state, m.header, m.seq, m.qual, scores);
        std::cout.write(scores.data(), scores.size());
    };
    // At most 96 MiB of merged spans and 48 MiB of support in flight.
    // Avoid thread startup for small inputs. Sparse stripes that exceed
    // the whole budget stream directly after draining earlier stripes.
    constexpr uint64_t budget = 96u << 20;
    std::deque<std::future<Block>> queue;
    size_t next = 1;
    for (size_t i = 1; i < cuts.size(); ++i) {
        while (cuts.size() > 2 && next < cuts.size() && int(queue.size()) < workers &&
               cuts[next].merged - cuts[i-1].merged <= budget) {
            const auto a = cuts[next-1], b = cuts[next];
            queue.emplace_back(std::async(std::launch::async, [=] {
                Block block(b.merged - a.merged);
                join(files, a, b, [&](const Row &m, View s) { block.append(m, s); });
                return block;
            }));
            ++next;
        }
        if (queue.empty()) {
            join(files, cuts[i-1], cuts[i], serial);
            ++next;
        } else {
            queue.front().get().publish(state);
            queue.pop_front();
        }
    }
    const auto sum = evidence::footer(state);
    std::cout.write(sum.data(), sum.size());
    std::cout.flush();
}
} // namespace

int main(int argc, char **argv) {
    if (argc != 6) return 2;
    try {
        std::ios::sync_with_stdio(false);
        std::cout.exceptions(std::ios::badbit | std::ios::failbit);
        write_evidence({argv[1], argv[2], argv[3]}, argv[4], argv[5]);
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "fqdup merge --derep-evidence: " << e.what() << '\n';
        return 1;
    }
}
