// Evidence for unmerged capture pairs. No query can become a donor.
#include "derep_detail/pair_links.hpp"
#include "fqdup/fastq_common.hpp"
#include "fqdup/profile_cli.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <numeric>
#include <stdexcept>
#include <unordered_map>
#include <utility>

namespace fqdup::derep_detail {
namespace {
using std::string;
using std::vector;
using Prob = std::array<double, 4>;
constexpr int word = 12, end_span = 2 * word;
constexpr size_t bucket_limit = 256;

struct Read {
    string seq, qual;
};
struct Query {
    uint64_t row;
    string id;
    Read left, right;
};
struct Donor {
    uint32_t group;
    Read read;
};
struct Bucket {
    vector<size_t> ids;
    bool repetitive = false;
};
using Index = std::unordered_map<uint64_t, Bucket>;

string check(const FastqRecord &r, char mate) {
    profile_cli::check_record(r);
    auto id = trim_id(r.header);
    if (id.size() >= 2 && id[id.size() - 2] == '/' && (id.back() == '1' || id.back() == '2')) {
        if (mate && id.back() != mate)
            throw std::invalid_argument("Wrong mate suffix for " + id);
        id.resize(id.size() - 2);
    }
    if (id.empty() || r.seq.empty() || r.seq.size() > 65535 ||
        r.seq.find_first_not_of("ACGTN") != string::npos ||
        std::any_of(r.qual.begin(), r.qual.end(), [](unsigned char q) { return q < 33 || q > 126; }))
        throw std::invalid_argument(
            "--pair-links requires nonempty IDs, uppercase ACGTN, Phred+33 and reads up to 65535 bp");
    return id;
}
int code(char c) { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : 4; }

// One matching word on each end nominates a candidate. Exclude both
// complete end spans from the subsequent flank scores to avoid reuse.
template <class F> void keys(const string &a, const string &b, F visit) {
    if (std::min(a.size(), b.size()) < end_span)
        return;
    for (int x : {0, word})
        for (int y : {0, word}) {
            uint64_t k = (x / word) * 2 + y / word;
            bool ok = true;
            for (int i = 0; i < word; i++) {
                int u = code(a[x + i]), v = code(b[b.size() - word - y + i]);
                if (u > 3 || v > 3) {
                    ok = false;
                    break;
                }
                k = (k << 4) | (u << 2) | v;
            }
            if (ok)
                visit(k);
        }
}

struct Scores {
    double err[94], odds[2][94][94];
    Scores() {
        for (int i = 0; i < 94; i++)
            err[i] = std::min(.75, std::pow(10., -i * .1));
        for (int i = 0; i < 94; i++)
            for (int j = 0; j < 94; j++) {
                const double p = (1 - err[i]) * (1 - err[j]) + err[i] * err[j] / 3;
                odds[1][i][j] = std::log2(4 * p);
                odds[0][i][j] = std::log2(4 * (1 - p) / 3);
            }
    }
    double bits(const Read &a, int x, const Read &b, int y, int n) const {
        double score = 0;
        for (int j = 0; j < n; j++) {
            char u = a.seq[x + j], v = b.seq[y + j];
            if (u != 'N' && v != 'N')
                score += odds[u == v][a.qual[x + j] - 33][b.qual[y + j] - 33];
        }
        return score;
    }
    Prob observation(const Read &r, int p) const {
        if (p < 0 || p >= int(r.seq.size()) || r.seq[p] == 'N')
            return {.25, .25, .25, .25};
        double e = err[r.qual[p] - 33];
        Prob z{e / 3, e / 3, e / 3, e / 3};
        z[code(r.seq[p])] = 1 - e;
        return z;
    }
    // A single unknown substitution has odds (1-d)/(3d) against
    // agreement for dot product d. Average over sites within each region.
    bool private_signal(const Query &q, const vector<Donor> &donors, const vector<size_t> &ids,
                        int len) const {
        double sum[3] = {};
        int n[3] = {};
        for (int p = 0; p < len; p++) {
            int k = p + int(q.right.seq.size()) - len;
            int region = k < 0 ? 0 : p < int(q.left.seq.size()) ? 1 : 2;
            auto a = observation(q.left, p), b = observation(q.right, k);
            double norm = 0;
            for (int j = 0; j < 4; j++)
                norm += (a[j] *= b[j]);
            for (double &x : a)
                x /= norm;
            double d = 0;
            for (auto i : ids) {
                auto w = observation(donors[i].read, p);
                d += std::inner_product(a.begin(), a.end(), w.begin(), 0.);
            }
            d /= ids.size();
            sum[region] += std::max(0., 1 - d) / (3 * d);
            ++n[region];
        }
        for (int j = 0; j < 3; j++)
            if (n[j] && sum[j] / n[j] >= 1)
                return true;
        return false;
    }
    void report(std::ostream &out, const Query &q, const vector<Donor> &donors, const Index &index,
                double bound) const {
        out << q.row << '\t' << q.id << "\tkeep\t";
        auto reject = [&](const char *reason) { out << ".\t.\t" << reason << '\n'; };
        vector<size_t> ids;
        keys(q.left.seq, q.right.seq, [&](uint64_t k) {
            auto it = index.find(k);
            if (it == index.end())
                return;
            const auto &hits = it->second.ids;
            ids.insert(ids.end(), hits.begin(), hits.end());
        });
        if (ids.empty())
            return reject("unseeded");
        std::sort(ids.begin(), ids.end());
        ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
        const int n = q.left.seq.size(), r = q.right.seq.size();
        vector<size_t> hits;
        int len = 0;
        for (auto i : ids) {
            const auto &d = donors[i].read;
            int l = d.seq.size(), u = std::min(r, l);
            if (l >= n + r || bits(q.left, end_span, d, end_span, std::min(n, l) - end_span) < bound ||
                bits(q.right, r - u, d, l - u, u - end_span) < bound)
                continue;
            if (len && len != l)
                return reject("length");
            len = l;
            hits.push_back(i);
        }
        if (!len)
            return reject("flank");
        int off = std::max(0, len - r);
        double best = bits(q.left, off, q.right, off + r - len, std::min(n, len) - off);
        if (best <= 0)
            return reject("overlap");
        for (int l = 1; l < n + r; l++) {
            if (l == len)
                continue;
            off = std::max(0, l - r);
            if (bits(q.left, off, q.right, off + r - l, std::min(n, l) - off) >= best)
                return reject("overlap");
        }
        auto group = donors[hits.front()].group;
        for (auto i : hits)
            if (donors[i].group != group)
                return reject("ambiguous");
        out << group << '\t' << (private_signal(q, donors, hits, len) ? "private_base_signal" : "compatible")
            << "\tpass\n";
    }
};
} // namespace

void report_pair_links(const string &merged, const string &mate1, const string &mate2,
                       const vector<uint32_t> &groups, LengthRange lengths,
                       const string &output) {
    // Keep one bit per raw pair and up to four exact seed keys per missing
    // pair. Defer loading the bases and qualities for scoring until replay.
    vector<bool> missing;
    size_t query_count = 0;
    vector<uint64_t> requested;
    {
        auto m = make_fastq_reader(merged), x = make_fastq_reader(mate1), y = make_fastq_reader(mate2);
        FastqRecord a, b, d;
        string next = m->read(d) ? check(d, 0) : "", last;
        while (x->read(a)) {
            string id = check(a, '1');
            if (!y->read(b) || check(b, '2') != id || id <= last)
                throw std::invalid_argument("--pair-links needs matching, strictly ID-sorted raw pairs at " +
                                            id);
            last = id;
            missing.push_back(id != next);
            if (id == next) {
                next = m->read(d) ? check(d, 0) : "";
                continue;
            }
            if (!next.empty() && next < id)
                throw std::invalid_argument("Missing or out-of-order merged ID: " + next);
            ++query_count;
            // Only the last end_span bases of reverse-complemented R2 enter keys().
            keys(a.seq, revcomp(b.seq.substr(0, end_span)), [&](uint64_t k) { requested.push_back(k); });
        }
        if (y->read(b) || !next.empty())
            throw std::invalid_argument("--pair-links found unmatched input records");
    }
    // Allocate buckets only for the intersection. Count and order donor
    // occurrences exactly as in the merged stream, including repeated seeds.
    std::sort(requested.begin(), requested.end());
    requested.erase(std::unique(requested.begin(), requested.end()), requested.end());
    Index index;
    vector<Donor> donors;
    auto m = make_fastq_reader(merged);
    FastqRecord d;
    size_t i = 0, merged_count = 0;
    while (m->read(d)) {
        check(d, 0);
        ++merged_count;
        // The ID join consumes every merged row. Only retained rows have FQCL groups.
        if (!lengths.contains(d.seq.size()))
            continue;
        auto group = groups.at(i++);
        if (d.seq.size() < 2 * end_span)
            continue;
        bool used = false;
        keys(d.seq, d.seq, [&](uint64_t k) {
            if (!std::binary_search(requested.begin(), requested.end(), k))
                return;
            auto &bucket = index[k];
            if (bucket.repetitive)
                return;
            if (bucket.ids.size() == bucket_limit) {
                bucket.repetitive = true;
                bucket.ids.clear();
                return;
            }
            bucket.ids.push_back(donors.size());
            used = true;
        });
        if (used)
            donors.push_back({group, {d.seq, d.qual}});
    }
    if (i != groups.size())
        throw std::runtime_error("Merged input changed during pair-link generation");
    vector<uint64_t>().swap(requested);
    std::ofstream out;
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.open(output);
    out << "raw_pair\tid\taction\tcandidate_group\tsegment_test\treason\n";
    const Scores scores;
    const double bound = std::log2(std::max(1., double(merged_count) * query_count));
    if (query_count) {
        auto x = make_fastq_reader(mate1), y = make_fastq_reader(mate2);
        FastqRecord a, b;
        Query q;
        for (size_t row = 0; row < missing.size(); ++row) {
            if (!x->read(a) || !y->read(b))
                throw std::runtime_error("Mate input shortened during pair-link replay");
            if (!missing[row])
                continue;
            q.row = row + 1;
            q.id = check(a, '1');
            if (check(b, '2') != q.id)
                throw std::runtime_error("Mate IDs changed during pair-link replay");
            q.left.seq.swap(a.seq);
            q.left.qual.swap(a.qual);
            q.right.seq = revcomp(b.seq);
            q.right.qual.assign(b.qual.rbegin(), b.qual.rend());
            scores.report(out, q, donors, index, bound);
        }
        if (x->read(a) || y->read(b))
            throw std::runtime_error("Mate input grew during pair-link replay");
    }
    out.close();
}
} // namespace fqdup::derep_detail
