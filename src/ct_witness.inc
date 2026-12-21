// Optional CT comparison. Phred 20..33 are retained exactly and
// higher values capped at 34. Lower values are masked on both molecules.
// Use the same packed offsets as Store, with two bases per quality byte.
namespace ct = taph::ct;
struct CTQualities {
    std::vector<std::unique_ptr<uint8_t[]>> blocks;
    void append(const Store &db, const std::string &q) {
        const auto v = db.get(2 * U(db.rows.size() - 1));
        if (!v.len) return;
        const auto pos = db.position() - (size_t(v.len) + 3) / 4;
        if (pos / BLOCK == blocks.size()) blocks.emplace_back(new uint8_t[2 * BLOCK]);
        auto *dst = blocks.at(pos / BLOCK).get() + 2 * (pos % BLOCK);
        for (int j = 0; j < v.len; ++j) {
            const auto code = static_cast<unsigned char>(q[j]);
            if (code < 33 || code > 126) throw std::runtime_error("invalid CT Phred+33 quality");
            const auto bin = std::clamp(int(code) - 33 - 19, 0, 15);
            if (j % 2) dst[j / 2] |= uint8_t(bin << 4);
            else dst[j / 2] = uint8_t(bin);
        }
    }
    uint8_t get(const Store &db, U q, View v, int j) const {
        const U i = q / 2;
        const auto pos = db.bases[i >> Store::shift] + (db.rows[i] >> Store::len_bits);
        const int at = v.reverse ? v.len - 1 - j : j;
        const auto b = blocks[pos / BLOCK][2 * (pos % BLOCK) + at / 2];
        return uint8_t(19 + ((b >> (4 * (at & 1))) & 15));
    }
    ct::Read read(const Store &db, const CTMatch &match, U i, bool need_gc = true) const {
        ct::Read r;
        auto raw = db.get(2 * i);
        r.length = raw.len;
        if (!r.length) return r;
        if (need_gc) {
            // C and G are the two codes with unequal bits in a pair.
            const int end = raw.len - 8;
            int j = 8;
            for (; j+16<=end; j+=16) {
                U x;
                std::memcpy(&x,raw.data+j/4,sizeof(x));
                r.gc += std::bitset<32>((x^(x>>1))&0x55555555u).count();
            }
            for (; j<end; ++j) r.gc += raw[j]==1 || raw[j]==2;
        }
        for (U e = 0; e < 2; ++e) {
            const U a = 2 * i + e;
            auto v = db.get(a);
            auto z = match.get(a);
            auto w = db.get(z.witness);
            auto &end = r.side[e];
            end.span = z.span;
            for (int j = 0; j < CTMatch::width; ++j) {
                auto &col = end.column[j];
                col.base = v[j];
                col.quality = get(db, a, v, j);
                if (j < z.hold) {
                    col.partner = w[z.start + j];
                    col.partner_q = get(db, z.witness, w, z.start + j);
                }
            }
        }
        return r;
    }
};
static_assert(CTMatch::width == ct::width, "CT evidence width mismatch");

void evaluate_ct(const Store &db, const CTQualities &qualities, const CTMatch &match, int threads,
                 ct::Evaluation &out) {
    size_t n = db.rows.size();
    out.summary = ct::Summary(match.nominal);
    for (U i = 0; i < n; ++i) out.summary.add(qualities.read(db, match, i, false));
    out.finish();
    if (out.usable()) {
        out.scores.resize(n);
        parallel(n, threads, [&](size_t i) {
            out.scores[i] = ct::predict(out.model, match.nominal, qualities.read(db, match, U(i)));
        });
    }
}
