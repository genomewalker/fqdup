// Optional CT event re-estimate for a read with no usable comparison.
// Fitted from a fixed subsample of the current ordered FASTQ only.
// Preserve the original CT scores for cross-policy cache replay.
struct CTContext {
    ct::InferenceCheck check;
    static constexpr unsigned ticks = 65536;
    static constexpr double floor_score = .65;
    struct Estimate {
        float event = 0, regime = 0;
    };
    size_t trained = 0, rescored = 0;
    uint64_t budget = 0, spent = 0;
    double threshold = floor_score;
    std::vector<Estimate> posterior;
    bool active() const { return !posterior.empty(); }
    static constexpr int k = 7, states = 2187;
    struct Counts {
        double n = 0, c = 0, want = 0;
        Counts &operator+=(const Counts &b) {
            n += b.n;
            c += b.c;
            want += b.want;
            return *this;
        }
    };
    std::array<std::vector<double>, 3> table;
    double mean = .5, shrink = 30.;
    static double clip(double x) { return std::clamp(x, .06, .94); }
    static double odds(double p) { return p / (1 - p); }
    // C and T are indistinguishable as neighbours of a test site.
    // Inward A and G retain composition information under CT change.
    static unsigned digit(unsigned b) { return b == 0 ? 1u : (b == 2 ? 2u : 0u); }
    static unsigned key(View v, int j, int side) {
        unsigned acc = digit(v[j + 1]);
        if (side)
            acc = 3 * acc + digit(v[j - 1]);
        acc = 3 * acc + digit(v[j + 2]);
        if (side == 2)
            acc = 3 * acc + digit(v[j - 2]);
        for (int p = 3; p <= k - side; ++p)
            acc = 3 * acc + digit(v[j + p]);
        return acc;
    }
    static int gc(View v) {
        int n = 0;
        for (int j = 8; j < v.len - 8; ++j)
            n += v[j] == 1 || v[j] == 2;
        return n;
    }
    double weight(int g, int n) const { return clip((g + shrink * mean) / (n + shrink)); }
    static void smooth(std::vector<Counts> bottom, std::vector<double> &target) {
        std::array<std::vector<Counts>, k + 1> tree;
        tree[k] = std::move(bottom);
        for (int a = k; a >= 1; --a) {
            tree[a - 1].resize(tree[a].size() / 3);
            for (size_t j = 0; j < tree[a].size(); ++j)
                tree[a - 1][j / 3] += tree[a][j];
        }
        // Shrink an observed C:T ratio to the expectation from GC and
        // the shorter context. Corrections are on the odds scale.
        std::vector<double> prev(1, 1.);
        for (int a = 1; a <= k; ++a) {
            std::vector<double> next(tree[a].size());
            for (size_t i = 0; i < tree[a].size(); ++i) {
                auto &b = tree[a][i];
                double parent = prev[i / 3];
                if (b.n < 3) {
                    next[i] = parent;
                    continue;
                }
                double prior = odds(clip(b.want / b.n));
                double adjust = parent * prior;
                double trial = 40. + 20 * a;
                double emp = (b.c + trial * adjust / (1 + adjust)) / (b.n + trial);
                next[i] = std::clamp(odds(clip(emp)) / prior, .20, 5.);
            }
            prev.swap(next);
        }
        target.swap(prev);
    }
    bool train(const Store &db) {
        size_t used = 0;
        double sum = 0, squares = 0;
        const size_t n = db.rows.size(), stride = std::max<size_t>(1, (n + 59999) / 60000);
        for (size_t i = 0; i < n; i += stride) {
            View r = db.get(U(i * 2));
            if (!r.len)
                continue;
            double m = r.len - 16, g = gc(r);
            sum += g / m;
            squares += g * (g - 1) / (m * (m - 1));
            ++used;
        }
        trained = used;
        if (used < 500)
            return false;
        mean = clip(sum / used);
        shrink = std::clamp(mean * (1 - mean) / std::max(.0001, squares / used - mean * mean) - 1., 6., 400.);
        std::array<std::vector<Counts>, 3> count;
        for (auto &c : count)
            c.resize(states);
        for (size_t i = 0; i < n; i += stride) {
            View v = db.get(U(i * 2)), w = db.get(U(i * 2 + 1));
            if (!v.len)
                continue;
            int g = gc(v);
            for (int j = 10; j < v.len - 10; ++j) {
                bool rev = v[j] == 0 || v[j] == 2;
                View u = rev ? w : v;
                const int p = rev ? u.len - j - 1 : j;
                const bool y = u[p] == 1;
                // Withhold the central observation from the composition estimate.
                double prior = weight(g - y, u.len - 17);
                for (int s = 0; s < 3; ++s) {
                    auto &c = count[s][key(u, p, s)];
                    ++c.n;
                    c.c += y;
                    c.want += prior;
                }
            }
        }
        for (int s = 0; s < 3; ++s)
            smooth(std::move(count[s]), table[s]);
        return true;
    }
    static_assert(ct::width == 12, "context assumes a tested end of 12 bases");
    Estimate estimate(const Store &db, const CTQualities &qualities, U i, const ct::Fit &fit) const {
        const auto raw = db.get(2 * i);
        const int interior = gc(raw);
        // Additional A and G observations supply composition information
        // without using the observed C or T at a candidate position.
        int extra = 0, pur = 0;
        for (U e = 0; e < 2; ++e) {
            U a = 2 * i + e;
            View v = db.get(a);
            for (int j = 0; j < 8; ++j) {
                if (qualities.get(db, a, v, j) < 20)
                    continue;
                const int b = v[j];
                pur += b == 0 || b == 2;
                extra += b == 2;
            }
        }
        const double ratio = odds(weight(interior + extra, raw.len - 16 + pur));
        double no = 1., all = 1.;
        for (U e = 0; e < 2; ++e) {
            U a = 2 * i + e;
            View v = db.get(a);
            for (int j = 0; j < int(ct::width); ++j) {
                if (qualities.get(db, a, v, j) < 20)
                    continue;
                double h = std::min(.95, fit.rate[j]);
                const int b = v[j];
                if (b == 1) {
                    no *= 1. - h;
                    all *= 1. - h;
                }
                if (b == 3) {
                    int side = std::min(j, 2);
                    double f = table[side][key(v, j, side)];
                    all *= 1. + ratio * f * h;
                }
            }
        }
        double den = all + (1. - fit.fraction) / fit.fraction;
        return {float(std::clamp((all - no) / den, 0., 1.)), float(all / den)};
    }
    // Price both sets with the same new working score. Add one unit to
    // the estimated loss to temper overconfidence. Include only whole
    // score bins. There is no guarantee on the realized false count.
    void prepare(const Store &db, const CTQualities &q, const ct::Evaluation &ev, int threads) {
        if (!ev.usable()) return;
        const size_t stride=std::max<size_t>(1,(db.rows.size()+59999)/60000);
        for (size_t i=0; i<db.rows.size(); i+=stride) {
            for (unsigned e=0;e<2;++e) {
                U a=2*U(i)+e;
                View v=db.get(a);
                if (v.len<30) continue;
                for (int j=0;j<6;++j)
                    if (q.get(db,a,v,j)>=20) ++check.near[e].b[v[j]];
                for (int j=13;j<v.len-13;++j)
                    if (q.get(db,a,v,j)>=20) ++check.inside[e].b[v[j]];
            }
        }
        check.finish(ev.summary);
        if (!train(db))
            return;
        const size_t n = db.rows.size();
        if (ev.scores.size() != n)
            throw std::runtime_error("CT score count mismatch");
        posterior.resize(n);
        parallel(n, threads, [&](size_t i) {
            if (!ev.scores[i].partner_sites && db.get(2 * U(i)).len)
                posterior[i] = estimate(db, q, U(i), ev.model);
        });
        std::vector<unsigned> cnt(ticks + 1);
        for (size_t i = 0; i < n; ++i) {
            const auto &base = ev.scores[i];
            if (base.partner_sites || !db.get(2 * U(i)).len)
                continue;
            ++rescored;
            const double score = posterior[i].event;
            if (!(score >= 0 && score <= 1))
                throw std::runtime_error("invalid CT context score");
            const auto bin = unsigned(score * ticks);
            if (base.any >= floor_score)
                budget += 2 * ticks - bin;
            if (score >= floor_score)
                ++cnt[bin];
        }
        for (unsigned j = ticks; j >= unsigned(floor_score * ticks); --j) {
            const auto charge = uint64_t(cnt[j]) * (2 * ticks - j);
            if (spent + charge > budget) {
                threshold = (j + 1.) / ticks;
                break;
            }
            spent += charge;
        }
    }
};
