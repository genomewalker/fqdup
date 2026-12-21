// Require full support independently of the position being tested.
// The comparison at j may disqualify an outer position, never j itself.
static ct::Read inward(ct::Read x, unsigned minimum) {
    for (auto &end : x.side) {
        if (!end.span) continue;
        int hold = ct::width;
        while (hold && end.column[hold - 1].partner == 4) --hold;

        // A 12-base hold can also mean offset 16. Do not extend
        // through a gap. On shorter holds the flank abuts the anchor.
        if (hold < int(ct::width)) {
            while (end.span < minimum && hold) {
                auto &c = end.column[hold - 1];
                if (!c.paired() || c.partner != c.base) break;
                ++end.span;
                --hold;
                c.partner = 4; // consumed by the anchor, no longer a comparison
            }
        }
        bool valid = end.span >= minimum;
        while (hold) {
            auto &c = end.column[--hold];
            // Bit zero distinguishes A/G from C/T. A transition in
            // this flank can neither improve nor spoil R/Y agreement.
            const bool pass = c.paired() && ((c.partner ^ c.base) & 1) == 0;
            if (!valid) c.partner = 4;
            valid &= pass;
        }
    }
    return x;
}

// Preserve the base fit for cross-policy cache reuse. Only an unsupported
// context fit with excess control mismatches can trigger the second fit.
struct CTInward {
    ct::Evaluation alternate;
    bool attempted = false, accepted = false;
    static bool needed(const ct::Evaluation &v) {
        return !v.usable() && v.model.noise >= .04 && v.summary.eligible >= 500;
    }
    void refine(const Store &db, const CTQualities &q, const CTMatch &match,
                int threads, ct::Evaluation &v) {
        if (!needed(v)) return;
        attempted = true;
        ct::Evaluation trial;
        const size_t n = db.rows.size();
        trial.summary = ct::Summary(match.nominal);
        for (U i = 0; i < n; ++i)
            trial.summary.add(inward(q.read(db, match, i, false), match.nominal));
        trial.finish();
        if (trial.usable()) {
            trial.scores.resize(n);
            parallel(n, threads, [&](size_t i) {
                auto x = inward(q.read(db, match, U(i)), match.nominal);
                trial.scores[i] = ct::predict(trial.model, match.nominal, x);
            });
            accepted = true;
            alternate = std::move(v);
            v = std::move(trial);
        } else {
            alternate = std::move(trial);
        }
    }
    void report(std::ostream &o, const ct::Evaluation &v) const {
        const auto &prior = accepted ? alternate : v;
        o << ",\"inward\":{\"attempted\":" << attempted << ",\"accepted\":" << accepted
          << ",\"prior_background\":" << prior.model.noise
          << ",\"prior_opportunities\":" << prior.model.opportunities;
        if (attempted) {
            const auto &m = (accepted ? v : alternate).model;
            o << ",\"candidate_background\":" << m.noise
              << ",\"candidate_opportunities\":" << m.opportunities
              << ",\"candidate_hits\":" << m.hits
              << ",\"candidate_contrast\":" << m.z
              << ",\"candidate_decay_contrast\":" << m.slope
              << ",\"candidate_unpaired_gradient\":" << m.gradient;
        }
        o << "}";
    }
};
