#pragma once

// Damage-model serialization shared by `profile` (writer) and `split` (reader),
// so split can REUSE the model profile fits instead of re-deriving its own —
// keeping merge/profile/split in sync. Two artifacts:
//
//   JSON  (--damage-json / --damage-json-out): human-readable scalar model
//         (d_max, lambda, bg, pi + verdict, provenance). Small.
//   BIN   (--model-bin / --model-bin-out): the full DamageSplitModel (per-bin
//         LOD float tables + fallback) → split is ZERO-estimation on load.
//
// The digest covers every ordered read sequence and length. Older prefix-only
// models for inputs over 200,000 reads must be regenerated.
#include <cstdint>
#include <cmath>
#include <map>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>

#include "fqdup/damage_profile.hpp"
#include "fqdup/fastq_common.hpp"

namespace fqdup_model_io {

// Non-cryptographic identity check over sequences, independent of compression.
inline std::string compute_input_digest(const std::string& path) {
    uint64_t h = 1469598103934665603ULL;          // FNV offset basis
    auto reader = make_fastq_reader(path);
    FastqRecord rec;
    int64_t n = 0;
    while (reader->read(rec)) {
        for (char c : rec.seq) { h ^= static_cast<uint8_t>(c); h *= 1099511628211ULL; }
        h ^= static_cast<uint64_t>(rec.seq.size()); h *= 1099511628211ULL;
        ++n;
    }
    h ^= static_cast<uint64_t>(n); h *= 1099511628211ULL;   // fold in count (catches truncation)
    char buf[20]; std::snprintf(buf, sizeof(buf), "%016llx", (unsigned long long)h);
    return std::string(buf);
}

// ───────────────────────── JSON scalar model (v1) ─────────────────────────

inline bool write_damage_model_json(const DamageProfile& p, const std::string& path,
                                    int64_t n_reads, const std::string& digest) {
    std::ofstream o(path);
    if (!o) return false;
    o << std::setprecision(std::numeric_limits<double>::max_digits10);
    o << "{\n"
      << "  \"schema\": \"fqdup_damage_model_v1\",\n"
      << "  \"n_reads\": " << n_reads << ",\n"
      << "  \"input_digest\": \"" << digest << "\",\n"
      << "  \"mode_3prime\": "   << static_cast<int>(p.mode_3prime) << ",\n"
      << "  \"d_max_5prime\": "  << p.d_max_5prime  << ",\n"
      << "  \"d_max_3prime\": "  << p.d_max_3prime  << ",\n"
      << "  \"lambda_5prime\": " << p.lambda_5prime << ",\n"
      << "  \"lambda_3prime\": " << p.lambda_3prime << ",\n"
      << "  \"bg_5_tc\": "       << p.bg_5_tc       << ",\n"
      << "  \"bg_3_channel\": "  << p.bg_3_channel  << ",\n"
      << "  \"mask_threshold\": "<< p.mask_threshold<< ",\n"
      << "  \"ss_mode\": "        << (p.ss_mode ? 1 : 0) << ",\n"
      << "  \"d_cpg_5prime\": "   << (std::isfinite(p.d_cpg_5prime) ? p.d_cpg_5prime : -1.0)    << ",\n"
      << "  \"d_noncpg_5prime\": "<< (std::isfinite(p.d_noncpg_5prime) ? p.d_noncpg_5prime : -1.0) << ",\n"
      << "  \"mixture_converged\": " << (p.mixture_converged ? 1 : 0) << ",\n"
      << "  \"mixture_d_damaged\": "  << p.mixture_d_damaged  << ",\n"
      << "  \"mixture_pi_damaged\": " << p.mixture_pi_damaged << ",\n"
      << "  \"pi_detected\": " << (p.pi_detected ? 1 : 0) << ",\n"
      << "  \"pi_point\": " << p.pi_point << ",\n"
      << "  \"pi_lo\": "    << p.pi_lo    << ",\n"
      << "  \"pi_hi\": "    << p.pi_hi    << ",\n"
      << "  \"pi_state\": " << static_cast<int>(p.pi_state) << "\n"
      << "}\n";
    o.close();
    return static_cast<bool>(o);
}

inline bool valid_digest(const std::string& digest) {
    return digest.size() == 16 && digest.find_first_not_of("0123456789abcdef") == std::string::npos;
}

inline bool valid_profile(const DamageProfile& p) {
    auto probability = [](double x) { return x >= 0 && x <= 1; };
    auto optional = [&](double x) { return x == -1 || probability(x); };
    if (!probability(p.d_max_5prime) || !probability(p.d_max_3prime) ||
        !probability(p.bg_5_tc) || !probability(p.bg_3_channel) ||
        !probability(p.mask_threshold) || !optional(p.d_cpg_5prime) ||
        !optional(p.d_noncpg_5prime) || !optional(p.mixture_d_damaged) ||
        !optional(p.mixture_pi_damaged) || !optional(p.pi_point) ||
        !optional(p.pi_lo) || !optional(p.pi_hi) ||
        !std::isfinite(p.lambda_5prime) || !std::isfinite(p.lambda_3prime) ||
        p.lambda_5prime < 0 || p.lambda_3prime < 0) return false;
    return p.pi_lo < 0 || p.pi_hi < 0 || p.pi_lo <= p.pi_hi;
}

// v1 is a flat, fixed set of scalar fields. Accept arbitrary field order
// and whitespace, but never synthesize missing parameters from defaults.
inline bool load_damage_model_json(const std::string& path, DamageProfile& p,
                                   int64_t& n_reads, std::string& digest) {
    std::ifstream f(path, std::ios::binary);
    if (!f) return false;
    std::string data(65537, '\0');
    f.read(data.data(), data.size());
    if (!f.eof() || f.bad() || f.gcount() > 65536) return false;
    data.resize(f.gcount());
    std::istringstream in(data);
    auto take = [&](char ch) { in >> std::ws; return in.get() == ch; };
    auto literal = [&](std::string& value) {
        return take('"') && std::getline(in, value, '"') && !in.eof() &&
               value.find_first_not_of("abcdefghijklmnopqrstuvwxyz_0123456789") == std::string::npos;
    };
    if (!take('{')) return false;
    std::map<std::string, double> values;
    std::string schema;
    digest.clear();
    n_reads = -1;
    auto digit = [&]() { return in.peek() >= '0' && in.peek() <= '9'; };
    auto digits = [&]() {
        if (!digit()) return false;
        while (digit()) in.get();
        return true;
    };
    for (;;) {
        std::string key;
        if (!literal(key) || !take(':')) return false;
        if (key == "schema") {
            if (!schema.empty() || !literal(schema) || schema != "fqdup_damage_model_v1") return false;
        } else if (key == "input_digest") {
            if (!digest.empty() || !literal(digest) || !valid_digest(digest)) return false;
        } else {
            in >> std::ws;
            const auto start = in.tellg();
            if (in.peek() == '-') in.get();
            if (in.peek() == '0') in.get();
            else if (!digits()) return false;
            if (in.peek() == '.') { in.get(); if (!digits()) return false; }
            if (in.peek() == 'E' || in.peek() == 'e') {
                in.get();
                if (in.peek() == '+' || in.peek() == '-') in.get();
                if (!digits()) return false;
            }
            if (!in.good()) return false;
            const std::string token = data.substr(start, in.tellg() - start);
            double x;
            std::istringstream number(token);
            if (!(number >> x) || !number.eof() || !std::isfinite(x) ||
                std::abs(x) > std::numeric_limits<float>::max()) return false;
            if (key == "n_reads") {
                if (n_reads >= 0 || x < 0 || x > 9007199254740991.0 || x != std::floor(x)) return false;
                n_reads = static_cast<int64_t>(x);
            } else if (!values.emplace(key, x).second) return false;
        }
        in >> std::ws;
        if (in.peek() == '}') { in.get(); break; }
        if (!take(',')) return false;
    }
    in >> std::ws;
    if (!in.eof() || schema.empty() || digest.empty() || n_reads < 0) return false;
    const char* keys[] = {"mode_3prime","d_max_5prime","d_max_3prime","lambda_5prime",
        "lambda_3prime","bg_5_tc","bg_3_channel","mask_threshold","ss_mode","d_cpg_5prime",
        "d_noncpg_5prime","mixture_converged","mixture_d_damaged","mixture_pi_damaged",
        "pi_detected","pi_point","pi_lo","pi_hi","pi_state"};
    if (values.size() != sizeof(keys) / sizeof(*keys)) return false;
    for (auto k : keys) if (!values.count(k)) return false;
    auto legal = [&](const char* key, int top) {
        const double x = values.at(key);
        return x >= 0 && x <= top && x == std::floor(x);
    };
    if (!legal("mode_3prime", static_cast<int>(Damage3PrimeMode::neutral)) ||
        !legal("pi_state", static_cast<int>(taph::DamageConfidence::EXCESS_PRESENT_DECAY_UNAUTHENTICATED)) ||
        !legal("ss_mode", 1) || !legal("mixture_converged", 1) || !legal("pi_detected", 1)) return false;
    p.enabled      = true;   // model came from a real fit; required by the LSD rebuild path


    p.mode_3prime  = static_cast<Damage3PrimeMode>((int)values.at("mode_3prime"));
    p.d_max_5prime = values.at("d_max_5prime");
    p.d_max_3prime = values.at("d_max_3prime");
    p.lambda_5prime= values.at("lambda_5prime");
    p.lambda_3prime= values.at("lambda_3prime");
    p.bg_5_tc      = values.at("bg_5_tc");
    p.bg_3_channel = values.at("bg_3_channel");
    p.mask_threshold = values.at("mask_threshold");
    p.ss_mode        = values.at("ss_mode") != 0.0;
    p.d_cpg_5prime   = values.at("d_cpg_5prime");
    p.d_noncpg_5prime= values.at("d_noncpg_5prime");
    p.mixture_converged  = values.at("mixture_converged") != 0.0;
    p.mixture_d_damaged  = values.at("mixture_d_damaged");
    p.mixture_pi_damaged = values.at("mixture_pi_damaged");
    p.pi_detected  = values.at("pi_detected") != 0.0;
    p.pi_point     = values.at("pi_point");
    p.pi_lo        = values.at("pi_lo");
    p.pi_hi        = values.at("pi_hi");
    p.pi_state     = static_cast<taph::DamageConfidence>((int)values.at("pi_state"));
    if (!valid_profile(p)) return false;
    p.populate_mask_from_model();
    return true;
}

// ──────────────────── binary full split model (v3) ────────────────────────

inline constexpr char     DMGMODEL_MAGIC[4] = {'F','Q','D','M'};
inline constexpr uint32_t DMGMODEL_VERSION  = 3;

inline bool write_split_model_bin(const DamageSplitModel& m, const std::string& path,
                                  int64_t n_reads, const std::string& digest) {
    std::ofstream o(path, std::ios::binary);
    if (!o) return false;
    auto w = [&](const void* p, size_t n){ o.write(reinterpret_cast<const char*>(p), n); };
    w(DMGMODEL_MAGIC, 4);
    uint32_t ver = DMGMODEL_VERSION; w(&ver, 4);
    uint64_t nr = (uint64_t)n_reads; w(&nr, 8);
    uint32_t dl = (uint32_t)digest.size(); w(&dl, 4); w(digest.data(), dl);
    int32_t st = (int32_t)m.fallback.pi_state; w(&st, 4);
    double piv[3] = {m.fallback.pi_point, m.fallback.pi_lo, m.fallback.pi_hi}; w(piv, sizeof(piv));
    double sc[8] = {m.fallback.d_max_5prime, m.fallback.d_max_3prime,
                    m.fallback.lambda_5prime, m.fallback.lambda_3prime,
                    m.fallback.bg_5_tc, m.fallback.bg_3_channel,
                    m.fallback.mask_threshold, m.fallback.mixture_pi_damaged}; w(sc, sizeof(sc));
    int32_t mode = (int32_t)m.fallback.mode_3prime; w(&mode, 4);
    // v3 preserves the remaining make_lsd_classify_params inputs.
    // v2 lacks these values, so it cannot reproduce per-read scores.
    const auto& a = m.fallback;
    // Missing context estimates can be NaN. Use the profile's negative
    // sentinel, which selects the same neutral scale in libtaph.
    auto context = [](double x) { return std::isnan(x) ? -1.0 : x; };
    const double extra[] = {a.mixture_d_damaged, context(a.d_cpg_5prime),
                            context(a.d_noncpg_5prime)};
    const uint8_t flags[] = {a.mixture_converged, a.ss_mode, a.pi_detected};
    w(extra, sizeof(extra));
    w(flags, sizeof(flags));
    int32_t nb = (int32_t)m.bins.size(); w(&nb, 4);
    for (const auto& b : m.bins) {
        int32_t lo=b.lo, hi=b.hi; w(&lo,4); w(&hi,4);
        uint8_t ss = b.ss_mode ? 1 : 0; w(&ss,1);
        w(b.lod5_T.data(),     sizeof(b.lod5_T));
        w(b.lod5_C.data(),     sizeof(b.lod5_C));
        w(b.lod3_T.data(),     sizeof(b.lod3_T));
        w(b.lod3_C.data(),     sizeof(b.lod3_C));
        w(b.lod5_T_cpg.data(), sizeof(b.lod5_T_cpg));
        w(b.lod5_C_cpg.data(), sizeof(b.lod5_C_cpg));
    }
    o.close();
    return static_cast<bool>(o);
}

// Returns false on unreadable / bad magic / wrong version.
inline bool read_split_model_bin(const std::string& path, DamageSplitModel& m,
                                 int64_t& n_reads, std::string& digest) {
    std::ifstream f(path, std::ios::binary);
    if (!f) return false;
    auto r = [&](void* p, size_t n){ f.read(reinterpret_cast<char*>(p), n); };
    char mg[4]; r(mg,4); if (!f || std::memcmp(mg, DMGMODEL_MAGIC, 4) != 0) return false;
    uint32_t ver; r(&ver,4); if (!f || ver != DMGMODEL_VERSION) return false;
    uint64_t nr; r(&nr,8); if (!f) return false; n_reads = (int64_t)nr;
    uint32_t dl;
    r(&dl, sizeof(dl));
    if (!f || dl != 16) return false;
    digest.resize(dl);
    r(&digest[0], dl);
    if (!f) return false;
    int32_t st{};
    r(&st, sizeof(st));
    if (!f || st < 0 || st > static_cast<int>(taph::DamageConfidence::EXCESS_PRESENT_DECAY_UNAUTHENTICATED))
        return false;
    m.fallback.pi_state = static_cast<taph::DamageConfidence>(st);
    double piv[3]{}; r(piv,sizeof(piv));
    m.fallback.pi_point=piv[0]; m.fallback.pi_lo=piv[1]; m.fallback.pi_hi=piv[2];
    double sc[8]{}; r(sc,sizeof(sc));
    m.fallback.d_max_5prime=sc[0]; m.fallback.d_max_3prime=sc[1];
    m.fallback.lambda_5prime=sc[2]; m.fallback.lambda_3prime=sc[3];
    m.fallback.bg_5_tc=sc[4]; m.fallback.bg_3_channel=sc[5];
    m.fallback.mask_threshold=sc[6]; m.fallback.mixture_pi_damaged=sc[7];
    int32_t mode{}; r(&mode,4);
    if (!f || mode < 0 || mode > static_cast<int>(Damage3PrimeMode::neutral)) return false;
    for (double v : sc) if (!std::isfinite(v)) return false;
    for (double v : piv) if (!std::isfinite(v)) return false;
    m.fallback.mode_3prime = (Damage3PrimeMode)mode;
    double extra[3]{};
    uint8_t flags[3]{};
    r(extra, sizeof(extra));
    r(flags, sizeof(flags));
    if (!f) return false;
    for (auto v : flags) if (v > 1) return false;
    for (auto v : extra) if (!std::isfinite(v)) return false;
    m.fallback.mixture_d_damaged = extra[0];
    m.fallback.d_cpg_5prime = extra[1];
    m.fallback.d_noncpg_5prime = extra[2];
    m.fallback.mixture_converged = flags[0];
    m.fallback.ss_mode = flags[1];
    m.fallback.pi_detected = flags[2];
    m.cls_ready_ = false;
    m.fallback.enabled = true;
    if (n_reads < 0 || !valid_digest(digest) || !valid_profile(m.fallback)) return false;
    m.fallback.populate_mask_from_model();
    int32_t nb; r(&nb,4); if (!f || nb < 0 || nb > 100000) return false;
    m.bins.resize(nb);
    for (auto& b : m.bins) {
        r(&b.lo,4); r(&b.hi,4); uint8_t ss{}; r(&ss,1); if (!f || ss > 1) return false; b.ss_mode = (ss != 0);
        r(b.lod5_T.data(),     sizeof(b.lod5_T));
        r(b.lod5_C.data(),     sizeof(b.lod5_C));
        r(b.lod3_T.data(),     sizeof(b.lod3_T));
        r(b.lod3_C.data(),     sizeof(b.lod3_C));
        r(b.lod5_T_cpg.data(), sizeof(b.lod5_T_cpg));
        r(b.lod5_C_cpg.data(), sizeof(b.lod5_C_cpg));
        if (!f || b.lo < 0 || b.hi < b.lo) return false;
        for (auto table : {&b.lod5_T, &b.lod5_C, &b.lod3_T, &b.lod3_C, &b.lod5_T_cpg, &b.lod5_C_cpg})
            for (float v : *table) if (!std::isfinite(v)) return false;
    }
    return f && f.peek() == std::char_traits<char>::eof();
}

}  // namespace fqdup_model_io
