// Optional CT scores for use alongside a regular v4 observation file.
// Word order is little endian, independent of struct padding. The checks
// detect stale or damaged files, not malicious replacements.
namespace ct_cache {
using Word = uint64_t;
using Base = taph::ends::Cache;
using Digest = taph::ends::Fingerprint;
constexpr Word magic = UINT64_C(0x3145524f43535443); // CTSCORE1
// Bump on any change to the CT observation, fit or score semantics.
constexpr Word version = 7;
constexpr Word fixed_words = 8 + 11 + 6*ct::width + 4*ct::width*ct::width + 1;
static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559);
static_assert(sizeof(float)==4 && std::numeric_limits<float>::is_iec559);
static_assert(ct::width==12 && Base::version==4);
template<class To,class From> To convert(From x) {
    static_assert(sizeof(To)==sizeof(From));
    To v;
    std::memcpy(&v,&x,sizeof(v));
    return v;
}
inline void require(bool valid) {
    if (!valid) throw std::runtime_error("invalid CT score cache or mismatched v4 observations");
}
Word binding(const Base &data) {
    Digest d;
    d.word(data.identity);
    for (auto r : data.records) d.word(r.bits);
    return d.value;
}
// One ordering for both read and write.
template<class Transfer> void fields(ct::Summary &s, Transfer transfer) {
    transfer(s.n); transfer(s.eligible); transfer(s.partnered);
    transfer(s.end_hits[0]); transfer(s.end_hits[1]);
    Word m=s.minimum;
    transfer(m); require(m>=17 && m<=32); s.minimum=unsigned(m);
    transfer(s.control_errors);
    Word packed=convert<Word>(s.control_phred);
    transfer(packed); s.control_phred=convert<double>(packed);
    for (auto &c:s.cell) {
        transfer(c.n); transfer(c.hits); transfer(c.control_n);
        transfer(c.control); transfer(c.unpaired_c); transfer(c.unpaired_t);
    }
    for (auto &row:s.pair) for (auto &p:row) {
        transfer(p.count); transfer(p.left); transfer(p.right); transfer(p.both);
    }
    transfer(s.forward_only); transfer(s.reverse_only); transfer(s.partner_c);
}
void validate(const Base &data,const ct::Summary &s) {
    require(s.n==data.records.size() && s.eligible==data.summary.eligible && s.partnered<=s.eligible);
    Store dummy;
    dummy.eligible=s.eligible;
    require(s.minimum==unsigned(adaptive_minimum(dummy)));
    Word hits=0,controls=0,trials=0,pairs=0;
    for (const auto &c:s.cell) {
        const auto limit=2*s.eligible;
        require(c.n<=limit && c.control_n<=limit && c.unpaired_c<=limit && c.unpaired_t<=limit &&
                c.n+c.control_n+c.unpaired_c+c.unpaired_t<=limit && c.hits<=c.n &&
                c.control<=c.control_n && c.n+c.control_n<=2*s.partnered);
        hits+=c.hits; controls+=c.control; trials+=c.control_n;
    }
    require(s.end_hits[0]<=ct::width*s.eligible && s.end_hits[1]<=ct::width*s.eligible &&
            hits==s.end_hits[0]+s.end_hits[1] && controls==s.control_errors);
    require(std::isfinite(s.control_phred) && s.control_phred>=0. && s.control_phred<=trials);
    for (const auto &row:s.pair) for (const auto &p:row) {
        require(p.count<=4*s.partnered && p.left<=p.count && p.right<=p.count &&
                p.both<=p.left && p.both<=p.right && p.left+p.right-p.both<=p.count);
        pairs+=p.count;
    }
    require(s.forward_only<=s.partnered && s.reverse_only<=s.partnered &&
            s.forward_only+s.reverse_only<=s.partnered && s.forward_only<=hits &&
            s.partner_c<=2*ct::width*s.partnered && s.reverse_only<=s.partner_c);
    require(pairs<=ct::width*(2*ct::width-1)*s.partnered);
}
void save(const std::string &path, const Base &data, const ct::Evaluation &ev) {
    require(ev.scores.size()==(ev.usable()?data.records.size():0));
    validate(data,ev.summary);
    std::ofstream out;
    out.exceptions(std::ios::failbit|std::ios::badbit);
    out.open(path,std::ios::binary);
    Digest check;
    auto put=[&](Word x){ Base::put64(out,x); check.word(x); };
    put(magic); put(version); put(Base::version); put(ct::width);
    put(data.records.size()); put(data.identity); put(binding(data)); put(ev.usable());
    ct::Summary header=ev.summary;
    fields(header,put);
    for (const auto &s:ev.scores) {
        const U counts=U(s.hits) | (U(s.tested)<<5) | (U(s.masked)<<10) |
                       (U(s.clear_hits)<<15) | (U(s.partner_sites)<<20);
        put(convert<U>(s.witness) | (Word(convert<U>(s.any))<<32));
        put(convert<U>(s.regime) | (Word(counts)<<32));
    }
    Base::put64(out,check.value);
    out.close();
}
void load(const std::string &path,const Base &data,ct::Evaluation &ev) {
    std::ifstream in(path,std::ios::binary|std::ios::ate);
    if (!in) throw std::runtime_error("cannot open CT score cache");
    const std::streamoff bytes=in.tellg();
    in.seekg(0);
    Digest check;
    auto get=[&](){auto x=Base::get64(in);check.word(x);return x;};
    require(get()==magic && get()==version && get()==Base::version && get()==ct::width);
    Word n=get();
    require(n>0 && n<=INT32_MAX && n==data.records.size() && get()==data.identity &&
            get()==binding(data));
    const Word active=get();
    require(active<=1 && bytes>=0 && Word(bytes)==fixed_words*8+16*n*active);
    fields(ev.summary,[&](Word &v){v=get();});
    validate(data,ev.summary);
    ev.finish();
    require(active==Word(ev.usable()));
    ev.scores.clear();
    if (active) {
        ev.scores.resize(n);
        Word partnered=0;
        for (size_t i=0;i<n;++i) {
            const Word a=get(),b=get();
            if (!data.records[i].valid()) require(!a && !b);
            auto &s=ev.scores[i];
            const U counts=U(b>>32);
            s.witness=convert<float>(U(a)); s.any=convert<float>(U(a>>32));
            s.regime=convert<float>(U(b));
            s.hits=counts&31; s.tested=(counts>>5)&31;
            s.masked=(counts>>10)&31; s.clear_hits=(counts>>15)&31;
            s.partner_sites=(counts>>20)&31;
            require(!(counts>>25) && s.clear_hits<=s.hits && s.hits<=s.tested &&
                    s.tested<=s.partner_sites && s.partner_sites+s.masked<=2*ct::width);
            require(s.witness>=0.f && s.witness<=s.any && s.any<=s.regime && s.regime<=1.f &&
                    (s.hits || !s.witness));
            partnered+=s.partner_sites>0;
        }
        require(partnered==ev.summary.partnered);
    }
    require(Base::get64(in)==check.value && in.peek()==std::char_traits<char>::eof() && !in.bad());
}
} // namespace ct_cache
