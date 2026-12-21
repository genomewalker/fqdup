// Conservative event evidence when the SS population fraction is unidentified.
// Only the short-form, merged SS path uses it. No negative labels are inferred.
#include "taph/read_evidence.hpp"
namespace {
struct SSObservation {
    uint64_t owner = 0, bases[2]{};
    bool repeated = false;
};
struct SSContrast {
    uint64_t outer=0, inner=0, opposite=0, other=0;
    bool supported() const {
        // Direction, specificity and an inward gradient must agree. These
        // are screens, not calibrated tests on independent molecules.
        double a=outer, b=inner, h=a+b;
        return a-b > 4.*std::sqrt(a+b) &&
               h-opposite > 5.*std::sqrt(h+opposite) && h > other;
    }
};
class SSWitness {
    static constexpr int K=18, W=12, margin=6;
    static constexpr uint64_t mask=(1ULL<<(2*K))-1;
    std::unordered_map<uint64_t,SSObservation> index;
    SSContrast contrast[2];
    // Single mismatches on well-covered flanks, stratified by mutation.
    // Count every substitution direction with the same inclusion rule.
    struct Isolated {
        uint64_t count[16]{}, outer=0,inner=0;
        bool supported() const {
            constexpr int ct=4*1+3;
            const double n=count[ct];
            if(!(outer>inner+4.*std::sqrt(n)))return false;
            for(int j=0;j<16;++j){
                if(j==ct)continue;
                double other=count[j];
                if(n<=other+5.*std::sqrt(n+other))return false;
            }
            return true;
        }
    };
    // Condition on exactly one C>T in a complete window. Under the null
    // every witnessed C on this particular flank is equally likely. The
    // alternative mixes a flat background with an exponential end effect.
    // A window with only one C gives no evidence about positional decay.
    struct Decay {
        double score=0., largest=0.;
        void observe(unsigned cytosines,int hit) {
            double total=0.;
            for(int j=0;j<W;++j)
                if(cytosines & (1u<<j))total+=std::exp(-j/3.);
            const double n=__builtin_popcount(cytosines);
            const double term=std::log(.25+.75*n*std::exp(-hit/3.)/total);
            score+=term;
            largest=std::max(largest,term);
        }
        // Discount the most supportive hit. Shared witnesses still make
        // this a screen, not an independent-sample significance test.
        bool gradient() const { return score-largest>3.; }
        bool supports(const Isolated& iso) const {
            constexpr int ct=7;
            const double n=iso.count[ct];
            if (n<12) return false;
            for (int k=0;k<16;++k) {
                if (k==ct) continue;
                double other=iso.count[k];
                if (n-1 <= other+2.*std::sqrt(n-1+other)) return false;
            }
            return gradient();
        }
    };
    Decay decay[2];
    bool sparse=false, noisy=false;
    Isolated isolated[2];
    bool joint=false;
    // At most one isolated change per end can come from the query.
    // Discount both in the direction most favorable to a false call.
    bool joint_support() const {
        constexpr int ct=4*1+3;
        Isolated sum;
        for (const auto& end:isolated) {
            // An artifact at one end must not dominate a small,
            // chance excess at the other. Check both ends separately.
            if (end.outer==0) return false;
            const double n=end.count[ct]-1;
            if (end.outer-1<=end.inner+3.*std::sqrt(n)) return false;
            for (int j=0;j<16;++j) {
                const double other=end.count[j];
                if(j!=ct && n<=other+3.*std::sqrt(n+other)) return false;
                sum.count[j]+=end.count[j];
            }
            sum.outer+=end.outer;
            sum.inner+=end.inner;
        }
        sum.outer-=2;
        sum.count[ct]-=2;
        return sum.supported();
    }
    bool enabled[2]{};
    uint64_t expected=0;
    static unsigned code(char c) {
        switch(c) { case 'A':return 0; case 'C':return 1; case 'G':return 2; case 'T':return 3; default:return 4; }
    }
    static bool key(const FastqRecord& r,int e,uint64_t& k) {
        if (r.seq.size()<K+W) return false;
        size_t start=e?r.seq.size()-W-K:W;
        k=0;
        uint64_t words=0;
        for(int p=0;p<K;p++){
            unsigned b=code(r.seq[start+p]);
            if (b>3 || r.qual[start+p]<'5') return false;
            k=(k<<2)|b;
            if(p>=2) words|=1ULL<<(k&63);
        }
        return __builtin_popcountll(words)>=10;
    }
    void visit(const FastqRecord& r,uint64_t ord) {
        uint64_t f=0,rev=0;
        unsigned span=0;
        for(size_t p=0;p<r.seq.size();p++) {
            unsigned b=code(r.seq[p]);
            if(b>3||r.qual[p]<'5'){span=0;f=rev=0;continue;}
            f=((f<<2)|b)&mask;
            rev=(rev>>2)|(uint64_t(3-b)<<(2*K-2));
            if(++span<K)continue;
            for(int rc=0;rc<2;rc++){
                auto it=index.find(rc?rev:f);
                if(it==index.end())continue;
                auto& v=it->second;
                // A query repeated across reads is never allowed to
                // supply its own witness from another offset.
                if(v.owner==ord || v.repeated)continue;
                for(int side=0;side<2;side++) for(int j=0;j<W;j++){
                    // Only the tested flank must be present. The opposite
                    // flank can be absent, especially on short fragments.
                    if(side ? p+W-j>=r.seq.size() : p+1<size_t(K+W-j))continue;
                    size_t x=side?p+W-j:p+1+size_t(j)-K-W;
                    if(x<margin || x+margin>=r.seq.size() || r.qual[x]<'5')continue;
                    unsigned u=code(r.seq[x]);
                    if(u<4) v.bases[side^rc]|=1ULL<<(4*j+(rc?3-u:u));
                }
            }
        }
    }
    template<class F> void scan(const std::string& path,F work,bool first=false) {
        auto input=make_fastq_reader(path); FastqRecord r; taph::ends::Fingerprint fp;
        while(input->read(r)){
            profile_cli::check_record(r);
            fp.add(r.seq,r.qual);
            work(r,fp.count);
        }
        if(first)expected=fp.digest();
        else check(fp);
    }
    bool evidence(const FastqRecord& r,int e,SSContrast* pool,Isolated* clean=nullptr,Decay* model=nullptr) const {
        uint64_t k;
        if(!key(r,e,k))return false;
        auto found=index.find(k);
        if(found==index.end() || found->second.repeated)return false;
        const auto bases=found->second.bases[e];
        SSContrast c;
        unsigned cytosines=0;
        int first=W, checked=0, mutation=-1;
        for(int j=0;j<W;j++){
            unsigned a=(bases>>(4*j))&15;
            size_t x=e?r.seq.size()-1-j:j;
            auto b=code(r.seq[x]);
            if(!a || (a&(a-1)) || b>3 || r.qual[x]<'5' )continue;
            ++checked;
            if(a==2)cytosines|=1u<<j;
            if(a&(1u<<b))continue;
            mutation=4*__builtin_ctz(a)+int(b);
            if(a==2 && b==3)first=std::min(first,j);
            if(a==2 && b==3) ++(j<6?c.outer:c.inner);
            else if(a==8 && b==1) ++c.opposite;
            else ++c.other;
        }
        // Equal numbers of possible sites in the outer and inner
        // bands. Missing inner sites must not mimic an end gradient.
        if(clean && checked==W && c.outer+c.inner+c.opposite+c.other==1){
            if(model && first<W)model->observe(cytosines,first);
            ++clean->count[mutation];
            clean->outer+=c.outer;
            clean->inner+=c.inner;
        }
        if(pool){
            pool->outer+=c.outer;pool->inner+=c.inner;
            pool->opposite+=c.opposite;pool->other+=c.other;
        }
        if(c.other || c.opposite)return false;
        const bool multiple=c.outer+c.inner>=2;
        if(joint)return checked==W && first<4 && multiple;
        // Narrow the singleton window when the combined background of
        // other isolated substitutions exceeds the target substitution.
        if(sparse)return checked==W && (first<(noisy?1:3) || (first<4 && multiple));
        return checked>=5 && (first<(noisy?2:4) || multiple);
    }
public:
    bool capped=false;
    void fit(const std::string& path){
        scan(path,[&](const FastqRecord& r,uint64_t ord){
            for(int e=0;e<2;e++){
                uint64_t k;
                if(!key(r,e,k))continue;
                if(index.size()>=2000000){capped=true;return;}
                auto& x=index[k];
                if(x.owner)x.repeated=true;
                x.owner=ord;
            }
        },true);
        if(capped){index.clear();return;}
        scan(path,[&](const FastqRecord& r,uint64_t ord){visit(r,ord);});
        scan(path,[&](const FastqRecord& r,uint64_t){
            for(int e=0;e<2;e++)evidence(r,e,&contrast[e],&isolated[e],&decay[e]);
        });
        // A single enriched end cannot distinguish damage from a unilateral
        // technical conversion. Require corroboration in the same library.
        const bool both=decay[0].gradient() && decay[1].gradient() &&
            ((isolated[0].supported() && isolated[1].supported()) ||
             (contrast[0].supported() && contrast[1].supported()));
        constexpr int ct=7;
        const uint64_t total=isolated[0].count[ct]+isolated[1].count[ct];
        uint64_t background=0;
        for(const auto& end:isolated)
            for(int j=0;j<16;++j)
                if(j!=ct)background+=end.count[j];
        noisy=background>total;
        sparse=!both && total>=40 && decay[0].supports(isolated[0]) &&
                                      decay[1].supports(isolated[1]);
        enabled[0]=enabled[1]=both || sparse;
        if(!enabled[0] && joint_support()){
            joint=true;
            enabled[0]=enabled[1]=true;
        }
    }
    bool select(const FastqRecord& r) const {
        return (enabled[0]&&evidence(r,0,nullptr)) || (enabled[1]&&evidence(r,1,nullptr));
    }
    void check(const taph::ends::Fingerprint& fp) const {
        if(fp.digest()!=expected)throw std::runtime_error("Input changed during SS evidence passes");
    }
};
}
