#include "named_arg.hpp"
// Experimental reference-free DS ranking on complete fragments.
#include "fqdup/fastq_common.hpp"
#include "fqdup/profile_cli.hpp"
#include "taph/ds_latent.hpp"
#include <atomic>
#include <chrono>
#include <cstdio>
#include <iostream>
#include <memory>
#include <random>
#include <thread>
#include <mutex>

namespace {
using namespace taph::latent;
using U=uint32_t;
using Clock=std::chrono::steady_clock;
constexpr size_t BLOCK=1<<20;
struct View {
    const unsigned char* data;
    int len;
    bool reverse;
    int size() const { return len; }
    int operator[](int j) const {
        int i=reverse?len-j-1:j;
        int b=(data[i/4]>>(2*(i%4)))&3;
        return reverse?3-b:b;
    }
};
// No contiguous allocation or doubling of the packed base arena.
struct Store {
    std::vector<std::unique_ptr<unsigned char[]>> arena;
    std::vector<uint64_t> rows;
    size_t tail=BLOCK;
    void append(const Row& r) {
        if(rows.size()>=INT32_MAX) throw std::length_error("too many FASTQ records");
        if(r.empty()) { rows.push_back(0); return; }
        size_t bytes=(r.size()+3)/4;
        if(tail+bytes>BLOCK) {
            arena.emplace_back(new unsigned char[BLOCK]());
            tail=0;
        }
        rows.push_back((((arena.size()-1)*BLOCK+tail)<<10)|r.size());
        for(size_t j=0;j<r.size();++j) arena.back()[tail+j/4]|=r[j]<<(2*(j%4));
        tail+=bytes;
    }
    View get(U q) const {
        auto word=rows[q/2];
        if(!word) return {nullptr,0,false};
        size_t pos=word>>10;
        return {arena[pos/BLOCK].get()+pos%BLOCK,int(word&1023),bool(q&1)};
    }
};
template<class F> void parallel(size_t n,int threads,F fn) {
    std::atomic<size_t> next{0};
    std::vector<std::thread> pool;
    std::exception_ptr error;
    std::mutex guard;
    auto run=[&] {
        try {
            for(;;) {
                size_t start=next.fetch_add(256);
                if(start>=n) break;
                for(size_t i=start;i<std::min(n,start+256);++i) fn(i);
            }
        } catch(...) {
            std::lock_guard<std::mutex> lock(guard);
            error=std::current_exception(); next.store(n);
        }
    };
    try { for(int i=1;i<threads;++i) pool.emplace_back(run); }
    catch(...) { for(auto& th:pool) th.join(); throw; }
    run();
    for(auto& th:pool) th.join();
    if(error) std::rethrow_exception(error);
}
inline U seed(View r) {
    U key=0;
    for(int j=6;j<21;++j) key=(key<<2)|r[j];
    return key;
}
inline bool query(View r,U& key) {
    if(r.len<30) return false;
    bool t=false;
    for(int j=0;j<6;++j) t|=r[j]==3;
    if(!t) return false;
    U flags=0; key=0;
    for(int j=6;j<21;++j) { flags|=1u<<r[j]; key=(key<<2)|r[j]; }
    return flags==15;
}
// First observed prefix (12 bits), largest relative offset (9),
// disagreements per base (6). Disagreements are always excluded, including
// conflicting copies at the same offset. No unbounded lists of matches.
void vote(std::atomic<U>& slot,U prefix,U start) {
    U old=slot.load(std::memory_order_relaxed);
    for(;;) {
        U v=old;
        if(!old) v=prefix|(start<<12);
        else {
            if(((old>>12)&511)<start) v=(old&~(511u<<12))|(start<<12);
            for(int j=0;j<6;++j) if(((old^prefix)>>(2*j))&3) v|=1u<<(22+j);
        }
        if(v==old || slot.compare_exchange_weak(old,v,std::memory_order_relaxed)) return;
    }
}
// Compact CSR. Each 32-key block has one absolute base and byte offsets.
// A rare block containing >255 retained queries uses 16-bit offsets.
// More than 128 queries in one bucket is a skip in either representation.
struct Directory {
    struct Block {
        U base=0,wide=0,skip=0;
        unsigned char pos[33]{};
    };
    using Wide=std::array<uint16_t,33>;
    std::vector<Block> blocks;
    std::vector<Wide> overflow;
    explicit Directory(U size):blocks(size/32) {}
    void count(U key) {
        auto& x=blocks[key>>5].pos[key&31];
        if(x<129) ++x;
    }
    U layout() {
        U total=0;
        for(auto& b:blocks) {
            b.base=total;
            unsigned sum=0;
            for(int j=0;j<32;++j) if(b.pos[j]<=128) sum+=b.pos[j];
            if(sum>255) {
                overflow.emplace_back();
                b.wide=U(overflow.size());
            }
            unsigned end=0;
            for(int j=0;j<=32;++j) {
                if(b.pos[j]<=128) end+=b.pos[j];
                else b.skip|=1u<<j;
                if(b.wide) overflow[b.wide-1][j]=uint16_t(end);
                else b.pos[j]=static_cast<unsigned char>(end);
            }
            total+=sum;
        }
        return total;
    }
    bool insert(U key,U q,std::vector<U>& index) {
        auto& b=blocks[key>>5];
        auto j=key&31;
        // A saturated bucket has zero allocated slots. The preceding
        // bucket cursor is mutable, so use the original skip mask.
        if(b.skip&(1u<<j)) return false;
        U offset=b.wide ? --overflow[b.wide-1][j] : --b.pos[j];
        index[b.base+offset]=q;
        return true;
    }
    std::pair<U,U> range(U key) const {
        const auto& b=blocks[key>>5];
        auto j=key&31;
        if(!b.wide) return {b.base+b.pos[j],b.base+b.pos[j+1]};
        const auto& a=overflow[b.wide-1];
        return {b.base+a[j],b.base+a[j+1]};
    }
    size_t bytes() const { return blocks.size()*sizeof(Block)+overflow.capacity()*sizeof(Wide); }
};
void collect(const Store& db,std::atomic<U>* votes,int threads) {
    size_t n=db.rows.size();
    U buckets=1<<16;
    while(buckets<(1u<<30) && buckets<8*n) buckets*=2;
    const U mask=buckets-1;
    Directory ptr(buckets);
    U key;
    for(U q=0;q<2*n;++q) if(query(db.get(q),key)) ptr.count(key&mask);
    U sum=ptr.layout();
    std::vector<U> index(sum);
    for(U q=0;q<2*n;++q) if(query(db.get(q),key)) ptr.insert(key&mask,q,index);
    std::cerr<<"anchors="<<sum<<" buckets="<<buckets<<" index_bytes="
             <<ptr.bytes()+index.size()*sizeof(U)<<"\n";
    parallel(2*n,threads,[&](U q) {
        auto w=db.get(q);
        if(w.len<30) return;
        // A short supporting fragment can extend only a few bases beyond
        // the queried end. Never count co-starting molecules as witnesses.
        const int first=w.len<=45 ? 7 : 11;
        U code=0;
        for(int j=first;j<w.len-6;++j) {
            code=((code<<2)|w[j])&0x3fffffff;
            if(j<first+14) continue;
            const int start=j-20;
            auto [lo,hi]=ptr.range(code&mask);
            if(lo==hi || hi-lo>128) continue;
            U candidates[30],count=0;
            for(U k=lo;k<hi;++k) {
                U target=index[k];
                if(mask!=0x3fffffff && seed(db.get(target))!=code) continue;
                if(count==30) { count=0; break; }
                candidates[count++]=target;
            }
            for(U k=0;k<count;++k) {
                U target=candidates[k];
                if(target/2==q/2) continue;
                auto r=db.get(target);
                // Use the available distal flank on short fragments. Require
                // 21 exact aligned bases or at least 24 with <=1 mismatch.
                // The first six target positions never enter this comparison.
                const bool near=start<5;
                int end=std::min(r.len-(near?1:3),w.len-start),errors=0;
                if(near) {
                    // Longer agreement compensates for the extra offsets.
                    if(end<29) continue;
                    if(end>32) end=std::max(32,end-3);
                } else {
                    if(end>=33) end-=3;
                    if(end<27) continue;
                }
                for(int pos=21;pos<end && errors<=1;++pos)
                    errors+=r[pos]!=w[start+pos];
                if(errors>1 || (errors && end<(near?32:30))) continue;
                U prefix=0;
                for(int z=0;z<6;++z) prefix|=w[start+z]<<(2*z);
                vote(votes[target],prefix,start);
            }
        }
    });
}
// In the oriented 5' window use A/G discordance as a reverse-complement
// control for T/C discordance. This combines variation and sequencing
// error. It cannot identify either source of disagreement separately.
struct Evidence {
    // At distance d, bf[d][0] is the likelihood ratio for observing C
    // in the witness and bf[d][1] for observing T.
    double bf[300][2]{};
    double ag=0,ga=0;
    uint64_t a=0,g=0;
    void fit(const Store& db,const Fit& model,const std::atomic<U>* votes) {
        uint64_t a_to_g=0,g_to_a=0;
        for(U q=0;q<2*db.rows.size();++q) {
            U v=votes[q].load(std::memory_order_relaxed);
            if(!v) continue;
            const auto s=db.get(q);
            for(int j=0;j<6;++j) {
                if((v>>(22+j))&1) continue;
                const int b=(v>>(2*j))&3;
                if(b!=0 && b!=2) continue;
                if(s[j]==0) { ++a; a_to_g+=b==2; }
                if(s[j]==2) { ++g; g_to_a+=b==0; }
            }
        }
        // One mismatch in 100 pseudo-observations stabilizes sparse controls.
        ag=(a_to_g+1.)/(a+100.);
        ga=(g_to_a+1.)/(g+100.);
        double gc=0;
        for(size_t k=0;k<model.grid.size();++k) gc+=model.weights[k]*model.grid[k].gc;
        for(int d=0;d<300;++d) {
            double damage=0;
            for(size_t k=0;k<model.grid.size();++k) {
                const auto& m=model.grid[k];
                damage+=model.weights[k]*m.gc*m.amplitude*std::exp(-d/m.tau);
            }
            damage/=gc;
            // Under conversion the target precursor is C. Otherwise the
            // observed T is original. A witness C may itself convert to T.
            const double pc1=(1-ga)*(1-damage),pc0=ag*(1-damage);
            bf[d][0]=pc1/pc0;
            bf[d][1]=(1-pc1)/(1-pc0);
        }
    }
};
struct Context {
    Motif motif;
    std::vector<Matrix> matrices;
    double rho=0;
    std::vector<std::array<double,300>> rates;
    void train(const Fit& fit) {
        if(!fit.resolved || (!rho&&!motif.active)) return;
        rates.resize(fit.grid.size());
        for(size_t k=0;k<fit.grid.size();++k) {
            const auto& m=fit.grid[k];
            if(motif.active) matrices.push_back(motif.transition(m.gc,rho));
            for(int j=0;j<300;++j)
                rates[k][j]=m.amplitude*std::exp(-j/m.tau);
        }
    }
};

struct Score { double ranked=-1,base=-1; int support=0; };
Score score(const Store& db,U id,const Fit& fit,const std::atomic<U>* votes,const Evidence& evidence,const Context* context=nullptr) {
    auto r=db.get(2*id);
    if(!r.len || !fit.resolved) return {};
    int gc=0,sites[12],ns=0;
    double factors[12];
    int positions[12];
    for(int j=0;j<r.len;++j) gc+=r[j]==1||r[j]==2;
    for(int e=0;e<2;++e) {
        U v=votes[2*id+e].load(std::memory_order_relaxed);
        if(!v) continue;
        auto s=db.get(2*id+e);
        for(int j=0;j<6;++j) {
            int b=(v>>(2*j))&3;
            if(s[j]!=3 || ((v>>(22+j))&1) || (b!=1 && b!=3)) continue;
            // Use one likelihood ratio per site irrespective of copy count.
            int distance=int((v>>12)&511)+j;
            positions[ns]=e?r.len-1-j:j;
            sites[ns]=j; factors[ns++]=evidence.bf[distance][b==3]-1;
        }
    }
    double clean=0,base=0,rank=0;
    if(context && (context->rho>0||context->motif.active)) {
        unsigned char bases[300];
        double ratios[300];
        for(int j=0;j<r.len;++j) bases[j]=r[j];
        if(ns) {
            std::fill_n(ratios,r.len,1.);
            for(int j=0;j<ns;++j) ratios[positions[j]]=1+factors[j];
        }
        for(size_t k=0;k<fit.grid.size();++k) {
            const auto gc0=fit.grid[k].gc;
            auto run=[&](const double* obs) {
                return forward(bases,r.len,gc0,context->rates[k].data(),context->rho,obs,context->motif.active?&context->matrices[k]:nullptr);
            };
            auto a=run(nullptr);
            clean+=fit.weights[k]*a.intact;
            base+=fit.weights[k]*a.total;
            rank+=fit.weights[k]*(ns?run(ratios).total:a.total);
        }
    } else for(size_t k=0;k<fit.grid.size();++k) {
        const auto& m=fit.grid[k];
        double gain;
        double logp=m.logp(r,gain)+gc*m.bg[0]+(r.len-gc)*m.bg[1];
        double weight=fit.weights[k]*std::exp(logp);
        base+=weight;
        clean+=weight*std::exp(-gain);
        for(int j=0;j<ns;++j) weight*=1+factors[j]*m.odds[sites[j]];
        rank+=weight;
    }
    if(!(base>0 && rank>0)) throw std::runtime_error("invalid DS likelihood");
    return {std::clamp(1-clean/rank,0.,1.),std::clamp(1-clean/base,0.,1.),ns};
}
}
int ds_rank_main(int argc,char** argv) try {
    const auto usage = [](std::ostream& out) {
        out << "Usage: fqdup ds-rank -i FILE [-p THREADS]\n"
               "  -i, --input FILE    Deduplicated merged FASTQ, plain or gzip\n"
               "  -p, --threads N     Worker threads (1-128, default 1)\n"
               "Experimental DS only. TSV: ordinal, ranking score, latent score, supported sites.\n";
    };
    if (argc == 1) { usage(std::cerr); return 2; }
    std::string path, workers;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "-h" || a == "--help") { usage(std::cout); return 0; }
        if (a == "-i" || a == "--input") fqdup::take_once(i, argc, argv, path);
        else if (a == "-p" || a == "--threads") fqdup::take_once(i, argc, argv, workers);
        else throw std::invalid_argument("Unexpected argument '" + a + "'. Use -i FILE and optionally -p THREADS.");
    }
    if (path.empty()) throw std::invalid_argument("Specify -i FILE");
    int threads = workers.empty() ? 1 : profile_cli::integer(workers, 1, 128);
    auto last=Clock::now();
    auto report=[&](const char* phase) {
        auto now=Clock::now();
        std::cerr<<phase<<"_seconds="<<std::chrono::duration<double>(now-last).count()<<"\n";
        last=now;
    };
    Store db;
    std::vector<Row> sample;
    std::mt19937_64 rng(41342);
    size_t eligible=0;
    auto input=make_fastq_reader(path);
    FastqRecord rec;
    Row row;
    while(input->read(rec)) {
        profile_cli::check_record(rec);
        row.clear();
        if(rec.seq.size()>=30 && rec.seq.size()<=300) {
            for(char b:rec.seq) {
                if(b!='A'&&b!='C'&&b!='G'&&b!='T') { row.clear(); break; }
                row.push_back(b=='A'?0:b=='C'?1:b=='G'?2:3);
            }
        }
        db.append(row);
        if(row.empty()) continue;
        ++eligible;
        if(eligible<=40000) sample.push_back(row);
        else {
            auto j=std::uniform_int_distribution<size_t>(0,eligible-1)(rng);
            if(j<40000) sample[j]=row;
        }
    }
    input.reset();
    size_t n=db.rows.size();
    std::cerr<<"records="<<n<<" eligible="<<eligible<<" packed_bytes="<<db.arena.size()*BLOCK
             <<" row_bytes="<<db.rows.capacity()*sizeof(uint64_t)<<"\n";
    report("input");
    Context context;
    if(sample.size()>=10000) context.rho=persistence(sample);
    if(sample.size()>=10000) context.motif.learn(sample,context.rho);
    std::cerr<<"motif="<<context.motif.active<<"\n";
    auto fit=estimate(sample,context.rho,context.motif.active?&context.motif:nullptr);
    std::cerr<<"resolved="<<fit.resolved<<" patterns="<<fit.grid.size()<<" gap="<<fit.gap<<"\n";
    context.train(fit);
    std::cerr<<"persistence="<<context.rho<<"\n";
    report("fit");
    std::unique_ptr<std::atomic<U>[]> votes;
    Evidence evidence;
    if(fit.resolved) {
        votes.reset(new std::atomic<U>[2*n]);
        for(size_t i=0;i<2*n;++i) votes[i].store(0);
        collect(db,votes.get(),threads);
        evidence.fit(db,fit,votes.get());
        std::cerr<<"control_A="<<evidence.a<<" control_G="<<evidence.g
                 <<" A_to_G="<<evidence.ag<<" G_to_A="<<evidence.ga<<"\n";
    }
    report("overlap");
    size_t supported=0;
    std::vector<Score> out(65536);
    for(size_t start=0;start<n;start+=out.size()) {
        size_t count=std::min(n-start,out.size());
        parallel(count,threads,[&](size_t j){out[j]=score(db,U(start+j),fit,votes.get(),evidence,&context);});
        for(size_t j=0;j<count;++j) {
            auto s=out[j];
            supported+=s.support>0;
            int rc=s.base<0?std::printf("%zu\tNA\tNA\t0\n",start+j+1):
                std::printf("%zu\t%.9g\t%.9g\t%d\n",start+j+1,s.ranked,s.base,s.support);
            if(rc<0) throw std::runtime_error("output write failed");
        }
    }
    if(std::fflush(stdout)) throw std::runtime_error("output flush failed");
    report("score_output");
    std::cerr<<"supported="<<supported<<"\n";
    return 0;
} catch(const std::exception& e) {
    std::cerr<<"ds-rank: "<<e.what()<<"\n";
    return 1;
}
