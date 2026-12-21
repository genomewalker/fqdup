// Reference-free terminal split for known, deduplicated preparations.
// Orient each end inwards, complementing a DS right end to put C/T first.
#include "taph/terminal_profile.hpp"
#include "joint_integrity.hpp"
#include <unordered_map>
#include <unordered_set>
#include <cmath>

namespace joint_split {
using namespace taph::reference_free;
using Key = std::uint64_t;
int code(char c) {
    switch (c & ~32) {
    case 'A': return 0;
    case 'C': return 1;
    case 'G': return 2;
    case 'T': return 3;
    default: return -1;
    }
}
// Index the inward segment beyond all five tested positions. A second
// conversion in that window cannot destroy the seed for the first one.
constexpr int span=16, width=5, control=9;
constexpr unsigned limit=64;
struct Slot {
    std::uint32_t head=0;
    unsigned queries=0, witnesses=0;
};
struct Target {
    std::uint32_t read, next;
    unsigned char end, offset;
    unsigned char allele[width]{}, long_mask=0;
    FirstBaseSupport support;
};
struct View {
    const Read& r;
    bool reverse, complement;
    int size() const { return int(r.sequence.size()); }
    int at(int k,int phred=20) const {
        int p=reverse ? size()-1-k : k;
        if(r.quality[p]<33+phred) return -1;
        int b=code(r.sequence[p]);
        return b<0 ? -1 : (complement ? 3-b : b);
    }
};
template<class F>
void seeds(View r,int first,int last,F emit) {
    std::uint32_t key=0;
    int n=0;
    for(int k=first;k<std::min(r.size(),last+span);++k) {
        const int base=r.at(k);
        if(base<0) { n=0; key=0; continue; }
        key=(key<<2)|unsigned(base);
        if(++n>=span) emit(k+1-span,Key(key));
    }
}
// Compare the rest of the overlapping interior to distinguish repeats.
// Do not compare the query's other terminal window or the donor's tail.
int agreement(View q,int a,View w,int b) {
    const int n=std::min(q.size()-width-a,w.size()-width-b);
    int exact=span, diff=0;
    for(int k=span;k<n;++k) {
        const int x=q.at(a+k), y=w.at(b+k);
        if(x<0 || y<0) continue;
        if(x==y) ++exact;
        else if(++diff>1) return 0;
    }
    return !diff || exact>=31 ? exact : 0;
}
struct Counts {
    size_t hits[2]{}, trials[2]{};
    double noise() const { return (hits[1]+1.)/(trials[1]+2.); }
    bool excess(double z) const {
        if (!trials[0] || !trials[1]) return false;
        const double p=double(hits[0]+hits[1])/(trials[0]+trials[1]);
        const double var=p*(1-p)*(1./trials[0]+1./trials[1]);
        return var>0 && double(hits[0])/trials[0]-double(hits[1])/trials[1]>=z*std::sqrt(var);
    }
};
// Orientation-independent identity is used only for excluding copies.
// Witness records neither train the fit nor enter any output stream.
std::string identity(std::string s) {
    std::string rc(s.size(),'N');
    for(size_t j=0;j<s.size();++j) {
        int b=code(s[j]);
        s[j]=b<0?'N':"ACGT"[b];
        if(b>=0) rc[s.size()-1-j]="TGCA"[b];
    }
    return std::min(s,rc);
}
template<class F>
void supplement(const std::string& path,const std::vector<Read>& queries,
                fqdup::SplitPreview& summary,F consume) {
    auto src=make_fastq_reader(path);
    std::unordered_set<std::string> seen;
    for(const auto& r:queries) seen.insert(identity(r.sequence));
    FastqRecord row;
    size_t bases=0;
    while(src->read(row)) {
        profile_cli::check_record(row);
        if(row.seq.size()!=row.qual.size() || row.seq.find_first_not_of("ACGTNacgtn")!=std::string::npos ||
           std::any_of(row.qual.begin(),row.qual.end(),[](unsigned char q){return q<33 || q>126;}))
            throw std::invalid_argument("Invalid witness sequence or Phred+33 quality");
        ++summary.witness_input;
        if(row.seq.size()<30 || row.seq.size()>1000) { ++summary.witness_filtered; continue; }
        if(!seen.insert(identity(row.seq)).second) { ++summary.witness_shared; continue; }
        bases+=row.seq.size();
        if(++summary.witness_used>2000000 || bases>200000000)
            throw std::runtime_error("Witness input exceeds 2M distinct reads or 200M bases");
        consume(Read{row.seq,row.qual},queries.size()+summary.witness_used);
    }
    if(!summary.witness_used)
        throw std::invalid_argument("No distinct usable sequences in witness FASTQ");
}
void run(const std::string& path, bool split, bool ds, const std::string& selected,
         const std::string& rest, const std::string& unknown, const std::string& recovered,
         const std::string& witnesses, fqdup::SplitPreview& summary) {
    summary.joint=true;

    std::vector<Read> v;
    auto src=make_fastq_reader(path);
    FastqRecord row;
    ReplayFingerprint input,replay;
    size_t total=0;
    while(src->read(row)) {
        profile_cli::check_record(row);
        total+=row.seq.size();
        if (total>100000000 || v.size()>=1000000)
            throw std::runtime_error("Joint split exceeds the in-memory limit of 1M reads or 100M bases");
        input.record(row);
        v.push_back({row.seq,row.qual});
    }
    src.reset();
    auto fit=fit_terminal_model(v);
    auto direction=ds ? Direction::ds : Direction::ss;
    const auto d=static_cast<unsigned>(direction);
    auto profile=terminal_profile(fit,direction);
    summary.joint_scored=fit.scored;
    std::vector<unsigned char> calls(v.size(),2);
    // Freeze primary assignments before adding evidence. Both stages
    // use exactly the same fit. Release the first index before rebuilding.
    auto assign=[&](fqdup::SplitPreview& stage) {
        if(!profile && stage.supplemented)
            supplement(witnesses,v,stage,[](const Read&,size_t){});
        if (profile) {
            stage.joint_complete=true;
            std::unordered_map<Key,Slot> index;
            std::vector<Target> targets;
            auto query=[&](size_t i,int e){return View{v[i],bool(e),bool(ds && e)};};
            auto key_for=[](Key key,bool reversed){return key | (Key(reversed)<<32);};
            for(size_t i=0;i<v.size();++i) if(fit.reads[i].scored) {
                for(int e=0;e<2;++e) for(int off:{0,control}) {
                    int start=off+width;
                    seeds(query(i,e),start,start,[&](int,Key key){
                        auto& slot=index[key_for(key,!ds && e)];
                        if(++slot.queries>limit) return;
                        targets.push_back({std::uint32_t(i),slot.head,
                                           static_cast<unsigned char>(e),static_cast<unsigned char>(off)});
                        slot.head=std::uint32_t(targets.size());
                    });
                }
            }
            // Every vote names another record. Omit repeated anchors in both
            // roles, including earlier votes when a key exceeds the budget.
            std::vector<unsigned char> in_panel;
            std::vector<size_t> representative;
            std::unordered_map<std::string,size_t> owners;
            if(stage.supplemented) {
                in_panel.resize(v.size());
                representative.resize(v.size());
                for(size_t i=0;i<v.size();++i) if(fit.reads[i].scored)
                    representative[i]=owners.emplace(identity(v[i].sequence),i).first->second;
            }
            auto vote=[&](const Read& donor,size_t i) {
                for(int j=0;j<(ds?2:4);++j) {
                    View w{donor,bool(j&1),bool((j&1)^(j>>1))};
                    seeds(w,width+1,w.size()-span,[&](int start,Key key){
                        auto it=index.find(key_for(key,j>>1));
                        if(it==index.end()) return;
                        auto& slot=it->second;
                        if(slot.queries>limit || ++slot.witnesses>limit) return;
                        for(auto p=slot.head;p;p=targets[p-1].next) {
                            auto& t=targets[p-1];
                            if((stage.supplemented ? representative[t.read] : t.read)==i) continue;
                            const View q=query(t.read,t.end);
                            const int common=agreement(q,t.offset+width,w,start);
                            if(!common) continue;
                            // Reject a local conflict outside the C/T channel. A
                            // second C/T difference is allowed on these strands.
                            // Test the same compatibility in the interior control.
                            int usable=0;
                            bool conflict=false;
                            for(int k=0;k<width;++k) {
                                const int pos=start-width+k;
                                if(pos<width) continue;
                                const int x=q.at(t.offset+k), y=w.at(pos);
                                if(x<0 || y<0) continue;
                                if(x!=y && !(x==3 && y==1)) conflict=true;
                                ++usable;
                            }
                            if(conflict || common+usable<19) continue;
                            for(int k=0;k<width;++k) {
                                const int pos=start-width+k;
                                if(pos<width) continue;
                                const int b=w.at(pos,30);
                                if(b<0) continue;
                                if(stage.supplemented && i<v.size() && t.offset==0 &&
                                   q.at(k,30)==3 && b==1) in_panel[t.read]=1;
                                t.allele[k]|=1u<<b;
                                if(k==0 && b==1 && t.offset==0) t.support.observe(std::uint32_t(i),start);
                                if(common+usable-1>=24) t.long_mask|=1u<<k;
                            }
                        }
                    });
                }
            };
            for(size_t i=0;i<v.size();++i) if(fit.reads[i].scored) {
                if(stage.supplemented && representative[i]!=i) continue;
                vote(v[i],i);
            }
            if(stage.supplemented) {
                owners.clear();
                supplement(witnesses,v,stage,vote);
            }
            Counts count[2], by_span[2][2];
            std::vector<unsigned> confirmed(v.size());
            std::vector<unsigned> extended(v.size());
            std::vector<unsigned> hits(v.size()),matched(v.size()),products(v.size());
            for(size_t i=0;i<v.size();++i) if(fit.reads[i].scored)
                for(int e=0;e<2;++e) for(int k=0;k<width;++k)
                    if(query(i,e).at(k)==3) products[i]|=1u<<(width*e+k);
            for(const auto& item:index) {
                const auto& slot=item.second;
                if(slot.queries>limit || slot.witnesses>limit) {
                    stage.joint_skipped+=slot.queries;
                    continue;
                }
                for(auto p=slot.head;p;p=targets[p-1].next) {
                    const auto& t=targets[p-1];
                    const size_t i=t.read;
                    const int e=t.end;
                    const bool internal=t.offset!=0;
                    for(int k=0;k<width;++k) {
                        const int b=query(i,e).at(t.offset+k,30);
                        if(b!=1 && b!=3) continue;
                        const unsigned bit=1u<<(width*e+k);
                        if(!internal && b==3 && t.allele[k]==8) matched[i]|=bit;
                        if(t.allele[k]!=2) continue;
                        const bool longer=t.long_mask & (1u<<k);
                        auto& local=by_span[e][longer];
                        ++local.trials[internal];
                        ++count[e].trials[internal];
                        if(b==3) {
                            ++local.hits[internal];
                            ++count[e].hits[internal];
                            if(!internal && longer) extended[i]|=bit;
                            if(!internal) hits[i]|=bit;
                            if(!internal && k==0 && t.support.replicated()) confirmed[i]|=bit;
                        }
                    }
                }
            }
            bool active=false;
            for(int e=0;e<2;++e) {
                const auto& end=e ? profile->three_prime : profile->five_prime;
                stage.joint_peaks[e]=end[0];
                stage.joint_noise[e]=count[e].noise();
                for(int len=0;len<2;++len) {
                    const auto& c=by_span[e][len];
                    // Shrink thin control strata toward the pooled end rate.
                    stage.joint_rate[e][len]=(c.hits[1]+100.*count[e].noise())/(c.trials[1]+100.);
                }
                stage.joint_hits[e]=count[e].hits[0];
                stage.joint_trials[e]=count[e].trials[0];
                stage.joint_controls[e]=count[e].trials[1];
                stage.joint_control_hits[e]=count[e].hits[1];
                stage.joint_enabled[e]=!stage.ss_blocked && count[e].excess(4.) &&
                                         end[0]>0 && end[4]<=end[0]*.5;
                active |= stage.joint_enabled[e];
            }
            stage.joint_active=active;
            if(active) for(size_t i=0;i<v.size();++i) if(fit.reads[i].scored) {
                const auto& par=fit.parameters[fit.reads[i].fold][d];
                unsigned passed=0, sites[2]{};
                if (!stage.supplemented && stage.joint_enabled[0] && stage.joint_enabled[1] && matched[i]==products[i]) calls[i]=1;
                for(int e=0;e<2;++e) for(int k=0;k<5;++k) {
                    if(!stage.joint_enabled[e] || !(hits[i] & (1u<<(5*e+k)))) continue;
                    double q=0;
                    for(const auto& p:par.profile)
                        q+=p.weight*p.exposure*p.exposed_peak[e]*std::pow(p.decay,k);
                    // Single-hit support must be localized near the fitted peak.
                    const bool longer=extended[i] & (1u<<(5*e+k));
                    if(q>=.25*par.end[e].mean_peak && q>=4.*(1.-q)*stage.joint_rate[e][longer]) {
                        passed|=1u<<(5*e+k);
                        ++sites[e];
                    }
                }
                if(!passed || (stage.supplemented && calls[i]!=2)) continue;
                if(stage.supplemented) {
                    if(passed & (passed-1)) ++stage.two_sites;
                    else if(passed & confirmed[i]) ++stage.replicated;
                    else continue;
                    if(!in_panel[i]) ++stage.external_only;
                }
                calls[i]=stage.supplemented ? 3 : 0;
                for(int e=0;e<2;++e) stage.joint_sites[e]+=sites[e];
            }
        }
    };
    assign(summary);
    if(!witnesses.empty()) {
        auto& extra=summary.recovery;
        extra=std::make_shared<fqdup::SplitPreview>();
        extra->supplemented=true;
        extra->ss_blocked=summary.ss_blocked;
        assign(*extra);
        summary.recovered=std::count(calls.begin(),calls.end(),3);
    }
    summary.selected=std::count(calls.begin(),calls.end(),0);
    summary.remainder=std::count(calls.begin(),calls.end(),1);
    summary.unresolved=v.size()-summary.selected-summary.remainder-summary.recovered;
    if(!split) return;
    FastqWriter yes(selected,true,1,1u<<20),other(rest,true,1,1u<<20),pending(unknown,true,1,1u<<20);
    std::unique_ptr<FastqWriter> rescue;
    if(summary.recovery) rescue=std::make_unique<FastqWriter>(recovered,true,1,1u<<20);
    FastqWriter* out[]={&yes,&other,&pending,rescue.get()};
    src=make_fastq_reader(path);
    while(src->read(row)) {
        profile_cli::check_record(row);
        replay.record(row);
        out[calls.at(replay.count-1)]->write(row);
    }
    if(replay.count!=input.count || replay.digest()!=input.digest())
        throw std::runtime_error("Input changed during joint split");
    for(auto writer:out) if(writer) writer->close();
}
}
