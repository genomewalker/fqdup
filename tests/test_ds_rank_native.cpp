// Standalone test. Build with the fqdup include flags and -ffunction-sections
// -fdata-sections -Wl,--gc-sections to discard the unused CLI dispatcher.
#include "../src/ds_rank.cpp"
#include <cassert>
#include <cstring>
#include <iostream>

static Row encode(std::string s) {
    Row r;
    for(char b:s) r.push_back(std::string("ACGT").find(b));
    return r;
}
static Row rev(Row r) {
    std::reverse(r.begin(),r.end());
    for(auto& c:r) c=3-c;
    return r;
}
#define check(x) verify((x),__LINE__)
static void verify(bool ok,int line) {
    if(!ok) throw std::runtime_error("native DS regression line "+std::to_string(line));
}
int main() {
    // Independent enumeration of every ancestral word for each observed
    // five-base word, including simultaneous conversions on both strands.
    for(double rho:{0.,.09,.25}) {
        const double gc=.39;
        double rate[5]={.4,.28,.2,.14,.08};
        double ratio[5]={8.,1.,.12,1.,2.};
        for(int word=0;word<1024;++word) {
            unsigned char obs[5];
            for(int j=0;j<5;++j) obs[j]=(word>>(2*j))&3;
            double clean=0,total=0;
            for(int src=0;src<1024;++src) {
                double prob=1;
                for(int j=0;j<5;++j) {
                    const int b=(src>>(2*j))&3;
                    const double pi=(b==1||b==2?gc:1-gc)/2;
                    prob*=j ? (1-rho)*pi+rho*(((src>>(2*j-2))&3)==b) : pi;
                    const double d=b==1?rate[j]:b==2?rate[4-j]:0;
                    if(obs[j]==b) prob*=1-d;
                    else if((b==1 && obs[j]==3)||(b==2 && obs[j]==0)) prob*=d*ratio[j];
                    else { prob=0; break; }
                }
                total+=prob;
                if(src==word) clean=prob;
            }
            auto paths=forward(obs,5,gc,rate,rho,ratio);
            check(std::abs(paths.intact-32*clean)<1e-12);
            check(std::abs(paths.total-32*total)<1e-12);
        }
    }
    std::array<unsigned char,300> tail{};
    std::array<double,300> rates{};
    for(int j=0;j<300;++j) rates[j]=.65*std::exp(-j/8.);
    for(int b=0;b<4;++b) {
        for(int j=0;j<300;++j) tail[j]=(j+b)%4;
        for(double gc:{.15,.85}) {
            auto a=forward(tail.data(),300,gc,rates.data(),.25,nullptr);
            check(a.intact>0 && a.total>=a.intact && std::isfinite(a.total));
        }
    }
    std::cout<<"PASS 3072 forward enumerations and 300-base boundary cases\n";

    // Ordinary compact blocks, overflow offsets, saturated skips and boundaries.
    Directory dir(96);
    std::array<unsigned,96> sizes{};
    for(U i=0;i<96;++i) {
        sizes[i]=i<32?1:(i<64?10:0);
        if(i==63||i==95) sizes[i]=128;
        if(i==64||i==94) sizes[i]=129;
        for(U j=0;j<sizes[i];++j) dir.count(i);
    }
    std::vector<U> ix(dir.layout());
    for(U i=0;i<96;++i) for(U j=0;j<sizes[i];++j)
        check(dir.insert(i,i,ix)==(sizes[i]<=128));
    U offset=0;
    for(U i=0;i<96;++i) {
        auto [lo,hi]=dir.range(i);
        check(lo==offset);
        offset+=sizes[i]<=128?sizes[i]:0;
        check(hi==offset);
        for(U j=lo;j<hi;++j) check(ix[j]==i);
    }

    std::string target="TAAAAAACGTTGCAAGGTCTACGTGCTACTTAGACGTACCTAGCAT";
    auto one="ACGTTGAC"+std::string("C")+target.substr(1);
    auto two="G"+one;
    auto disagree=one;
    disagree[8]='T';
    Fit fit;
    fit.resolved=true;
    fit.grid.emplace_back(.37,.45,4.);
    fit.weights.push_back(1.);
    // With no controls the beta-smoothed prior gives one expected
    // discordance per 100 comparisons in each direction.
    Evidence prior;
    Store empty;
    prior.fit(empty,fit,nullptr);
    check(std::abs(prior.bf[5][0]-99.)<1e-10);
    check(prior.bf[1][1]>prior.bf[5][1] && prior.bf[5][1]>prior.bf[20][1]);
    // Two control transitions, one concordant G, one conflict excluded.
    Store db0;
    db0.append(encode("TAGGAA"+target.substr(6)));
    std::atomic<U> summary[2]{};
    vote(summary[0],(2u<<2)|(2u<<6),3);
    vote(summary[0],(2u<<2)|(2u<<6)|(2u<<8),8);
    Evidence observed;
    observed.fit(db0,fit,summary);
    check(observed.a==2 && observed.g==2);
    check(std::abs(observed.ag-2./102)<1e-12 && std::abs(observed.ga-2./102)<1e-12);
    check(observed.bf[1][0]<prior.bf[1][0]);
    std::atomic<U> reverse{0};
    vote(reverse,(2u<<2)|(2u<<6)|(2u<<8),8);
    vote(reverse,(2u<<2)|(2u<<6),3);
    check(((reverse.load()>>12)&511)==8 && ((summary[0].load()>>12)&511)==8);

    auto run=[&](std::vector<Row> v) {
        Store db;
        for(auto& r:v) db.append(r);
        std::unique_ptr<std::atomic<U>[]> a(new std::atomic<U>[2*v.size()]);
        std::unique_ptr<std::atomic<U>[]> b(new std::atomic<U>[2*v.size()]);
        for(U i=0;i<2*v.size();++i) {a[i]=0;b[i]=0;}
        collect(db,a.get(),1);
        collect(db,b.get(),4);
        Evidence e1,e2; e1.fit(db,fit,a.get()); e2.fit(db,fit,b.get());
        for(U i=0;i<v.size();++i) {
            Score x=score(db,i,fit,a.get(),e1),y=score(db,i,fit,b.get(),e2);
            check(x.ranked==y.ranked && x.support==y.support);
        }
        return score(db,0,fit,a.get(),e1);
    };
    auto x=run({encode(target)});
    // At one-base offset, require at least 23 exact positions beyond
    // the six terminal bases. Co-starting copies must never support a site.
    auto shortTarget=target.substr(0,30);
    auto nearC="GC"+shortTarget.substr(1,28);
    auto nearT="GT"+shortTarget.substr(1,28);
    auto shortBase=run({encode(shortTarget)});
    auto positive=run({encode(shortTarget),encode(nearC)});
    auto negative=run({encode(shortTarget),encode(nearT)});
    check(positive.support==1 && positive.ranked>shortBase.base);
    check(negative.support==1 && negative.ranked<shortBase.base);
    check(run({encode(shortTarget),encode(shortTarget)}).support==0);
    check(run({encode(shortTarget),encode(nearC),encode(nearT)}).support==0);
    check(run({encode(shortTarget),encode(nearC),encode(nearC)}).ranked==positive.ranked);
    check(run({encode(shortTarget),rev(encode(nearC))}).ranked==positive.ranked);
    auto mismatch=nearC;
    mismatch.back()=mismatch.back()=='A'?'G':'A';
    check(run({encode(shortTarget),encode(mismatch)}).support==0);
    auto offset2="G"+nearC;
    check(run({encode(shortTarget),encode(offset2.substr(0,30))}).support==0);
    check(run({encode(shortTarget),encode(offset2)}).support==1);
    check(run({encode(shortTarget),encode(nearT),encode(offset2)}).support==0);
    check(x.support==0 && x.ranked==x.base);
    // A witness extending five bases past the opposite end also covers two terminal As.
    check(run({encode(target),encode(one+"AGCTA")}).support==3);
    auto y=run({encode(target),encode(one)});
    auto z=run({encode(target),encode(one),encode(one)});
    check(y.support==1 && y.ranked>x.ranked && y.ranked==z.ranked);
    auto w=run({rev(encode(target)),encode(one),rev(encode(two))});
    check(w.support==1 && std::abs(w.ranked-y.ranked)<1e-12);
    check(run({encode(target),encode(one),encode(disagree)}).support==0);
    check(run({encode(target),encode(one.substr(0,34))}).support==0);
    check(run({encode(target),encode(one.substr(0,35))}).support==1);
    std::vector<Row> stress{encode(target),encode(one)};
    for(int i=0;i<3200;++i) stress.push_back(i%2?rev(encode(two)):encode(one));
    check(run(stress).ranked==w.ranked);
    stress.assign(31,encode(target)); stress.push_back(encode(one));
    check(run(stress).support==0);
    Store db;
    Row longest(300);
    for(int j=0;j<300;++j) longest[j]=j%4;
    for(int i=0;i<15000;++i) db.append(longest);
    for(U q=0;q<30000;q+=83) for(int j=0;j<300;++j)
        check(db.get(q)[j]==j%4);
    std::cout<<"PASS packed boundaries, reverse, duplicated offsets, conflicts, cap, thread equivalence and fallback\n";
}
