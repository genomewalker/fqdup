// Restore supported suffixes only after the parent has fixed all merge and
// withdrawal decisions. Charge every base. A later strong observation can
// justify an intermediate prefix, but never override a hard evidence failure.
#include "model.inc"
static uint16_t terminal_suffix(const Read& x, unsigned m, int start,
                                const std::vector<Column>& cols) {
    constexpr unsigned end_budget=10000, mean_budget=500; // millionths
    unsigned risk=0;
    int n=int(x.s.size()), last=start;
    for(int i=start;i<n;++i){
        unsigned b=base(x.s[i]),q=x.qual(i);
        if(b>=4 || q>=94 || trained_quality[q]<0)break;
        const unsigned bit=1u<<b;
        const auto& c=cols[i];
        if((c.live|c.high)&~bit)break;
        // The second order statistic excludes a focal call tied for best.
        const unsigned other=c.peak[b]>q ? c.peak[b] : c.second[b];
        if(other<10)break;
        const unsigned many=((q>=20?c.third:c.twice)&bit)!=0;
        const unsigned level=other<20 ? 0 : 1+many;
        unsigned near=0;
        for(int p=i-4;p<std::min(n,i+5);++p)
            near+=p!=i && (x.s[p]=='N'||x.qual(p)<20);
        unsigned bin=unsigned(i*16/n);
        unsigned key=((((unsigned(trained_quality[q])*3+level)*9+near)*2+m)*16+bin)*2+(x.s[i]=='T');
        risk+=terminal_cost[key];
        if(risk>end_budget)break;
        if(risk<=mean_budget*unsigned(i+1-start))last=i+1;
    }
    return uint16_t(last);
}
