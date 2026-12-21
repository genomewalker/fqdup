struct Anchor {
    uint64_t word;
    int row;
    bool operator<(const Anchor&b) const{return word<b.word;}
};
void support(vector<Row>&data){
    using Links=vector<pair<int,unsigned>>;
    vector<Links> links(data.size());
    for(auto &r:data)for(auto &m:r.read)m.evidence.resize(m.s.size());
    for(int w=0;w<4;w++){
        vector<Anchor> items;
        for(int i=0;i<int(data.size());i++){
            bool ok=true;uint64_t k=0;
            for(auto &m:data[i].read) {
                if(m.a || m.s.size()<size_t(16*(w+1))){ok=false;break;}
                for(int p=16*w;p<16*(w+1);p++){auto c=m.s[p];if(c=='N')ok=false;k=(k<<2)|((c>>1)&3);}
            }
            if(ok)items.push_back({k,i});
        }
        sort(items.begin(),items.end());
        for(size_t a=0,b;a<items.size();a=b){
            for(b=a+1;b<items.size()&&items[a].word==items[b].word;++b){}
            if(b-a>64)continue;
            for(size_t l=a;l<b;l++)for(size_t h=a;h<b;h++)if(l!=h){
                auto &list=links[items[l].row];int n=items[h].row;
                auto it=find_if(list.begin(),list.end(),[&](auto &v){return v.first==n;});
                if(it==list.end())list.emplace_back(n,1u<<w);
                else it->second|=1u<<w;
            }
        }
    }
    for(size_t i=0;i<data.size();i++)for(int j:{0,1}){
        auto&m=data[i].read[j];if(links[i].empty())continue;
        for(int p=m.l;p<int(m.s.size());p++){
            unsigned omit=p<64?1u<<(p/16):0;
            int votes=0,best=0,other=0;
            for(auto [k,bits]:links[i]){
                auto &d=data[k].read[j];
                if(__builtin_popcount(bits&~omit)<2 || p>=int(d.s.size()) || d.s[p]=='N')continue;
                int q=d.qual(p);
                if(d.s[p]!=m.s[p])other=max(other,q);
                else {best=max(best,q);votes+=q>=20;}
            }
            m.evidence[p]=other>=20 ? 5 : other>=10 ? 4 : votes>1 ? 3 : best>=20 ? 2 : best>=10 ? 1 : 0;
        }
    }
}
// Re-use the original overlap likelihood veto. Restrict changes to unmerged intervals.
#include "short_join.hpp"
bool veto(const Row &r,int x,int y){
    static const short_join::Odds odds;
    auto&u=r.read[0];auto&v=r.read[1];
    if((x<=u.r&&y<=v.r)||u.a||v.a)return false;
    int a=u.s.size(),b=v.s.size();
    for(int n=max(a,b);n<x+y;n++){
        double bf=0;bool conflict=false;
        for(int i=n-b;i<a;i++){
            int j=n-1-i;char c=u.s[i],d=short_join::invert(v.s[j]);
            if(c=='N'||d=='N')continue;
            bf+=odds.both[u.qual(i)][v.qual(j)][c==d];
            if(c!=d&&i>=u.l&&i<x&&j>=v.l&&j<y&&(i>=u.r||j>=v.r))conflict=true;
        }
        if(conflict&&bf>=0)return true;
    }
    return false;
}
