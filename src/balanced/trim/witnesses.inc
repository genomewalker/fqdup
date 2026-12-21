// Index each exact paired word once. Store a group label and a collision
// chain for each of the four windows. Label -1 means absent or saturated.
struct Group {
    int head=-1, next=-1;
};
using Groups=array<vector<Group>,4>;
struct Bucket {
    uint64_t word;
    int head=-1;
    unsigned count=0;
};
bool anchor_key(const Mate (&mates)[2],int w,uint64_t& word){
    const size_t end=(w+1)*16;
    if(mates[0].a||mates[1].a||mates[0].s.size()<end||mates[1].s.size()<end)return false;
    // Two bit planes per paired 16-mer, a permutation of the original
    // packed key. Full equality is still checked after the hash lookup.
    auto a=_mm_loadu_si128(reinterpret_cast<const __m128i*>(mates[0].s.data()+w*16));
    auto b=_mm_loadu_si128(reinterpret_cast<const __m128i*>(mates[1].s.data()+w*16));
    auto bases=_mm256_inserti128_si256(_mm256_castsi128_si256(a),b,1);
    if(_mm256_movemask_epi8(_mm256_cmpeq_epi8(bases,_mm256_set1_epi8('N'))))return false;
    const uint32_t low=_mm256_movemask_epi8(_mm256_slli_epi16(bases,6));
    const uint32_t high=_mm256_movemask_epi8(_mm256_slli_epi16(bases,5));
    word=(uint64_t(high)<<32)|low;
    return true;
}
Groups index_anchors(const vector<Entry>& data){
    const size_t n=data.size();
    Groups groups;
    size_t capacity=8;
    while(capacity<2*n)capacity*=2;
    // Allocate and write each window separately so workers own their cache
    // lines. The bucket table is scratch space and is released before fitting.
    Pool pool;
    atomic<int> window{0};
    pool.run(4,[&]{
        const int w=window.fetch_add(1,memory_order_relaxed);
        auto& group=groups[w];
        group.resize(n);
        vector<Bucket> table(capacity);
        for(size_t i=0;i<n;++i){
            auto& mates=data[i].row.read;
            uint64_t word;
            if(!anchor_key(mates,w,word))continue;
            uint64_t h=word^(word>>33);
            h*=0xff51afd7ed558ccdULL;
            size_t pos=(h^(h>>33))&(capacity-1);
            while(table[pos].count&&table[pos].word!=word)pos=(pos+1)&(capacity-1);
            auto& bucket=table[pos];
            group[i].next=bucket.head;
            bucket.word=word;bucket.head=int(i);++bucket.count;
        }
        for(const auto& bucket:table)if(bucket.count>=2&&bucket.count<=64){
            for(int i=bucket.head;i>=0;i=group[i].next)group[i].head=bucket.head;
        }
    });
    return groups;
}
struct Match {int row;unsigned mask;};
// Each witness is visited only in the first shared window. Two windows
// must remain after excluding the window containing the scored position.
template<class Lookup>
void witnesses(const Lookup& index,int row,vector<Match>& links){
    links.clear();

    for(int w=0;w<3;++w){
        int head=index[w][row].head;
        for(int i=head;i>=0;i=index[w][i].next){
            if(i==row)continue;
            unsigned mask=0;
            for(int k=0;k<4;++k)if(index[k][row].head>=0&&index[k][row].head==index[k][i].head)mask|=1u<<k;
            if(__builtin_popcount(mask)>=2&&__builtin_ctz(mask)==w)links.push_back({i,mask});
        }
    }
}
void votes(const vector<Entry>& data,const vector<Match>& links,const Mate& m,int j,vector<unsigned char>& obs){
    obs.assign(m.s.size(),0);
    if(links.empty())return;
    for(int p=m.l;p<int(m.s.size());++p){
        unsigned omit=p<64?1u<<(p/16):0;
        int agree=0,best=0,other=0;
        for(auto [k,bits]:links){
            const auto& d=data[k].row.read[j];
            if(__builtin_popcount(bits&~omit)<2 || p>=int(d.s.size()) || d.s[p]=='N')continue;
            int q=d.qual(p);
            if(d.s[p]!=m.s[p])other=max(other,q);
            else {best=max(best,q);agree+=q>=20;}
        }
        obs[p]=other>=20 ? 5 : other>=10 ? 4 : agree>1 ? 3 : best>=20 ? 2 : best>=10 ? 1 : 0;
    }
}
