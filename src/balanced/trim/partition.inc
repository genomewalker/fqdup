// The 64-bit words are immutable until all chains in a partition have
// been identified. No hash or fingerprint ever certifies equality.
template<class Valid,class Word,class Emit>
void partition_groups(size_t n,Valid valid,Word word,Emit emit){
    constexpr size_t bins=4096, limit=2048, width=4096;
    auto mix=[](uint64_t x){
        x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;
        x^=x>>27;x*=0x94d049bb133111ebULL;return x^(x>>31);
    };
    auto bin=[&](size_t i){return size_t(mix(word(i))&(bins-1));};
    std::array<size_t,bins+1> end{};
    for(size_t i=0;i<n;++i){
        if(valid(i))++end[bin(i)+1];
        else emit(int(i),-1,-1);
    }
    for(size_t j=1;j<=bins;++j)end[j]+=end[j-1];
    std::vector<int> order(end[bins]);
    for(size_t i=0;i<n;++i)if(valid(i))order[end[bin(i)]++]=int(i);
    std::array<int,width> head;
    std::array<int,limit> next;
    std::array<unsigned,limit> touched;
    head.fill(-1);
    size_t first=0;
    for(size_t j=0;j<bins;first=end[j++]){
        const size_t last=end[j],count=last-first;
        if(!count)continue;
        int *ids=order.data()+first;
        size_t used=0,probes=0;
        bool fallback=count>limit;
        if(!fallback)for(size_t i=0;i<count;++i){
            const auto key=word(ids[i]);
            unsigned pos=unsigned((mix(key)>>12)&(width-1));
            while(head[pos]>=0 && word(ids[head[pos]])!=key){
                if(++probes>4*count){fallback=true;break;}
                pos=(pos+1)&(width-1);
            }
            if(fallback)break;
            if(head[pos]<0)touched[used++]=pos;
            next[i]=head[pos];head[pos]=int(i);
        }
        // Bound worst-case work on skewed keys or long probe clusters.
        // Fall back before overwriting any word in this partition.
        if(fallback){
            for(size_t k=0;k<used;++k)head[touched[k]]=-1;
            std::sort(ids,ids+count,[&](int a,int b){return word(a)<word(b);});
            for(size_t l=0,r;l<count;l=r){
                for(r=l+1;r<count && word(ids[l])==word(ids[r]);++r){}
                const bool keep=r-l>=2 && r-l<=64;
                for(size_t k=l;k<r;++k)emit(ids[k],keep?ids[l]:-1,keep&&k+1<r?ids[k+1]:-1);
            }
            continue;
        }
        for(size_t k=0;k<used;++k){
            const int h=head[touched[k]];
            head[touched[k]]=-1;
            int members=0;
            for(int i=h;i>=0;i=next[i])++members;
            const bool keep=members>=2 && members<=64;
            for(int i=h;i>=0;i=next[i])
                emit(ids[i],keep?ids[h]:-1,keep&&next[i]>=0?ids[next[i]]:-1);
        }
    }
}
