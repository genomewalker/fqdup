    valid.resize(b.word_count);fetch(fileno(masks),valid.data(),b.word_count*sizeof(uint32_t),b.words*sizeof(uint32_t));
    // First repair eligibility for sites where the initial consensus was later edited.
    auto patch=lower_bound(corrections.begin(),corrections.end(),make_pair(b.output,char(0)),[](auto x,auto y){return x.first<y.first;});
    for(;patch!=corrections.end()&&patch->first<b.output+b.output_size;++patch){
     size_t local=patch->first-b.output;
     auto it=upper_bound(rows.begin(),rows.end(),local,[](auto site,const auto& r){return site<r.seq;});
     if(it==rows.begin())continue;auto r=*--it;size_t i=local-r.seq;
     if(i<r.length&&calls[local]!=patch->second)valid[r.word+i/32]&=~(uint32_t(1)<<(i%32));
    }
    // A raw agreeing pair that differed from initial consensus has an explicit allele.
    for(const auto& e:b.overrides){auto r=rows[e.row];auto bit=uint32_t(1)<<(e.pos%32);auto& w=valid[r.word+e.pos/32];
     if(calls[r.seq+e.pos]==e.observed)w|=bit;else w&=~bit;}
