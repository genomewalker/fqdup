    for(char allele:View("ACGT")){
     seq[site.pos]=allele;
     auto& bucket=lookup[digest(seq)];
     auto same=find_if(bucket.begin(),bucket.end(),[&](uint32_t id){
      const auto& pattern=plans[id];const auto& representative=groups[pattern.first_group];
      auto i=representative.pos;const auto& key=*representative.masked;
      return seq.size()==key.size()&&seq[i]==pattern.base&&!seq.compare(0,i,key,0,i)&&!seq.compare(i+1,string::npos,key,i+1,string::npos);
     });
     uint32_t id=same==bucket.end()?plans.size():*same;
     if(id==plans.size()){bucket.push_back(id);plans.push_back({site.group,allele,{}});}
     plans[id].positions.push_back({site.pos,site.group,uint32_t(View("ACGT").find(allele))});
    }}
