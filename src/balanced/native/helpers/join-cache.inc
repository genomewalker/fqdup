 // Hot sequence/group and exact raw anchor words determine this subset.
 // Only canonical rows carry the anchor-to-allele guarantee.
 const vector<unsigned>* prequalified=nullptr;
 if(job.canonical&&it->second.size()>=4){
  auto id=it->second.front().number;
  auto& slot=joinCache[(uint64_t(id)*11400714819323198485ull+r.k1+(r.k2>>7))%joinCache.size()];
  if(slot.id!=id||slot.a!=r.k1||slot.b!=r.k2){
   slot.id=id;slot.a=r.k1;slot.b=r.k2;slot.which.clear();
   for(unsigned g=0;g<it->second.size();++g){const auto& group=it->second[g];
    unsigned j=group.site,k=r.length-1-j;
    if((j<20&&((r.k1>>(2*(19-j)))&3)!=group.code)||(k<20&&((r.k2>>(2*(19-k)))&3)!=3-group.code))continue;
    slot.which.push_back(g);
   }
  }
  prequalified=&slot.which;
 }
