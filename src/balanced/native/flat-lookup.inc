  vector<Plan> plans;vector<Extra> extra;hash<View> digest;
  size_t capacity=8;while(capacity/6<sites.size())capacity*=2;
  vector<Entry> index(capacity);
  auto slot_for=[&](View seq){
   uint64_t hash=digest(seq);size_t slot=hash&(capacity-1);uint32_t tag=uint32_t(hash>>32);
   for(;;slot=(slot+1)&(capacity-1)){auto entry=index[slot];if(entry.id==absent)return slot;
    if(entry.tag!=tag)continue;const auto& pattern=plans[entry.id];auto& r=groups[pattern.first_group];
    const unsigned i=r.pos;auto& context=*r.masked;
    if(seq.size()==context.size()&&seq[i]=="ACGT"[pattern.allele]&&!seq.compare(0,i,context,0,i)&&!seq.compare(i+1,View::npos,context,i+1,View::npos))return slot;
   }};
