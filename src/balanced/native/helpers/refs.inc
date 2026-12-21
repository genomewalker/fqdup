 auto wanted=[&](uint64_t a,uint64_t b){auto h=bucket(a,b);return (filter[h&4095]&(uint64_t(1)<<(h>>58)))!=0;};
 auto focal=lengths.begin();
 std::array<std::array<uint64_t,6>,512> block;
 while(in){
  in.read(reinterpret_cast<char*>(block.data()),sizeof block);auto n=in.gcount();check(n%48==0,"refs alignment");
  for(size_t j=0;j<size_t(n)/48;++j){
   auto& rec=block[j];Off target{rec[4],rec[5]};
   while(focal!=lengths.end()&&focal->first<target)++focal;
   if(focal!=lengths.end()&&focal->first==target)self[target]={rec[2],rec[3]};
   if(!wanted(rec[0],rec[1]))continue;
   auto it=fam.find({rec[0],rec[1]});if(it!=fam.end())it->second.raw.emplace_back(rec[2],rec[3]);
  }
 }
 check(in.eof()&&!in.bad(),"refs read");
 refs=now();compact_anchor::read(out+"anchors.packed",[&](const AnchorRow& a){auto h=bucket(a.k1,a.k2);if(!(filter[h&4095]&(uint64_t(1)<<(h>>58))))return;auto it=fam.find({a.k1,a.k2});if(it!=fam.end())it->second.raw.emplace_back(a.raw1,a.raw2);});
