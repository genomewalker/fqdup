 struct SiteGroup{unsigned site;int code;unsigned number;vector<unsigned> queries;};
 unordered_map<string,vector<SiteGroup>,Hash,equal_to<>> grouped;
 unsigned groupCount=0;
 for(auto&entry:keys){
  map<pair<unsigned,int>,vector<unsigned>> sites;
  for(unsigned i:entry.second)sites[{qs[i].j,qs[i].code}].push_back(i);
  auto&out=grouped[entry.first];for(auto&item:sites)out.push_back({item.first.first,item.first.second,groupCount++,move(item.second)});
 }
