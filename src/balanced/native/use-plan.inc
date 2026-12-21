     for(uint32_t id:it->second){
      auto& plan=plans[id];auto& rgroup=groups[plan.first_group];
      const auto i=rgroup.pos;auto& context=*rgroup.masked;
      if(s.size()!=context.size()||s[i]!=plan.base||s.compare(0,i,context,0,i)||s.compare(i+1,View::npos,context,i+1,View::npos))continue;
      for(auto item:plan.positions){unsigned bit=item.pos;if(valid[r.word+bit/32]&(uint32_t(1)<<(bit%32)))++votes[w][item.group][item.allele];}
      break;
     }
