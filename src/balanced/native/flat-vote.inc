     const auto plan=plans[id];auto add=[&](uint32_t group){auto pos=groups[group].pos;
      if(valid[r.word+pos/32]&(uint32_t(1)<<(pos%32)))++votes[w][group][plan.allele];};
     add(plan.first_group);for(auto edge=plan.extra;edge!=absent;edge=extra[edge].next)add(extra[edge].group);
