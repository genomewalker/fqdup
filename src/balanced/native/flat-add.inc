    for(unsigned allele=0;allele<4;++allele){seq[site.pos]="ACGT"[allele];auto& entry=index[slot_for(seq)];
     if(entry.id==absent){entry={uint32_t(uint64_t(digest(seq))>>32),uint32_t(plans.size())};plans.push_back({site.group,absent,allele});}
     else{auto& plan=plans[entry.id];extra.push_back({site.group,plan.extra});plan.extra=extra.size()-1;}
    }}
