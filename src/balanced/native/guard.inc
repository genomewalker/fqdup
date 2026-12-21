size_t prefix_donors(const Tables& tables,size_t ordinal,const FamilyBatch::Row& focal,
                     array<DonorLocation,32>& refs){
 uint32_t key=FamilyBatch::prefix(focal.key);
 unsigned hash=FamilyBatch::fingerprint(key)&1023;
 size_t last=ordinal/chunk,first=(ordinal>8192?ordinal-8192:0)/chunk;
 size_t count=0;
 for(size_t batch=first;batch<=last;++batch){
  const auto& b=*tables[batch%tables.size()];
  const auto& index=b.prefix_index();
  for(auto j=index.heads[hash];j!=no_row;j=index.next[j]){
   size_t prior=batch*chunk+j;
   if(prior>=ordinal||ordinal-prior>8192||FamilyBatch::prefix(b.rows[j].key)!=key)continue;
   if(count==refs.size())return refs.size()+1;
   refs[count++]=b.location(b.rows[j]);
  }
 }
 return count;
}
struct ConflictSite { size_t pos; char alternative; };
bool corroborated_rescue(const Tables& tables,size_t ordinal,const FamilyBatch::Row& focal,
                         const int* fd,View id,View consensus,bool long_insert,
                         const vector<ConflictSite>& sites){
 if(sites.empty())return true;
 if(!focal.active)return !long_insert;
 array<DonorLocation,32> refs;
 size_t count=prefix_donors(tables,ordinal,focal,refs);
 if(count>refs.size())return false;
 if(!count)return !long_insert;
 array<vector<SavedDonor>,2> reads;
 for(unsigned m=0;m<2;++m)if(!load_family(reads[m],count,refs.data(),m+1,fd[m],id))return false;
 auto support=[&](string word){
  string rc(word.rbegin(),word.rend());
  for(char& c:rc)c=c=='A'?'T':c=='T'?'A':c=='C'?'G':'C';
  for(const auto& mate:reads)for(const auto& entry:mate)for(auto motif:{View(word),View(rc)}){
   auto& rec=entry.rec;
   for(auto i=locate_bytes(rec.seq,motif);i!=View::npos;i=locate_bytes(rec.seq,motif,i+1)){
    if(all_of(rec.qual.begin()+i,rec.qual.begin()+i+25,[](char q){return q>=63;}))return true;
   }
  }
  return false;
 };
 for(auto site:sites){
  if(site.pos<12||site.pos+12>=consensus.size()){if(long_insert)return false;continue;}
  string word(consensus.substr(site.pos-12,25));
  if(support(word))continue;
  if(long_insert)return false;
  word[12]=site.alternative;if(support(word))return false;
 }
 return true;
}

size_t dual_anchor_donors(const Tables& tables,size_t ordinal,const FamilyBatch::Row& focal,
                          array<DonorLocation,32>& refs,bool lookahead=false,bool* future_match=nullptr){
 size_t count=0,current=ordinal/chunk,oldest=(ordinal>8192?ordinal-8192:0)/chunk;
 const auto primary=FamilyBatch::prefix(focal.key),interior=FamilyBatch::interior(focal.key);
 for(size_t batch=oldest;batch<=current+(lookahead?Tables::lookahead:0);++batch){
  const auto& table=batch<=current?tables[batch%tables.size()]:tables.future[batch-current-1];
  if(!table)break;
  const auto& b=*table;const auto& idx=b.prefix_index();
  for(bool second:{false,true}){
   auto hash=FamilyBatch::fingerprint(second?interior:primary)&1023;
   auto& heads=second?idx.second_heads:idx.heads;auto& next=second?idx.second_next:idx.next;
   for(auto j=heads[hash];j!=no_row;j=next[j]){
    size_t prior=batch*chunk+j;
    if(prior==ordinal||(prior<ordinal&&ordinal-prior>8192)||(prior>ordinal&&prior-ordinal>8192))continue;
    auto& row=b.rows[j];bool first_match=FamilyBatch::prefix(row.key)==primary;
    if(second?(first_match||FamilyBatch::interior(row.key)!=interior):!first_match)continue;
    if(count==refs.size())return count+1;
    if(future_match&&batch>current)*future_match=true;
    refs[count++]=b.location(row);
   }
  }
 }
 return count;
}
struct PendingMateSite{int mate;size_t pos;uint64_t donor;string word;char alt;};
thread_local vector<PendingMateSite> pending_mate_sites;
void retained_prefix_correct(const Tables& tables,size_t ordinal,const FamilyBatch::Row& focal,
                             string& output,size_t start,int mate,const Record& src,size_t len,int fd){
 if(!focal.active||len<25)return;
 auto eligible=[&](size_t i){
  return src.qual[i]>=33 && src.qual[i]<63 && output[start+i]==src.seq[i] &&
         View("ACGT").find(src.seq[i])!=View::npos;
 };
 size_t first=0;
 while(first<len&&!eligible(first))++first;
 if(first>=len)return;
 array<DonorLocation,32> refs;size_t count=dual_anchor_donors(tables,ordinal,focal,refs);
 if(!count||count>refs.size())return;
 vector<SavedDonor> donors;
 if(!load_family(donors,count,refs.data(),mate,fd,src.id))return;
 for(size_t i=first;i<len;++i){
  if(!eligible(i))continue;
  size_t begin=i<12?0:std::min(i-12,len-25);
  size_t end=begin+25;auto left=src.seq.substr(begin,i-begin),right=src.seq.substr(i+1,end-i-1);
  if(left.find_first_not_of("ACGT")!=View::npos||right.find_first_not_of("ACGT")!=View::npos)continue;
  char alt=0;size_t agree=0;uint32_t common_differences=~uint32_t(0),reliable=~uint32_t(0);View first_context,first_id;
  for(const auto& item:donors){
   auto& rec=item.rec;
   if(end>rec.seq.size()||rec.qual[i]<63)continue;
   uint32_t mismatch_positions=0;
   if(rec.seq.substr(begin,i-begin)!=left||rec.seq.substr(i+1,end-i-1)!=right){
    unsigned differences=0;
    for(size_t j=begin;j<end;j++){
     if(j==i||rec.seq[j]==src.seq[j])continue;
     if(View("ACGT").find(rec.seq[j])==View::npos||std::min(rec.qual[j],src.qual[j])>=53){differences=3;break;}
     mismatch_positions|=uint32_t(1)<<(j-begin);
     if(++differences>2)break;
    }
    if(differences>2)continue;
   }
   char b=rec.seq[i];if(View("ACGT").find(b)==View::npos)continue;
   if(b==src.seq[i]||(alt&&alt!=b)){agree=0;break;}alt=b;
   if(!agree){first_context=rec.seq.substr(begin,25);first_id=rec.id;}
   ++agree;common_differences&=mismatch_positions;
   for(uint32_t bits=common_differences&reliable;bits;bits&=bits-1){
    size_t off=__builtin_ctz(bits),j=begin+off;
    if(rec.qual[j]<63||src.qual[j]>=53||rec.seq[j]!=first_context[off])reliable&=~(uint32_t(1)<<off);
   }
  }
  if((i<12||i+12>=len)&&((src.seq[i]=='T'&&alt=='C')||(src.seq[i]=='A'&&alt=='G')))continue;
  const bool moderate=src.qual[i]>=43 && src.qual[i]<=52;
  if((agree==1 || (!moderate && agree>1)) && !common_differences && i>=12 && i+12<len &&
      !((i<25||i+25>=len)&&((src.seq[i]=='T'&&alt=='C')||(src.seq[i]=='A'&&alt=='G')))){
    pending_mate_sites.push_back({mate,i,hash<View>{}(first_id),string(src.seq.substr(i-12,25)),alt});
  }
  if(moderate&&agree>=2&&!(common_differences&~reliable))output[start+i]=alt;
 }
}
