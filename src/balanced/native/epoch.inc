struct SupportCount{
 unsigned flags=0;uint64_t first_alternate=0;
 void add(unsigned bit,uint64_t id){
  if(bit==2){if(!(flags&2))first_alternate=id;else if(first_alternate!=id)flags|=4;}
  flags|=bit;
 }
 void combine(const SupportCount& other){
  if(other.flags&2)add(2,other.first_alternate);
  flags|=other.flags;
 }
};
struct Ticket{
 uint64_t id,offset;
 array<string,2> allele;
 unsigned required_bit=2;SupportCount evidence;
 unsigned slot=0;uint64_t family_donor=0;size_t read_start=0;bool write_merged=false;bool member_wing=false;unsigned char called_index=12;
};
inline uint32_t usable_duplex_starts(uint64_t mask){
 mask&=mask>>1;mask&=mask>>2;mask&=mask>>4;mask&=mask>>8;mask&=mask>>9;
 return uint32_t(mask);
}
struct DuplexDonor{uint32_t end,quality_offset;uint64_t id;};
struct DeferredMate {uint16_t index,length;unsigned mate;size_t offset;uint32_t first_exclusion;uint16_t exclusions;uint16_t merged_length=0,merged_overlap=0;};
#include "anchor.hpp"
#include "capture-anchor.inc"
static FILE* vote_dirty;
struct EvidenceBlock{
 vector<Protection> pm;vector<uint64_t> early;vector<array<uint64_t,3>> other;
 Preview preview;
 vector<array<uint64_t,9>> exceptional;vector<array<uint64_t,2>> vote_refs,extra_refs;vector<array<uint64_t,6>> unmerged_refs; vector<AnchorRow> anchors,exceptions;
 uint32_t last_sequence=0; // Block-relative start of the most recent direct merge.
 shared_ptr<const FamilyBatch> family;
 vector<DeferredMate> deferred;
 vector<uint16_t> excluded;
 vector<uint64_t> sequence;
 vector<uint32_t> quality;
 vector<DuplexDonor> donors;
 vector<Ticket> tickets;
 void finish_direct(const Record& x,size_t n,size_t seq_start,size_t q_start){
  bool all_high=true,usable=false;
  for(size_t k=0;k<quality.size()-q_start;++k){
   const auto low=quality[q_start+k];
   const uint32_t required=uint32_t((uint64_t(1)<<std::min(n-k*32,size_t(32)))-1);
   all_high&=low==required;
   if(!usable){
    const uint64_t high=q_start+k+1<quality.size()?quality[q_start+k+1]:0;
    usable=usable_duplex_starts(uint64_t(low)|(high<<32))!=0;
   }
  }
  if(!usable){sequence.resize(seq_start);quality.resize(q_start);return;}
  if(q_start>=UINT32_MAX)fail("duplex block size");
  if(all_high)quality.resize(q_start);
  donors.push_back({uint32_t(n),all_high?UINT32_MAX:uint32_t(q_start),hash<View>{}(x.id)});
 }
 void pad(){sequence.push_back(0);quality.push_back(0);}

};
thread_local EvidenceBlock* local_evidence=nullptr;
inline char flip(char b){switch(b){case 'A':return 'T';case 'C':return 'G';case 'G':return 'C';case 'T':return 'A';default:return 'N';}}
void capture_ties(const Record& x,const Record& y,View seq,View qual,size_t offset,View adapter2){
 size_t n=seq.size();
 if(n<25||x.seq.size()<n+8||y.seq.size()<n+8||x.seq.substr(n,8)!="AGATCGGA"||y.seq.substr(n,8)!=adapter2.substr(0,8))return;
 bool anchored=false;
 for(size_t i=12;i+12<n;i++){
  if(qual[i]>43||x.qual[i]<43)continue;size_t j=n-1-i;
  if(y.qual[j]<43)continue;
  char u=x.seq[i],v=flip(y.seq[j]),old=seq[i];
  if(u==v||View("ACGT").find(u)==View::npos||v=='N'||(old!=u&&old!=v))continue;
  char alt=old==u?v:u;
  if((i<25&&old=='T'&&alt=='C')||(j<25&&old=='A'&&alt=='G'))continue;
  View word=seq.substr(i-12,25);if(word.find_first_not_of("ACGT")!=View::npos)continue;
  if(!anchored){
   unsigned run=0;for(size_t k=0;k<n;k++){char b=flip(y.seq[n-1-k]);run=b!='N'&&x.seq[k]==b?run+1:0;if(run==16){anchored=true;break;}}
   if(!anchored)return;
  }
  Ticket query{hash<View>{}(x.id),offset+i,{string(word),string(word)}};
  query.required_bit=x.qual[i]==y.qual[j]?2:4;query.allele[1][12]=alt;local_evidence->tickets.push_back(move(query));
 }
}
struct DuplexEpoch{
 using Epoch=vector<EvidenceBlock>;
 struct Pattern{size_t ticket;unsigned flag;uint64_t word;};
 Epoch previous,middle,current;
 struct Correction{unsigned slot;uint64_t offset;char value;bool member_wing;};
 vector<Correction> corrections;
 array<uint64_t,5> emitted_bytes{};
 static unsigned dna(char b){return b=='A'?0:b=='C'?1:b=='G'?2:3;}
 static uint64_t encode(View seq){uint64_t k=0;for(size_t i=0;i<seq.size();i++)k|=uint64_t(dna(seq[i]))<<(2*i);return k;}
 static void scan(Epoch& donors,Epoch& left,Epoch& right){
  if(donors.empty())return;
  vector<Ticket*> tickets;
  for(auto ep:{&left,&donors,&right})for(auto& block:*ep)for(auto& t:block.tickets)tickets.push_back(&t);
  if(tickets.empty())return;
  vector<vector<Pattern>> patterns;vector<uint16_t> lookup(65536,0);
  for(size_t i=0;i<tickets.size();++i)for(unsigned allele=0;allele<2;allele++){
   string word=tickets[i]->allele[allele];
   for(unsigned dir=0;dir<2;dir++){
    if(dir){reverse(word.begin(),word.end());for(char& b:word)b=flip(b);}
    uint64_t bits=encode(word);auto &bucket=lookup[uint16_t(bits)];if(!bucket){patterns.emplace_back();if(patterns.size()>65535)fail("too many duplex query seeds");bucket=uint16_t(patterns.size());}
    patterns[bucket-1].push_back({i,1u<<allele,bits});
   }
  }
  array<vector<SupportCount>,4> observed;
  auto visit=[&](size_t worker){
   auto& hits=observed[worker];hits.resize(tickets.size());
   for(size_t bi=worker;bi<donors.size();bi+=observed.size()){
    const auto& block=donors[bi];size_t limb=0;
    for(const auto& d:block.donors){
     size_t n=d.end;
     auto seq=reinterpret_cast<const unsigned char*>(block.sequence.data()+limb);
     for(size_t base=0;base+25<=n;base+=32){
      size_t available=std::min(size_t(32),n-base-24);
      uint32_t starts=uint32_t((uint64_t(1)<<available)-1);
      if(d.quality_offset!=UINT32_MAX){
       const size_t idx=size_t(d.quality_offset)+base/32;
       const uint64_t mask=uint64_t(block.quality[idx])|(uint64_t(block.quality[idx+1])<<32);
       starts&=usable_duplex_starts(mask);
      }
      while(starts){
       size_t p=base+__builtin_ctz(starts);starts&=starts-1;
      uint64_t word;memcpy(&word,seq+(p>>2),8);word>>=2*(p&3);
      unsigned bucket=lookup[uint16_t(word)];if(!bucket)continue;
      word&=(uint64_t(1)<<50)-1;
      for(const auto& pat:patterns[bucket-1])if(!(hits[pat.ticket].flags&(pat.flag==1?1:tickets[pat.ticket]->required_bit))&&
          tickets[pat.ticket]->id!=d.id && word==pat.word &&
          (!tickets[pat.ticket]->slot ||
           (tickets[pat.ticket]->family_donor!=d.id &&
            (pat.flag==1 || (tickets[pat.ticket]->read_start!=p && tickets[pat.ticket]->read_start!=n-p-25)))))hits[pat.ticket].add(pat.flag,d.id);
     }
     }
     limb+=(n+31)/32;
    }
   }
  };
  array<thread,3> pool;
  for(size_t i=1;i<4;i++)pool[i-1]=thread(visit,i);
  visit(0);for(auto& t:pool)t.join();
  for(size_t i=0;i<tickets.size();i++)for(const auto& bits:observed)tickets[i]->evidence.combine(bits[i]);
 }
 void finalize(Epoch& epoch){
  for(const auto& block:epoch)for(const auto& t:block.tickets)if(!(t.evidence.flags&1)&&(t.evidence.flags&t.required_bit)){
   char allele=t.allele[1][t.called_index];
   if(t.write_merged&&t.slot==3)allele="TGCA"[View("ACGT").find(allele)];
   corrections.push_back({t.write_merged?0u:t.slot,t.offset,allele,t.member_wing});
  }
  epoch.clear();
 }
 void advance(){
  scan(middle,previous,current);finalize(previous);
  // Only the tickets of a scanned donor epoch need to survive one more epoch.
  for(auto& b:middle){vector<uint64_t>().swap(b.sequence);vector<uint32_t>().swap(b.quality);vector<DuplexDonor>().swap(b.donors);}
  previous.swap(middle);middle.swap(current);
 }
 void accept(EvidenceBlock&& block,const array<size_t,5>& bytes){
  block.pad();for(auto& t:block.tickets)t.offset+=emitted_bytes[t.write_merged?0:t.slot];
  for(size_t i=0;i<bytes.size();++i)emitted_bytes[i]+=bytes[i];current.push_back(move(block));if(current.size()==32)advance();
 }
 void finish(const array<FILE*,5>& files){
  if(!current.empty())advance();
  advance();finalize(previous);
  for(auto out:files)if(out&&fflush(out))fail("flush before duplex corrections");
  for(auto [slot,offset,value,member_wing]:corrections){
   auto out=files.at(slot);if(!out)fail("invalid correction stream");
   if(slot==2||slot==3){uint64_t row[2]={uint64_t(slot),offset};if(fwrite(row,sizeof row,1,vote_dirty)!=1)fail("dirty write");}
   ssize_t written;do{written=pwrite(fileno(out),&value,1,off_t(offset));}while(written<0&&errno==EINTR);
   if(written!=1)fail("duplex correction write");
  }
 }
};
