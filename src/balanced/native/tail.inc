#include "packed.hpp"
struct Sink {
 FILE *pm,*pp,*px;
 static void unmerged(EvidenceBlock& e,FILE* pp,FILE* px,uint64_t base){
   for(auto& row:e.early)row+=base;
   for(auto& row:e.other)row[0]+=base;
   if(!e.early.empty()&&fwrite(e.early.data(),8,e.early.size(),pp)!=e.early.size())fail("early write");
   if(!e.other.empty()&&fwrite(e.other.data(),24,e.other.size(),px)!=e.other.size())fail("other write");
   e.early.clear();e.other.clear();
 }
 static void protect(FILE* f,vector<Protection>& v,uint64_t base){
   if(v.empty())return;
   for(auto& row:v)row.offset+=base;
   if(v.size()>fwrite(v.data(),sizeof(Protection),v.size(),f))fail("protection write");
   v.clear();
 }
 PreviewWriter preview;
 FILE *rare,*vote_refs,*extra_refs;FILE* unmerged_index=nullptr;compact_anchor::Writer anchors,exceptions;
 static constexpr size_t capacity=12,groups=4;
 // One owner for merged FASTQ, one for JSON + mates. The other two
 // consumers retain the existing preview and family journals.
 using Payload=array<string,5>;
 array<uint64_t,5> next_byte{};
 array<int,5> sink_fd{};
 void append(size_t channel,const string& data){
  auto& pos=next_byte[channel];
  if(data.size()>uint64_t(INT64_MAX)-pos)fail("output offset overflow");
  size_t used=0;
  while(used<data.size()){
   const auto n=::write(sink_fd[channel],data.data()+used,data.size()-used);
   if(n<0 && errno==EINTR)continue;
   if(n<=0)fail("stream write failed");
   used+=size_t(n);
  }
  pos+=used;
 }
 struct Slot{condition_variable reclaimed;size_t generation=0,readers=0;array<size_t,5> size{};Payload payload;EvidenceBlock evidence;
  Preview preview; vector<AnchorRow> canonical, unusual;};
 DelayedFamily delayed;PartitionedTemplates partitioned;DuplexEpoch epochs;array<Slot,capacity> slots;array<FILE*,5> files;array<thread,groups> writers;
 array<condition_variable,groups> wake;
 array<size_t,groups> waiting{};
 mutex lock;size_t submitted=0;bool closed=false;
 Sink(const string& path,const int* fd):preview(path),delayed(fd),partitioned(path,fd){
  pm=fopen((path+"/late.m").c_str(),"wbx");pp=fopen((path+"/late.p").c_str(),"wbx");px=fopen((path+"/late.x").c_str(),"wbx");if(!pm||!pp||!px)fail("protection open");
  rare=fopen((path+"/exception.refs").c_str(),"wbx");if(!rare)fail("exception open");vote_refs=fopen((path+"/vote.refs").c_str(),"wbx");extra_refs=fopen((path+"/extra.refs").c_str(),"wbx");vote_dirty=fopen((path+"/vote.dirty").c_str(),"wbx");if(!vote_refs||!extra_refs||!vote_dirty)fail("vote files");unmerged_index=fopen((path+"/unmerged.refs").c_str(),"wbx");if(!unmerged_index)fail("open unmerged refs");anchors.open(path+"/anchors.packed");exceptions.open(path+"/exception.packed");
  size_t i=0;for(auto name:{"merged.fq","outcomes.jsonl","r1.fq","r2.fq","orphan.fq"}){
   if(i==1&&!write_decisions){files[i++]=nullptr;continue;} files[i]=fopen((path+"/"+name).c_str(),"w+bx");if(!files[i++])fail("open");}
  for(size_t i=0;i<5;++i){if(!files[i]){sink_fd[i]=-1;continue;}sink_fd[i]=fileno(files[i]);if(sink_fd[i]<0)fail("output descriptor");}
  for(size_t j=0;j<capacity;j++)slots[j].generation=j;
  waiting.fill(SIZE_MAX);
  for(size_t group=0;group<groups;group++)writers[group]=thread([this,group]{
   array<uint64_t,5> member_offsets{};
   Payload local;
   const size_t first=group==2?0:1,limit=group==2?1:5;

   for(size_t order=0;;order++){
    Slot& slot=slots[order%capacity];
    {unique_lock g(lock);waiting[group]=order;wake[group].wait(g,[&]{return (closed&&order==submitted)||(slot.generation==order&&slot.readers);});if(closed&&order==submitted)return;waiting[group]=SIZE_MAX;}
    const auto bytes=slot.size;
    EvidenceBlock evidence;
    if(group==1)evidence=move(slot.evidence);
    if(group==0){
     preview.append(slot.preview,bytes[1],bytes[2],bytes[0]);
     exceptions.put(slot.unusual.data(),slot.unusual.size(),member_offsets[0]);
     anchors.put(slot.canonical.data(),slot.canonical.size(),member_offsets[0]);
     vector<AnchorRow>().swap(slot.canonical);vector<AnchorRow>().swap(slot.unusual);
     member_offsets[0]+=bytes[0];
    }
    // Each lane owns disjoint strings. Exchange with the previous batch's
    // storage. Reclaim the slot before I/O, and never touch it afterwards.
    if(group>=2)for(size_t i=first;i<limit;++i)local[i].swap(slot.payload[i]);
    bool released;{lock_guard g(lock);released=(--slot.readers==0);if(released)slot.generation+=capacity;}if(released)slot.reclaimed.notify_all();
    if(group>=2)for(size_t i=first;i<limit;++i)if(files[i])append(i,local[i]);
    if(group==1){
protect(pm,evidence.pm,member_offsets[0]);unmerged(evidence,pp,px,member_offsets[2]);for(auto& z:evidence.exceptional){if(z[2]!=UINT64_MAX){z[2]+=member_offsets[2];z[3]+=member_offsets[3];}}if(fwrite(evidence.exceptional.data(),72,evidence.exceptional.size(),rare)!=evidence.exceptional.size())fail("exception write");evidence.exceptional.clear();auto send=[&](auto& rows,FILE *f){for(auto& t:rows){t[0]+=member_offsets[2];t[1]+=member_offsets[3];}if(rows.size()!=fwrite(rows.data(),16,rows.size(),f))fail("vote refs");rows.clear();};send(evidence.vote_refs,vote_refs);send(evidence.extra_refs,extra_refs);for(auto& t:evidence.unmerged_refs){t[4]+=member_offsets[2];t[5]+=member_offsets[3];}if(!evidence.unmerged_refs.empty()&&fwrite_unlocked(evidence.unmerged_refs.data(),48,evidence.unmerged_refs.size(),unmerged_index)!=evidence.unmerged_refs.size())fail("write unmerged refs");vector<array<uint64_t,6>>().swap(evidence.unmerged_refs);for(unsigned i=0;i<5;++i)member_offsets[i]+=bytes[i];partitioned.capture(evidence,bytes);delayed.put(move(evidence),bytes,epochs);}
   }
  });
 }
 void put(size_t index,array<string,5>& data,EvidenceBlock&& evidence){
  Slot& slot=slots[index%capacity];

  {
   unique_lock g(lock);
   slot.reclaimed.wait(g,[&]{return slot.generation==index&&!slot.readers;});
   for(size_t i=0;i<5;++i)slot.size[i]=data[i].size();
   slot.canonical.swap(evidence.anchors);slot.unusual.swap(evidence.exceptions);
   slot.preview=move(evidence.preview);
   slot.evidence=move(evidence);slot.readers=groups;++submitted;
   data.swap(slot.payload);
   for(size_t g=0;g<groups;g++)if(waiting[g]==index)wake[g].notify_one();
  }



 }
 void finish(const string& path,int* input){
  {lock_guard g(lock);closed=true;}for(auto& w:wake)w.notify_one();for(auto& t:writers)t.join();
  for(size_t i=0;i<5;++i)if(files[i]&&lseek(sink_fd[i],0,SEEK_END)!=off_t(next_byte[i]))fail("stream extent");
  if(fclose(pm)||fclose(pp)||fclose(px))fail("protection close");preview.finish();if(fclose(unmerged_index))fail("close unmerged refs");if(fclose(rescues))fail("close rescue index");anchors.close();exceptions.close();if(getenv("FQ_SCREEN_PIPE")&&write(3,"A",1)!=1)fail("anchor notification");delayed.finish(epochs);epochs.finish(files);if(fclose(rare)||fclose(vote_refs)||fclose(extra_refs))fail("close vote refs");for(auto f:files)if(f&&fclose(f))fail("close");// Merged sequences and packed anchor files are closed now. The remaining
 // partition writer can only modify r1.fq, r2.fq, and vote.dirty.
  if(getenv("FQ_SCREEN_PIPE")&&write(3,"F",1)!=1)fail("merged notification");
  partitioned.finish();if(fclose(vote_dirty))fail("dirty close");
 }
};
namespace ar=adapterremoval;
int adapter_end(View seq,View adapter){
 int found=-1;
 for(size_t offset : {0u,12u}){
  auto tile=adapter.substr(offset,12);if(tile.size()!=12)continue;
  for(size_t hit=locate_bytes(seq,tile,offset);hit!=View::npos;hit=locate_bytes(seq,tile,hit+1)){
   auto start=int(hit-offset);if(found>=0&&found!=start)return -1;found=start;
  }
 }
 return found;
}
int noisy_adapter_end(View raw,View adapter){
 if(raw.size()<adapter.size())return -1;
 int result=-1;
 for(size_t block=0;block<3;block++){
  auto start=adapter.size()*block/3;
  auto word=adapter.substr(start,adapter.size()*(block+1)/3-start);
  for(auto hit=locate_bytes(raw,word,start);hit!=View::npos;hit=locate_bytes(raw,word,hit+1)){
   auto pos=hit-start;if(pos+adapter.size()>raw.size()||int(pos)==result)continue;
   unsigned errors=0;
   for(size_t j=0;j<adapter.size()&&errors<=2;j++)errors+=raw[pos+j]!=adapter[j];
   if(errors<=2){if(result>=0)return -1;result=int(pos);}
  }
 }
 return result;
}
bool second_geometry_agrees(View id,View s1,View q1,View s2,View q2,View adapter2,size_t n);
bool high_quality_tie(const ar::fastq& a,const ar::fastq& reversed_b,size_t insert){
 View left=a.sequence(),right=reversed_b.sequence();
 if(insert<=std::max(left.size(),right.size())||insert>left.size()+right.size())return false;
 size_t start=insert-right.size(),overlap=left.size()-start;
 if(left.substr(start)==right.substr(0,overlap))return false;
 for(size_t j=0;j<overlap;j++){
  char x=left[start+j],y=right[j],q=a.qualities()[start+j];
  if(x!=y && q>=53 && q==reversed_b.qualities()[j] &&
     View("ACGT").find(x)!=View::npos && View("ACGT").find(y)!=View::npos)return true;
 }
 return false;
}
bool family_confirms_geometry(const Record& x,const Record& y,View adapter2,size_t n,
                              ar::sequence_aligner& aligner,const Tables& tables,size_t ordinal,
                              const FamilyBatch::Row& focal,const int* donor_fd){
 if(!focal.active)return false;
 array<DonorLocation,32> refs;size_t count=dual_anchor_donors(tables,ordinal,focal,refs);
 if(!count||count>refs.size())return false;
 vector<SavedDonor> left,right;
 if(!load_family(left,count,refs.data(),1,donor_fd[0],x.id)||
    !load_family(right,count,refs.data(),2,donor_fd[1],x.id))return false;
 auto same_end=[](const Record& a,const Record& b){
  if(std::min(a.seq.size(),b.seq.size())<32)return false;
  unsigned diff=0;for(size_t i=0;i<32;++i)if(a.seq[i]!=b.seq[i]){
   if(++diff>4||std::min(a.qual[i],b.qual[i])>=53)return false;
  }
  return true;
 };
 bool supported=false;
 for(size_t k=0;k<count;k++){
  const auto& u=left[k].rec;const auto& v=right[k].rec;
  if(u.id!=v.id)fail("family mate identity");
  if(!same_end(x,u)||!same_end(y,v))continue;
  ar::fastq a(u.header,string(u.seq),string(u.qual)),b(v.header,string(v.seq),string(v.qual));
  b.reverse_complement();auto al=aligner.align_paired_end(a,b,2);
  if(al.type()!=ar::alignment_type::mergeable)continue;
  size_t proposed=al.insert_size(a,b);
  if(proposed<=std::max(a.length(),b.length())||proposed>a.length()+b.length())continue;
  size_t start=proposed-b.length();
  if(View(a.sequence()).substr(start)!=View(b.sequence()).substr(0,a.length()-start))continue;
  if(!second_geometry_agrees(u.id,u.seq,u.qual,v.seq,v.qual,adapter2,proposed))continue;
  if(proposed!=n)return false;
  supported=true;
 }
 return supported;
}
bool competing_long_register(const ar::fastq& a,const ar::fastq& reversed_b,size_t insert){
 View left=a.sequence(),right=reversed_b.sequence();
 const size_t total=left.size()+right.size(),longest=std::max(left.size(),right.size());
 if(insert<=longest||total<insert||total-insert<11||std::min(left.size(),right.size())<32)return false;
 const size_t overlap=total-insert,start=insert-right.size();
 if(left.substr(start)==right.substr(0,overlap))return false;
 View seed=right.substr(0,32);constexpr View dna="ACGT";
 if(seed.find_first_not_of(dna)!=View::npos)return false;
 for(auto hit=locate_bytes(left,seed);hit!=View::npos;hit=locate_bytes(left,seed,hit+1)){
  size_t alternative=hit+right.size(),width=left.size()-hit;
  if(alternative<=longest||alternative==insert||width>right.size()||
     left.substr(hit)!=right.substr(0,width))continue;
  unsigned reliable=0,letters=0;bool canonical=true;
  for(size_t j=0;j<width;j++){
   auto b=dna.find(right[j]);if(b==View::npos){canonical=false;break;}
   if(a.qualities()[hit+j]>=53 && reversed_b.qualities()[j]>=53){++reliable;letters|=1u<<b;}
  }
  if(canonical&&reliable>=12&&__builtin_popcount(letters)>=3)return true;
 }
 return false;
}
thread_local bool focal_rescued=false;
void fallback(const Record& x,const Record& y,ar::sequence_aligner& aligner,ar::sequence_merger& merger,View a2,array<string,5>& data,const int* donor_fd,const Tables& tables,const FamilyBatch::Row& keyrow,size_t ordinal,const ar::alignment_info* forced=nullptr){
 ar::fastq a(x.header,string(x.seq),string(x.qual)),b(y.header,string(y.seq),string(y.qual));
 ar::alignment_info alternative;
 b.reverse_complement(); ar::focal_alternative = forced ? nullptr : &alternative;
 auto al=forced ? *forced : aligner.align_paired_end(a,b,2);
 ar::focal_alternative=nullptr;
 if(al.type()>=ar::alignment_type::good)al.truncate_paired_end(a,b);
 bool merged=al.type()==ar::alignment_type::mergeable;
 bool ambiguous_register=merged && competing_long_register(a,b,al.insert_size(a,b));
 if(merged&&!ambiguous_register && high_quality_tie(a,b,al.insert_size(a,b)) &&
    !second_geometry_agrees(x.id,x.seq,x.qual,y.seq,y.qual,a2,al.insert_size(a,b)) &&
    !family_confirms_geometry(x,y,a2,al.insert_size(a,b),aligner,tables,ordinal,keyrow,donor_fd))
   ambiguous_register=true;
 if(ambiguous_register)merged=false;
 auto used_r1=a.length();
 if(merged)merger.merge(al,a,b);else b.reverse_complement();
 if(!merged){
  int n=adapter_end(x.seq,"AGATCGGAAGAGCACACGTCTGAACTCCAG");
  if(n>=0 && n==adapter_end(y.seq,a2)){
   if(a.length()>size_t(n))a.truncate(0,n);
   if(b.length()>size_t(n))b.truncate(0,n);
  }
  auto cap_unique=[](ar::fastq& read,View raw,View adapter){
   auto hit=locate_bytes(raw,adapter);
   if(hit<read.length() && locate_bytes(raw,adapter,hit+1)==View::npos)read.truncate(0,hit);
  };
  cap_unique(a,x.seq,"AGATCGGAAGAGCACACGTCTGAACTCCAG");
  cap_unique(b,y.seq,a2);
  constexpr View a1="AGATCGGAAGAGCACACGTCTGAACTCCAG";
  const int nx=noisy_adapter_end(x.seq,a1),ny=noisy_adapter_end(y.seq,a2);
  if(nx>=0&&size_t(nx)<a.length())a.truncate(0,nx);
  if(ny>=0&&size_t(ny)<b.length())b.truncate(0,ny);
  auto transfer=[&](ar::fastq& read,const Record& original,View adapter,int n,int mate){
   if(n<12||size_t(n)>=read.length()||size_t(n)>x.seq.size()||y.seq.size()<12||
      original.seq.substr(n,6)!=adapter.substr(0,6))return;
   constexpr View dna="ACGT",rc="TGCA";
   for(unsigned j=0;j<12;j++){
    auto index=dna.find(y.seq[j]);if(index==View::npos||x.seq[n-1-j]!=rc[index])return;
   }
   if(std::getenv("END_MATCH_TRACE")){static std::mutex m;std::lock_guard g(m);
    std::cerr<<"END_MATCH "<<original.id<<" "<<mate<<" "<<n<<" "<<read.length()<<"\n";}
   read.truncate(0,n);
  };
  transfer(a,x,a1,ny,1);transfer(b,y,a2,nx,2);

 }
 int trusted=0;
 if(!merged&&!ambiguous_register&&a.length()>=24&&b.length()>=24&&a.length()<=512&&b.length()<=512){
  const auto low=[](const ar::fastq& r){return std::any_of(r.qualities().begin(),r.qualities().end(),[](char q){return q<=52;});};
  if(low(a)||low(b)){
   constexpr View dna="ACGT", rc="TGCA";
   unsigned char hits[1025]{};char rev[512];
   for(size_t j=0;j<b.length();j++){auto r=dna.find(b.sequence()[b.length()-1-j]);rev[j]=r==View::npos?'N':rc[r];}
   View seq1=a.sequence(), rev2(rev,b.length());
   for(size_t i=0;i+12<=a.length();i+=12){
    View tile=seq1.substr(i,12);unsigned mask=0;bool valid=true;
    for(char c:tile){auto z=dna.find(c);if(z==View::npos){valid=false;break;}mask|=1u<<z;}
    if(!valid||__builtin_popcount(mask)<3)continue;
    for(auto j=locate_bytes(rev2,tile);j!=View::npos;j=locate_bytes(rev2,tile,j+1)){
     auto n=b.length()+i-j;
     if(++hits[n]==2){if(trusted&&trusted!=int(n)){trusted=-1;break;}trusted=int(n);}
    }
    if(trusted<0)break;
   }
   if(trusted>0){
    unsigned seen=0,mismatches=0;
    for(int i=std::max(0,trusted-int(b.length()));i<std::min(trusted,int(a.length()));i++){
     auto j=trusted-1-i;if(a.qualities()[i]<63||b.qualities()[j]<63)continue;
     auto z=dna.find(b.sequence()[j]);if(z==View::npos||dna.find(a.sequence()[i])==View::npos)continue;
     ++seen;mismatches+=a.sequence()[i]!=rc[z];
    }
    if(seen<24||50*mismatches>seen)trusted=0;
   }
  }
 }
 array<DonorLocation,32> refs;size_t count=0;
 if(!merged&&keyrow.two_possible&&(a.length()>=17||b.length()>=17))count=find_donors(tables,ordinal,keyrow.key,refs,2);
 size_t starts[3]{},previous[3]{};
 auto append=[&](size_t slot,string_view ch,int m,const Record& src,auto& rec){
  auto& s=data[slot];previous[m]=s.size();s+=src.header;s+=" FQT=v1;ch=";s+=ch;s+=";m=";s+=char('0'+m);s+=";olen=";s+=to_string(m?src.seq.size():rec.length());s+=";s=0;e=";s+=to_string(rec.length());
  s+='\n';size_t seq_start=s.size();starts[m]=seq_start;s+=rec.sequence();s+="\n+\n";size_t qual_start=s.size();s+=rec.qualities();s+='\n';
  if(m&&trusted>0){
   const auto& donor=m==1?b:a;
   for(int i=std::max(0,trusted-int(donor.length()));i<std::min(trusted,int(rec.length()));i++){
    int j=trusted-1-i;
    if(rec.qualities()[i]>43||donor.qualities()[j]<63)continue;
    auto d=View("ACGT").find(donor.sequence()[j]);char u=rec.sequence()[i];
    if(d==View::npos||View("ACGT").find(u)==View::npos||u=="TGCA"[d])continue;
    s[seq_start+i]="TGCA"[d];
    static const bool trace=std::getenv("COPY_TRACE")!=nullptr;
    if(trace){static std::mutex ml;std::lock_guard g(ml);std::cerr<<src.id<<" "<<m<<" "<<i<<" "<<j<<" "<<u<<" "<<"TGCA"[d]<<"\n";}
   }
  }
  if(m&&count)family_correct(s,seq_start,m,src,rec.length(),donor_fd[m-1],refs.data(),count);
  if(m)retained_prefix_correct(tables,ordinal,keyrow,s,seq_start,m,src,rec.length(),donor_fd[m-1]);
  if(m && count>=2)distant_mate_vote(s,seq_start,src,m==1?y:x,m,rec.length(),donor_fd,refs.data(),count);
  if(m==0){
   size_t begin=static_cast<size_t>(std::max(0,al.offset()));
   const auto& seq=rec.sequence();
   for(auto pos=seq.find('N',begin);pos<used_r1;pos=seq.find('N',pos+1)){
    size_t other=pos-begin;if(other>=b.length())break;
    char u=x.seq[pos],v=b.sequence()[other];
    if(u!=v && View("ACGT").find(u)!=View::npos && View("ACGT").find(v)!=View::npos &&
       x.qual[pos]==b.qualities()[other]){s[seq_start+pos]=u;s[qual_start+pos]='"';}
   }
   if(keyrow.possible && used_r1>=17 && b.length()>=17){
    vector<SavedDonor> ds[2];bool queried=false,ok=false;
    const size_t lo=begin+8,hi=std::min(used_r1,begin+b.length());
    for(size_t i=lo;i+8<hi;i++){
     if(s[qual_start+i]>43)continue;
     size_t other=i-begin,j=b.length()-1-other;
     char u=x.seq[i],v=b.sequence()[other],current=s[seq_start+i];
     constexpr View dna="ACGT",rc="TGCA";
     if(u==v||dna.find(u)==View::npos||dna.find(v)==View::npos||(current!=u&&current!=v))continue;
     if(!queried){
      queried=true;count=find_donors(tables,ordinal,keyrow.key,refs);
      ok=count>=3 && load_family(ds[0],count,refs.data(),1,donor_fd[0],src.id)
                  && load_family(ds[1],count,refs.data(),2,donor_fd[1],src.id);
     }
     if(!ok)break;
     if(x.seq.substr(i-8,8).find_first_not_of(dna)!=View::npos||x.seq.substr(i+1,8).find_first_not_of(dna)!=View::npos||
        y.seq.substr(j-8,8).find_first_not_of(dna)!=View::npos||y.seq.substr(j+1,8).find_first_not_of(dna)!=View::npos)continue;
     char alternative=current==u?v:u;unsigned support=0;bool veto=false;
     for(size_t k=0;k<count;k++){
      const auto &d=ds[0][k].rec,&e=ds[1][k].rec;
      if(d.id!=e.id)fail("family donor mate mismatch");
      if(i+8>=d.seq.size()||j+8>=e.seq.size()||d.qual[i]<63||e.qual[j]<63)continue;
      if(memcmp(d.seq.data()+i-8,x.seq.data()+i-8,8)||memcmp(d.seq.data()+i+1,x.seq.data()+i+1,8)||
         memcmp(e.seq.data()+j-8,y.seq.data()+j-8,8)||memcmp(e.seq.data()+j+1,y.seq.data()+j+1,8))continue;
      auto z=dna.find(e.seq[j]);if(z==View::npos||d.seq[i]!=rc[z])continue;
      if(d.seq[i]!=alternative){veto=true;break;}++support;
     }
     if(!veto&&support>=3){
      s[seq_start+i]=alternative;
      static const bool trace=getenv("MERGE_FAMILY_TRACE")!=nullptr;
      if(trace){static mutex ml;lock_guard g(ml);cerr<<src.id<<" "<<i<<" "<<rec.length()<<" "<<current<<" "<<alternative<<" "<<support<<"\n";}
     }
    }
   }
   capture_ties(x,y,View(s).substr(seq_start,rec.length()),View(s).substr(qual_start,rec.length()),seq_start,a2);
  }};
 const char* disposition="discarded";
 if(merged&&a.length()){append(0,"merged",0,x,a);disposition="merged";}
 else if(!merged&&a.length()&&b.length()){append(2,"r1",1,x,a);append(3,"r2",2,y,b);disposition="unmerged";}
 else if(!merged&&a.length()){append(4,"orphan",1,x,a);disposition="orphan";}
 else if(!merged&&b.length()){append(4,"orphan",2,y,b);disposition="orphan";}
 if(!merged&&!ambiguous_register&&a.length()&&b.length()&&x.seq.size()<=512&&y.seq.size()<=512){
  size_t tiled_n=0;
  auto rescue=[&]()->bool{
   constexpr View a1="AGATCGGAAGAGCACACGTCTGAACTCCAG",alpha="ACGT",rc="TGCA";
   unsigned char hits[2][513]{};
   size_t max_n=0;
   for(unsigned m=0;m<2;m++){
    const View raw=m?y.seq:x.seq,adapter=m?a2:a1;
    if(adapter.size()<24)return false;
    for(unsigned off=0;off<24;off+=8){
     auto tile=adapter.substr(off,8);
     for(auto pos=locate_bytes(raw,tile,off+11);pos!=View::npos;pos=locate_bytes(raw,tile,pos+1)){
      ++hits[m][pos-off];max_n=std::max(max_n,pos-off);
     }
    }
   }
   size_t n=0;
   for(size_t p=11;p<=max_n;p++)if(hits[0][p]&&hits[1][p]&&hits[0][p]+hits[1][p]>=3){
    if(n)return false;n=p;
   }
   tiled_n=n;
   if(!n){
    if(trusted<=int(std::max(x.seq.size(),y.seq.size()))||a.length()!=x.seq.size()||b.length()!=y.seq.size())return false;
    n=size_t(trusted);if(a.length()+b.length()<n+36)return false;
   }
   size_t na=std::min(n,a.length()),nb=std::min(n,b.length());if(na+nb<n)return false;
   static const auto ambiguity=[](){array<double,128> result{};
    for(unsigned i=0;i<result.size();i++)result[i]=1.0/(1.0+std::pow(10.0,i/10.0));return result;}();
   vector<ConflictSite> sites; double uncertainty=0;
   View seq1(data[2].data()+starts[1],na),seq2(data[3].data()+starts[2],nb);
   string seq,quality;seq.reserve(n);quality.reserve(n);
   for(size_t i=0;i<n;i++){
    size_t j=n-1-i;bool left=i<na,right=j<nb;
    char u=left?seq1[i]:'N';auto z=right?alpha.find(seq2[j]):View::npos;
    if((left&&alpha.find(u)==View::npos)||(right&&z==View::npos))return false;
    char v=right?rc[z]:'N';int q1=left?a.qualities()[i]-33:0,q2=right?b.qualities()[j]-33:0;
    if(!right||!left){seq+=left?u:v;quality+=char(33+(left?q1:q2));continue;}
    if(u==v){seq+=u;quality+=char(33+(u==x.seq[i]&&seq2[j]==y.seq[j]?std::min(60,q1+q2):std::max(q1,q2)));continue;}
    uncertainty+=ambiguity.at(std::abs(q1-q2));if(uncertainty>0.10)return false;
    if(std::min(q1,q2)>=10)sites.push_back({i,q1>q2?v:u});
    seq+=q1>q2?u:v;quality+=char(33+std::abs(q1-q2));
   }
   if(!corroborated_rescue(tables,ordinal,keyrow,donor_fd,x.id,seq,n>std::max(x.seq.size(),y.seq.size()),sites))return false;
   data[2].resize(previous[1]);data[3].resize(previous[2]);
   auto& out=data[0];auto length=to_string(n);out+=x.header;out+=" FQT=v1;ch=merged;m=0;olen=";out+=length;out+=";s=0;e=";out+=length;out+='\n';out+=seq;out+="\n+\n";out+=quality;out+='\n';
   static const bool trace=getenv("RESCUE_TRACE")!=nullptr;
   if(trace){static mutex ml;lock_guard g(ml);cerr<<x.id<<" "<<n<<" "<<a.length()<<" "<<b.length()<<" "<<seq<<"\n";}
   return true;
  };
  auto family_readthrough=[&]()->bool{
   size_t n=tiled_n;
   if(!n||n>a.length()||n>b.length()||!keyrow.active)return false;
   array<DonorLocation,32> refs;size_t available=prefix_donors(tables,ordinal,keyrow,refs);
   if(available<2||available>refs.size())return false;
   size_t count=0;
   for(size_t d=0;d<available;d++)if(refs[d].mate[0].span==n)refs[count++]=refs[d];
   if(count<2)return false;
   array<vector<SavedDonor>,2> ds;
   for(int m=0;m<2;m++)if(!load_family(ds[m],count,refs.data(),m+1,donor_fd[m],x.id))return false;
   View templ=ds[0][0].rec.seq.substr(0,n);
   for(const auto& d:ds[0])if(d.rec.seq.substr(0,n)!=templ)return false;
   View s1(data[2].data()+starts[1],n),s2(data[3].data()+starts[2],n);
   string qual;qual.reserve(n);
   for(size_t i=0;i<n;++i){
    size_t j=n-1-i;char u=s1[i];auto z=View("ACGT").find(s2[j]);
    if(z==View::npos||View("ACGT").find(u)==View::npos)return false;
    char v="TGCA"[z];
    if(templ[i]!=u&&templ[i]!=v)return false;
    int q1=a.qualities()[i]-33,q2=b.qualities()[j]-33;
    if(u==v){qual+=char(33+(u==x.seq[i]&&s2[j]==y.seq[j]?std::min(60,q1+q2):std::max(q1,q2)));continue;}
    size_t witnesses=0;
    for(size_t k=0;k<count;k++)witnesses+=ds[0][k].rec.qual[i]>=63&&ds[1][k].rec.qual[j]>=63;
    if(witnesses<2)return false;
    qual+=char(33+std::max(0,templ[i]==u?q1-q2:q2-q1));
   }
   data[2].resize(previous[1]);data[3].resize(previous[2]);
   auto length=to_string(n);auto& out=data[0];out+=x.header;out+=" FQT=v1;ch=merged;m=0;olen=";out+=length;
   out+=";s=0;e=";out+=length;out+='\n';out.append(templ);out+="\n+\n";out+=qual;out+='\n';
   return true;
  };
#include "long.inc"
  size_t prior_size=data[0].size();
  if(rescue()||family_readthrough()||witnessed_long_merge()){
   disposition="merged";auto& out=data[0];auto off=out.find('\n',prior_size)+1;
   auto n=out.find('\n',off)-off;
   capture_ties(x,y,View(out).substr(off,n),View(out).substr(off+n+3,n),off,a2);
  }
  else {
   size_t supported_cut = tiled_n && trusted>0 && tiled_n==size_t(trusted) ? tiled_n : 0;
   // An intact adapter in the already clipped mate nominates one boundary.
   // Require the opposite raw read to match its own adapter at that offset.
   auto confirm_boundary=[](const Record& anchor, View adapter, size_t n,
                            const Record& opposite, View other_adapter, size_t other_length){
    if(n<11 || n>other_length || n>opposite.seq.size() || n+adapter.size()>anchor.seq.size())return false;
    bool exact=anchor.seq.substr(n,adapter.size())==adapter;
    if(exact){
     if(anchor.seq.find(adapter)!=n || anchor.seq.find(adapter,n+1)!=View::npos)return false;
    }else{
     unsigned errors=0;
     for(size_t j=0;j<adapter.size();++j)if(anchor.seq[n+j]!=adapter[j] && ++errors>2)return false;
     if(noisy_adapter_end(anchor.seq,adapter)!=int(n))return false;
    }
    size_t width=std::min({size_t(24),other_adapter.size(),opposite.seq.size()-n});
    unsigned first=0,second=0;
    for(size_t j=0;j<width;j++)if(opposite.seq[n+j]==other_adapter[j]){
      if(j<width/2)++first;else ++second;
    }
    if(width>=12 && first>=3 && second>=3 && 2*(first+second)>=width)return true;
    // The mate may carry an unreadable adapter. Confirm two parts of the
    // molecule itself against the offset nominated by the intact adapter.
    if(n<20)return false;
    unsigned agree[2]{},different=0,letters=0;
    constexpr View dna="ACGT", rc="TGCA";
    for(size_t i=0;i<n;++i){
      size_t j=n-1-i;
      if(anchor.qual[i]<53 || opposite.qual[j]<53)continue;
      auto x=dna.find(anchor.seq[i]),y=dna.find(opposite.seq[j]);
      if(x==View::npos || y==View::npos)continue;
      if(anchor.seq[i]!=rc[y]){if(++different>1)return false;}
      else {++agree[i>=n/2];letters|=1u<<x;}
    }
    return agree[0]>=6 && agree[1]>=6 && agree[0]+agree[1]>=16 &&
           __builtin_popcount(letters)>=3;
   };
   constexpr View first_adapter="AGATCGGAAGAGCACACGTCTGAACTCCAG";
   const bool previously_clipped=supported_cut!=0;
   if(!supported_cut && confirm_boundary(x,first_adapter,a.length(),y,a2,b.length()))supported_cut=a.length();
   if(!supported_cut && confirm_boundary(y,a2,b.length(),x,first_adapter,a.length()))supported_cut=b.length();
   auto trim=[&](int m,const Record& original,size_t len){
    if(supported_cut>=len)return;
    auto& out=data[m+1];size_t offset=starts[m];
    string seq=out.substr(offset,supported_cut);
    string qual=out.substr(offset+len+3,supported_cut);
    out.resize(previous[m]);out+=original.header;out+=" FQT=v1;ch=r";out+=char('0'+m);
    out+=";m=";out+=char('0'+m);out+=";olen=";out+=to_string(original.seq.size());
    out+=";s=0;e=";out+=to_string(supported_cut);out+='\n';out+=seq;out+="\n+\n";out+=qual;out+='\n';
   };
   const bool cross_certified=supported_cut && !previously_clipped;
   if(!supported_cut && trusted>=11){
    const size_t n=size_t(trusted);
    if(n+6<=x.seq.size() && n+6<=y.seq.size() &&
       x.seq.substr(n,6)==first_adapter.substr(0,6) && y.seq.substr(n,6)==a2.substr(0,6))
      supported_cut=n;
   }
   if(supported_cut){
    trim(1,x,a.length());trim(2,y,b.length());
    if(cross_certified && a.length()>=supported_cut && b.length()>=supported_cut){
     const size_t n=supported_cut;
     size_t off1=data[2].find('\n',previous[1])+1,off2=data[3].find('\n',previous[2])+1;
     View s1=View(data[2]).substr(off1,n), s2=View(data[3]).substr(off2,n);
     View q1=View(data[2]).substr(off1+n+3,n), q2=View(data[3]).substr(off2+n+3,n);
     constexpr View alphabet="ACGT",rc="TGCA";
     string seq,quality;seq.reserve(n);quality.reserve(n);
     for(size_t i=0;i<n;++i){
      size_t j=n-1-i;const auto c1=alphabet.find(s1[i]),c2=alphabet.find(s2[j]);
      if(c1==View::npos || c2==View::npos)break;
      int left=q1[i]-33,right=q2[j]-33;
      if(s1[i]==rc[c2]){
       seq+=s1[i];quality+=char(33+(s1[i]==x.seq[i]&&s2[j]==y.seq[j]?std::min(60,left+right):std::max(left,right)));
      }else{
       if(std::max(left,right)<30 || std::min(left,right)>=20 || std::abs(left-right)<15)break;
       seq+=left>right?s1[i]:rc[c2];quality+=char(33+std::abs(left-right));
      }
     }
     if(seq.size()==n){
      data[2].resize(previous[1]);data[3].resize(previous[2]);
      auto& out=data[0];auto length=to_string(n);
      out+=x.header;out+=" FQT=v1;ch=merged;m=0;olen=";out+=length;
      out+=";s=0;e=";out+=length;out+='\n';size_t offset=out.size();
      out+=seq;out+="\n+\n";out+=quality;out+='\n';disposition="merged";
      capture_ties(x,y,seq,quality,offset,a2);
     }
    }
   }
  }
 }
 if(disposition=="unmerged")trim_physical_mates(x,y,a2,data,previous);
 if(disposition=="unmerged")correct_interior_overlap(x,y,data,previous);
 const size_t excluded_before=local_evidence->excluded.size();
 const size_t first_pending_query=local_evidence->deferred.size();
 if(disposition=="unmerged" && keyrow.active)for(int m=1;m<=2;++m){
  const Record& src=m==1?x:y;auto& out=data[m+1];
  size_t start=out.find('\n',previous[m])+1,n=out.find('\n',start)-start;
  const auto base=local_evidence->excluded.size();
  bool eligible=false;
  for(size_t p=0;p<n;++p){
   const bool edge=p<25||p+25>=n;
   const bool weak=edge?(n>=64&&src.qual[p]<=52):(src.qual[p]>=43&&src.qual[p]<=62);
   if(!weak||View("ACGT").find(src.seq[p])==View::npos)continue;
   if(src.seq[p]!=out[start+p]||any_of(pending_mate_sites.begin(),pending_mate_sites.end(),[&](const auto& t){return t.pos==p&&t.mate==m;}))
    local_evidence->excluded.push_back(static_cast<uint16_t>(p));
   else eligible=true;
  }
  if(eligible)local_evidence->deferred.push_back({uint16_t(ordinal%chunk),uint16_t(n),unsigned(m),start,uint32_t(base),uint16_t(local_evidence->excluded.size()-base)});
  else local_evidence->excluded.resize(base);
 }
 if(disposition=="unmerged" && pending_mate_sites.empty() && exact_postvote_merge(x,y,data,previous,first_pending_query))disposition="merged";
 if(disposition=="unmerged" && alternative.type()==ar::alignment_type::mergeable){
  data[2].resize(previous[1]);data[3].resize(previous[2]);
  local_evidence->deferred.resize(first_pending_query);local_evidence->excluded.resize(excluded_before);pending_mate_sites.clear();
  fallback(x,y,aligner,merger,a2,data,donor_fd,tables,keyrow,ordinal,&alternative);focal_rescued=true;return;
 }
 if(!pending_mate_sites.empty()){
  if(disposition=="unmerged")for(auto& site:pending_mate_sites){
   unsigned slot=site.mate+1;
   auto& out=data[slot];size_t start=out.find('\n',previous[site.mate])+1;
   size_t n=out.find('\n',start)-start;
   if(site.pos>=n||out[start+site.pos]!=site.word[12])continue;
   Ticket t{hash<View>{}(x.id),start+site.pos,{site.word,site.word}};
   t.slot=slot;t.family_donor=site.donor;t.read_start=site.pos-12;t.allele[1][12]=site.alt;
   local_evidence->tickets.push_back(move(t));
  }
  pending_mate_sites.clear();
 }
 if(!write_decisions){
   // Escaping used to reject control bytes here. Keep this check even
   // when no JSON is requested, including for discarded reads.
   for(auto h:{x.header,y.header})if(header_special(h,true))
     for(unsigned char c:h)if(c<' ')fail("unsupported control in header");
   return;
 }
 auto& js=data[1];
 size_t row_start=js.size();
 auto escape=[&](View h){if(!header_special(h,true)){js.append(h);return;}for(unsigned char c:h){if(c<' ')fail("unsupported control in header");if(c=='"'||c=='\\')js+='\\';js+=char(c);}};
 js+="{\"r1_header\":\"";escape(x.header);js+="\",\"r2_header\":\"";escape(y.header);
 js+="\",\"outcome\":\"";
 if(disposition=="unmerged"||disposition=="orphan")
   local_evidence->preview.events.push_back({row_start,js.size(),disposition=="unmerged"?1u:3u});
 js+=disposition;js+="\"}\n";
}
