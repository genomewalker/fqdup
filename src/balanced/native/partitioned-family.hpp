#pragma once
#include "remote-template.hpp"
struct PartitionedTemplates {
 struct Donor {
  uint64_t offset[2];
  uint32_t key;
  uint16_t length[2];
  DonorLocation location() const {return {{{offset[0],length[0]},{offset[1],length[1]}}};}
 };
 static_assert(sizeof(Donor)==24);
 struct Query {Donor focal;uint64_t output;uint16_t length,mate;};
 struct DonorBlock {
  static constexpr size_t capacity=256;
  uint64_t base[2]{};uint16_t size=0;bool common=true;
  array<uint32_t,capacity> keys,delta[2];
  array<uint16_t,capacity> len[2];
 };
 struct Partition {FILE* donors=nullptr;FILE* queries=nullptr;uint64_t n=0,q=0;unique_ptr<DonorBlock> block;};
 struct Bucket {vector<DonorLocation> locations;bool saturated=false;};
 static constexpr size_t partitions=128;
 array<Partition,partitions> parts{};
 array<uint64_t,5> emitted{};
 string dir;const int* fd;
 atomic<uint64_t> matched{0},changes{0},ambiguous_names{0};uint64_t donor_bytes=0;
 explicit PartitionedTemplates(string out,const int* input):dir(move(out)),fd(input){}
 FILE* spool(){
  string pattern=dir+"/.family-XXXXXX";
  int file=mkstemp(pattern.data());if(file<0)fail("family spill creation");
  if(unlink(pattern.c_str()))fail("unlink family spill");
  FILE* stream=fdopen(file,"w+b");if(!stream)fail("family spill stream");return stream;
 }
 template<class T> void append(FILE*& stream,const T& entry){
  if(!stream)stream=spool();
  if(fwrite_unlocked(&entry,sizeof(entry),1,stream)!=1)fail("family spill write");
 }
 template<class T> static void pull(FILE* stream,T& entry){
  if(fread_unlocked(&entry,sizeof(entry),1,stream)!=1)fail("family spill read");
 }
 static void rewind_checked(FILE* f){if(fseeko(f,0,SEEK_SET))fail("family spill seek");}
 static Donor donor(const FamilyBatch& frame,const FamilyBatch::Row& r){
  return {{frame.base[0]+r.offset[0],frame.base[1]+r.offset[1]},FamilyBatch::interior(r.key),{r.bytes[0],r.bytes[1]}};
 }
 static unsigned shard(uint32_t key){return FamilyBatch::fingerprint(key)%partitions;}
 template<class T> void write_values(FILE* f,const T* values,size_t count){
  if(fwrite_unlocked(values,sizeof(T),count,f)!=count)fail("family block write");donor_bytes+=count*sizeof(T);
 }
 template<class T> static void read_values(FILE* f,T* values,size_t count){
  if(fread_unlocked(values,sizeof(T),count,f)!=count)fail("family block read");
 }
 void flush(Partition& p){
  if(!p.block||!p.block->size)return;
  auto& b=*p.block;if(!p.donors)p.donors=spool();
  uint16_t header=b.size|(b.common?0x8000:0);
  write_values(p.donors,&header,1);write_values(p.donors,b.base,2);
  write_values(p.donors,b.keys.data(),b.size);
  for(unsigned m=0;m<(b.common?1u:2u);++m){write_values(p.donors,b.delta[m].data(),b.size);write_values(p.donors,b.len[m].data(),b.size);}
  b.size=0;b.common=true;
 }
 void add_donor(Partition& p,const Donor& d){
  if(!p.block)p.block=make_unique<DonorBlock>();auto& b=*p.block;
  if(b.size&&(b.size==b.capacity||d.offset[0]-b.base[0]>UINT32_MAX||d.offset[1]-b.base[1]>UINT32_MAX))flush(p);
  if(!b.size){b.base[0]=d.offset[0];b.base[1]=d.offset[1];}
  auto j=b.size++;b.keys[j]=d.key;
  for(unsigned m=0;m<2;++m){b.delta[m][j]=uint32_t(d.offset[m]-b.base[m]);b.len[m][j]=d.length[m];}
  b.common=b.common&&b.delta[0][j]==b.delta[1][j]&&b.len[0][j]==b.len[1][j];++p.n;
 }
 void capture(const EvidenceBlock& evidence,const array<size_t,5>& bytes){
  const auto& frame=*evidence.family;
  for(const auto& row:frame.rows)if(row.active){
   const auto d=donor(frame,row);auto& p=parts[shard(d.key)];add_donor(p,d);
  }
  for(const auto& q:evidence.deferred)if(!q.merged_length){
   auto d=donor(frame,frame.rows[q.index]);auto& p=parts[shard(d.key)];
   append(p.queries,Query{d,emitted[q.mate+1]+q.offset,q.length,uint16_t(q.mate)});++p.q;
  }
  for(size_t i=0;i<bytes.size();++i)emitted[i]+=bytes[i];
 }
 static void io(int f,string& value,uint64_t offset,bool write){
  size_t used=0;while(used<value.size()){
   ssize_t got=write?pwrite(f,value.data()+used,value.size()-used,offset+used):pread(f,value.data()+used,value.size()-used,offset+used);
   if(got<0&&errno==EINTR)continue;if(got<=0)fail("family output sequence access");used+=size_t(got);
  }
 }
 void resolve(Partition& p,const int out[2]){
  if(!p.q){if(p.donors)fclose(p.donors);return;}
  if(!p.donors)fail("family query without donors");
  unordered_map<uint32_t,Bucket> wanted;Query q;Donor d;
  rewind_checked(p.queries);
  for(uint64_t j=0;j<p.q;++j){pull(p.queries,q);wanted.try_emplace(q.focal.key);}
  rewind_checked(p.donors);
  DonorBlock block;
  for(uint64_t seen=0;seen<p.n;){
   uint16_t h;pull(p.donors,h);block.size=h&0x7fff;block.common=h&0x8000;
   if(!block.size||block.size>block.capacity||block.size>p.n-seen)fail("invalid donor block");
   read_values(p.donors,block.base,2);read_values(p.donors,block.keys.data(),block.size);
   for(unsigned m=0;m<(block.common?1u:2u);++m){read_values(p.donors,block.delta[m].data(),block.size);read_values(p.donors,block.len[m].data(),block.size);}
   for(size_t z=0;z<block.size;++z){
    auto it=wanted.find(block.keys[z]);if(it==wanted.end())continue;
    auto& buck=it->second;if(buck.saturated)continue;
    if(buck.locations.size()==33){buck.saturated=true;buck.locations.clear();continue;}
    DonorLocation loc;for(unsigned m=0;m<2;++m){auto lane=block.common?0u:m;loc.mate[m].offset=block.base[m]+block.delta[lane][z];loc.mate[m].bytes=block.len[lane][z];}
    buck.locations.push_back(loc);
   }
   seen+=block.size;
  }
  fclose(p.donors);rewind_checked(p.queries);
  array<vector<SavedDonor>,2> focal,donors;array<DonorLocation,32> refs;uint64_t local_matches=0,local_edits=0;
  uint64_t last=UINT64_MAX;size_t count=0;
  for(uint64_t j=0;j<p.q;++j){
   pull(p.queries,q);
   const auto& bucket=wanted.at(q.focal.key);if(bucket.saturated||bucket.locations.size()<2)continue;
   if(last!=q.focal.offset[0]){
    last=q.focal.offset[0];
   count=0;for(const auto& loc:bucket.locations)if(loc.mate[0].offset!=q.focal.offset[0]){
    if(count==refs.size())fail("missing focal in family bucket");refs[count++]=loc;
   }
   if(!count)continue;
   auto loc=q.focal.location();
   bool distinct[2]{};
   for(unsigned m=0;m<2;++m){
    if(!load_family(focal[m],1,&loc,m+1,fd[m],View{}))fail("family offset verification");
    distinct[m]=load_family<true>(donors[m],count,refs.data(),m+1,fd[m],focal[m][0].rec.id);
   }
   if(focal[0][0].rec.id!=focal[1][0].rec.id)fail("family query mate identity");
   if(!distinct[0]||!distinct[1]){
    // Repeated names do not prove independent support. Abstain on both
    // queries for this focal pair, but never mask a corrupt reference.
    if(distinct[0]!=distinct[1])fail("family donor identity");
    for(size_t k=0;k<count;++k){
     if(donors[0][k].rec.id!=donors[1][k].rec.id)fail("family vote pair mismatch");
     for(unsigned m=0;m<2;++m){
      if(refs[k].mate[m].offset==loc.mate[m].offset)fail("family self reference");
      for(size_t j=0;j<k;++j)if(refs[k].mate[m].offset==refs[j].mate[m].offset)
       fail("family duplicate offset");
     }
    }
    ++ambiguous_names;
    count=0;
    continue;
   }
   }
   if(!count)continue;
   unsigned m=q.mate-1;const auto& f=focal[m][0].rec;const auto& other=focal[1-m][0].rec;
   string before(q.length,'\0');io(out[m],before,q.output,false);
   string selector=before;
   if(q.length>f.seq.size())fail("family query exceeds raw read");
   for(size_t i=0;i<selector.size();++i)if(i<25||i+25>=selector.size()||selector[i]!=f.seq[i])selector[i]='N';
   distant_mate_vote(selector,0,f,other,q.mate,q.length,fd,refs.data(),count,true,&donors);
   if(q.length>=64 && count>=2){
    auto enable=[&](size_t i){if(before[i]==f.seq[i]&&f.qual[i]<=52&&View("ACGT").find(f.seq[i])!=View::npos)selector[i]=before[i];};
    for(size_t i=0;i<25;++i)enable(i);
    for(size_t i=q.length-25;i<q.length;++i)enable(i);
   }
   template_set_vote(selector,f,other,q.mate,q.length,donors);
   tolerant_vote(selector,f,other,m,donors);
   bool patched=false;
   for(size_t i=0;i<selector.size();++i)if(selector[i]!='N'&&before[i]!=selector[i]){
    if(before[i]!=f.seq[i])fail("family overwrite of corrected base");
    ++local_edits;before[i]=selector[i];patched=true;
   }
   if(patched){uint64_t row[2]={uint64_t(m+2),q.output};if(fwrite(row,sizeof row,1,vote_dirty)!=1)fail("partition dirty");io(out[m],before,q.output,true);}
   ++local_matches;
  }
  fclose(p.queries);matched+=local_matches;changes+=local_edits;
 }
 void finish(){
  for(auto& part:parts){flush(part);part.block.reset();}
  int out[2]={open((dir+"/r1.fq").c_str(),O_RDWR),open((dir+"/r2.fq").c_str(),O_RDWR)};
  if(out[0]<0||out[1]<0)fail("family output reopen");
  atomic<size_t> next{0};vector<thread> threads;
  for(int m=0;m<6;++m)threads.emplace_back([&]{for(;;){auto i=next.fetch_add(1);if(i>=parts.size())break;resolve(parts[i],out);}});
  for(auto& th:threads)th.join();
  for(auto f:out)if(close(f))fail("family output close");
  uint64_t d=0,q=0;for(auto& part:parts){d+=part.n;q+=part.q;}
  if(ambiguous_names)cerr<<"ambiguous_family_names "<<ambiguous_names<<'\n';
  cerr<<"family_spill_bytes "<<donor_bytes+sizeof(Query)*q<<" queries "<<q<<" matched "<<matched<<" edits "<<changes<<'\n';
 }
};
