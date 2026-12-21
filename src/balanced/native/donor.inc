struct SourceSpan{uint64_t offset; uint16_t bytes;uint16_t span=0;uint32_t sum=0;};
struct DonorLocation{SourceSpan mate[2];};
struct KeyRow{uint64_t key=0; bool eligible=false; DonorLocation loc{};};
constexpr uint64_t window=131072,invalid_ord=UINT64_MAX;
bool donor_key(const Record& x,const Record& y,View adapter2,size_t span,uint64_t& key){
 key=0;
 if(span!=View::npos && span<16)return false;
 for(unsigned mate=0;mate<2;++mate){
  View s=mate?y.seq:x.seq;
  if(s.size()<16||s.size()>512)return false;
  const auto bases=_mm_loadu_si128(reinterpret_cast<const __m128i*>(s.data()));
  const auto a=_mm_cmpeq_epi8(bases,_mm_set1_epi8('A')),c=_mm_cmpeq_epi8(bases,_mm_set1_epi8('C'));
  const auto g=_mm_cmpeq_epi8(bases,_mm_set1_epi8('G')),t=_mm_cmpeq_epi8(bases,_mm_set1_epi8('T'));
  auto valid=_mm_or_si128(_mm_or_si128(a,c),_mm_or_si128(g,t));
  if(_mm_movemask_epi8(valid)!=65535)return false;
  unsigned distinct=unsigned(!_mm_testz_si128(a,a))+unsigned(!_mm_testz_si128(c,c))+
                    unsigned(!_mm_testz_si128(g,g))+unsigned(!_mm_testz_si128(t,t));
  if(distinct<3)return false;
  if(span==View::npos && s.substr(0,27).find(mate?adapter2.substr(0,12):View("AGATCGGAAGAG"))!=View::npos)return false;
  const auto rc_order=_mm_shuffle_epi8(bases,_mm_setr_epi8(15,14,13,12,11,10,9,8,7,6,5,4,3,2,1,0));
  const auto code=_mm_and_si128(_mm_xor_si128(_mm_srli_epi16(rc_order,1),_mm_srli_epi16(rc_order,2)),_mm_set1_epi8(3));
  const auto pairs=_mm_maddubs_epi16(code,_mm_set1_epi16(0x0401));
  const auto quads=_mm_madd_epi16(pairs,_mm_set1_epi32(0x00100001));
  const auto packed=_mm_shuffle_epi8(quads,_mm_setr_epi8(0,4,8,12,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1));
  key=(key<<32)|static_cast<uint32_t>(_mm_cvtsi128_si32(packed));
 }
 return true;
}
constexpr uint16_t no_row=UINT16_MAX;
struct FamilyBatch{
 struct Row {
  uint64_t key=0;
  uint32_t offset[2]{},sum=0,group=0;
  uint16_t bytes[2]{},span=0,next=no_row;
  bool active=false,possible=false,two_possible=false;
 };
 uint64_t base[2]{};
 DonorLocation location(const Row& r) const {
  return {{{base[0]+r.offset[0],r.bytes[0],r.span,r.sum},{base[1]+r.offset[1],r.bytes[1]}}};
 }
 array<Row,chunk> rows;
 array<uint16_t,4096> first;
 size_t order;
 explicit FamilyBatch(size_t n):order(n){first.fill(no_row);}
 static unsigned fingerprint(uint64_t u){u^=u>>33;u*=0xff51afd7ed558ccdULL;return (u^(u>>32))&262143;}
 // The prefix index is materialized only for batches queried by a rescue.
 struct PrefixIndex {
  array<uint16_t,1024> heads,second_heads;
  array<uint16_t,chunk> next,second_next;
 };
 mutable once_flag prefix_once;
 mutable unique_ptr<PrefixIndex> prefixes;
 static uint32_t prefix(uint64_t full){return uint32_t((full>>48)<<16)|uint16_t(full>>16);}
 static uint32_t interior(uint64_t full){return uint32_t((full>>32)&65535u)<<16 | uint16_t(full);}
 const PrefixIndex& prefix_index() const {
  call_once(prefix_once,[this]{
   auto result=make_unique<PrefixIndex>();result->heads.fill(no_row);result->second_heads.fill(no_row);
   for(size_t i=0;i<rows.size();++i)if(rows[i].active){
    auto h=fingerprint(prefix(rows[i].key))&1023;
    result->next[i]=result->heads[h];result->heads[h]=uint16_t(i);
    h=fingerprint(interior(rows[i].key))&1023;
    result->second_next[i]=result->second_heads[h];result->second_heads[h]=uint16_t(i);
   }
   prefixes=move(result);
  });
  return *prefixes;
 }
 void put(size_t i,const KeyRow& k){
  if(!k.eligible)return;
  auto& r=rows[i];r.key=k.key;r.group=fingerprint(k.key);r.active=true;
  for(unsigned m=0;m<2;++m){
   const auto& src=k.loc.mate[m];const uint64_t off=src.offset-base[m];
   if(off>UINT32_MAX)fail("family batch offset overflow");
   r.offset[m]=static_cast<uint32_t>(off);r.bytes[m]=src.bytes;
  }
  r.sum=k.loc.mate[0].sum;r.span=k.loc.mate[0].span;
  auto h=r.group&4095;r.next=first[h];first[h]=static_cast<uint16_t>(i);
 }
};
struct Tables : array<shared_ptr<const FamilyBatch>,65> {
 static constexpr size_t lookahead=4;
 array<shared_ptr<const FamilyBatch>,lookahead> future{};
};
struct EarlierDonors{
 mutex mu;condition_variable cv;size_t turn=0;Tables recent{};
 size_t total=std::numeric_limits<size_t>::max();
 void close(size_t n){{lock_guard g(mu);total=n;}cv.notify_all();}
 vector<uint32_t> occupancy=vector<uint32_t>(262144);
 Tables publish(const shared_ptr<FamilyBatch>& b){
  unique_lock g(mu);cv.wait(g,[&]{return b->order==turn;});
  auto& previous=recent[turn%recent.size()];
  if(previous)for(const auto& row:previous->rows)if(row.active)--occupancy[row.group];
  for(const auto& row:b->rows)if(row.active)++occupancy[row.group];
  for(auto& row:b->rows)if(row.active){row.possible=occupancy[row.group]>=4;row.two_possible=occupancy[row.group]>=3;}
  previous=b;
  auto snapshot=recent;
  ++turn;cv.notify_all();
  return snapshot;
 }
};
size_t find_donors(const Tables& tables,size_t ord,uint64_t key,array<DonorLocation,32>& found,size_t minimum=3){
 const size_t current=ord/chunk,oldest=(ord>window?ord-window:0)/chunk;
 const unsigned h=(FamilyBatch::fingerprint(key)&4095);size_t count=0;
 for(size_t age=0;age<=current-oldest;age++){
  const auto& b=tables[(current-age)%tables.size()];
  for(auto j=b->first[h];j!=no_row;j=b->rows[j].next){
   const auto& row=b->rows[j];const auto n=(current-age)*chunk+j;
   if(n==ord)continue;if(n<ord&&ord-n>window)break;
   if(row.key==key){if(++count>=32)return 0;found[count-1]=b->location(row);}
  }
 }
 return count>=minimum?count:0;
}
// The two donor descriptors live for one command. A record is published
// only after its complete bytes are available, including spool records.
// Cache the verified materialization, never a caller's vote or string_view.
struct DonorMemo {
 struct Cell {uint64_t offset;int fd;uint16_t size;char bytes[512];};
 array<Cell,256> entries{};
 Cell& select(int fd,uint64_t offset){
   uint64_t k=(offset^(uint64_t(fd)<<36))*0x9e3779b97f4a7c15ull;
   return entries[k>>56];
 }
};
static DonorMemo& recent_donors(){
 static thread_local auto memo=make_unique<DonorMemo>();
 return *memo;
}
struct SavedDonor{string bytes;Record rec;};
// Most callers can stop immediately when names repeat. The partitioned
// reader must check both complete mate streams before abstaining.
template<bool checkAll=false>
bool load_family(vector<SavedDonor>& donors,size_t count,const DonorLocation* refs,int mate,int fd,View id){
 donors.resize(count);
 bool distinct=true;
 for(size_t k=0;k<count;k++){
  auto span=refs[k].mate[mate-1];auto& donor=donors[k];donor.bytes.resize(span.bytes);
  auto& slot=recent_donors().select(fd,span.offset);
  const bool fits=span.bytes>0&&span.bytes<=sizeof(slot.bytes);
  const bool hit=fits&&slot.size==span.bytes&&slot.fd==fd&&slot.offset==span.offset;
  size_t done=0;
  if(hit){memcpy(donor.bytes.data(),slot.bytes,span.bytes);done=span.bytes;}
  while(done<span.bytes){
   auto n=pread(fd,donor.bytes.data()+done,span.bytes-done,span.offset+done);
   if(n<0&&errno==EINTR)continue;if(n<=0)fail("donor read");done+=n;
   const View v(donor.bytes.data(),done);
   if(backing::coded(v)&&backing::complete(v)){
     backing::Record r;
     const auto plain=r.materialize(v);
     if(plain.size()!=span.bytes)fail("donor original length");
     memcpy(donor.bytes.data(),plain.data(),span.bytes);
     done=span.bytes;
   }

  }
  const char* p=donor.bytes.data();const char* end=p+done;donor.rec=record(p,end);
  if(p!=end)fail("donor record range");
  if(fits&&!hit){
    memcpy(slot.bytes,donor.bytes.data(),span.bytes);
    slot.fd=fd;slot.offset=span.offset;slot.size=span.bytes;
  }
  if(donor.rec.id==id)distinct=false;
  for(size_t earlier=0;earlier<k;earlier++)if(donors[earlier].rec.id==donor.rec.id)distinct=false;
  if(!checkAll&&!distinct)return false;
 }
 return distinct;
}
void family_correct(string& output,size_t start,int mate,const Record& src,size_t len,int fd,
                    const DonorLocation* refs,size_t count){
 if(count<2||len<17)return;
 if(count==2&&(len<25||none_of(src.qual.begin()+12,src.qual.begin()+len-12,[](char q){return q>=43&&q<=52;})))return;
 vector<SavedDonor> donors;
 if(!load_family(donors,count,refs,mate,fd,src.id))return;
 if(count>=3)for(size_t i=8;i+8<len;i++){
  char old=src.seq[i];if(src.qual[i]<=43||View("ACGT").find(old)==View::npos)continue;
  char alt=0;unsigned support=0;bool veto=false;
  for(const auto& donor:donors){
   auto& d=donor.rec;if(i+8>=d.seq.size()||d.qual[i]<max(char(63),src.qual[i]))continue;
   char b=d.seq[i];if(View("ACGT").find(b)==View::npos)continue;
   if(memcmp(src.seq.data()+i-8,d.seq.data()+i-8,8)||memcmp(src.seq.data()+i+1,d.seq.data()+i+1,8))continue;
   if(b==old||(alt&&alt!=b)){veto=true;break;}alt=b;++support;
  }
  if(veto||support<3||src.seq.substr(i-8,8).find_first_not_of("ACGT")!=View::npos||
     src.seq.substr(i+1,8).find_first_not_of("ACGT")!=View::npos)continue;
  output[start+i]=alt;
  static const bool trace=getenv("FAMILY_TRACE")!=nullptr;
  if(trace){static mutex ml;lock_guard g(ml);cerr<<src.id<<" "<<mate<<" "<<i<<" "<<old<<" "<<alt<<" "<<support<<"\n";}
 }
 for(size_t i=12;i+12<len;i++){
  const char q=src.qual[i],old=src.seq[i];
  if(q<43||q>52||old!=output[start+i]||View("ACGT").find(old)==View::npos)continue;
  char alt=0;unsigned support=0;bool veto=false;
  for(const auto& donor:donors){
   auto& d=donor.rec;if(i+12>=d.seq.size()||d.qual[i]<q+20)continue;
   char b=d.seq[i];if(View("ACGT").find(b)==View::npos)continue;
   if(memcmp(src.seq.data()+i-12,d.seq.data()+i-12,12)||memcmp(src.seq.data()+i+1,d.seq.data()+i+1,12))continue;
   if(b==old||(alt&&alt!=b)){veto=true;break;}alt=b;++support;
  }
  if(veto||support<2||src.seq.substr(i-12,12).find_first_not_of("ACGT")!=View::npos||
     src.seq.substr(i+1,12).find_first_not_of("ACGT")!=View::npos)continue;
  output[start+i]=alt;
  static const bool trace=getenv("MODERATE_TRACE")!=nullptr;
  if(trace){static mutex ml;lock_guard g(ml);cerr<<src.id<<" "<<mate<<" "<<i<<" "<<old<<" "<<alt<<" "<<support<<"\n";}
 }

}
void audit_direct(const Tables& tables,size_t ordinal,const FamilyBatch::Row& key,const Record& x,View a2,const int* fd,string& output,size_t begin,size_t& changed){
 if(!key.possible)return;
 array<DonorLocation,32> refs;size_t count=find_donors(tables,ordinal,key.key,refs);if(!count)return;
 const auto n=key.span;if(!n)fail("direct missing end");
 unsigned potential=0;
 for(size_t k=0;k<count;k++){
  const auto& d=refs[k].mate[0];if(d.span!=n)continue;
  if(d.sum==key.sum)return;
  ++potential;
 }
 if(potential<3)return;
 vector<SavedDonor> ds[2];
 for(int m=0;m<2;m++)if(!load_family(ds[m],count,refs.data(),m+1,fd[m],x.id))return;
 constexpr View dna="ACGT",rc="TGCA";
 size_t pos=View::npos;char alt=0;unsigned support=0;
 for(size_t k=0;k<count;k++){
  const auto &d=ds[0][k].rec,&e=ds[1][k].rec;
  if(d.id!=e.id)fail("direct donor ID mismatch");
  if(d.seq.find("AGATCGGAAGAG")!=n||d.seq.find("AGATCGGAAGAG",n+1)!=View::npos||
     e.seq.find(a2.substr(0,12))!=n||e.seq.find(a2.substr(0,12),n+1)!=View::npos)continue;
  size_t diff=View::npos;bool duplex=true,multiple=false;
  for(size_t i=0;i<n;i++){
   auto z=dna.find(e.seq[n-1-i]);if(z==View::npos||d.seq[i]!=rc[z]){duplex=false;break;}
   if(d.seq[i]!=x.seq[i]){if(diff!=View::npos)multiple=true;diff=i;}
  }
  if(!duplex)continue;
  if(multiple||diff==View::npos)return;
  if(d.qual[diff]<63||e.qual[n-1-diff]<63)continue;
  if(support&&(pos!=diff||alt!=d.seq[diff]))return;
  pos=diff;alt=d.seq[diff];++support;
 }
 if(support>=3){size_t start=output.find('\n',begin)+1;if(output[start+pos]!=x.seq[pos])fail("direct row offset");output[start+pos]=alt;changed=pos;static const bool trace=getenv("PROPOSAL_TRACE")!=nullptr;if(!trace)return;static mutex ml;lock_guard g(ml);cerr<<x.id<<" "<<pos<<" "<<n<<" "<<x.seq[pos]<<" "<<alt<<" "<<support<<" "<<x.seq.substr(0,n)<<"\n";}
}
