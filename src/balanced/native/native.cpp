#include <cmath>
#include <chrono>
#include "backing.hpp"
#include "baseword.hpp"
#include "alignment.hpp"
#include "fastq.hpp"
namespace adapterremoval { extern thread_local alignment_info* focal_alternative; }
#include "sequence_sets.hpp"
#include "simd.hpp"
#include <algorithm>
#include <array>
#include <memory>
#include <unordered_map>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstring>
#include <deque>
#include <fcntl.h>
#include <filesystem>
#include <immintrin.h>
#include <iostream>
#include <limits>
#include <mutex>
#include <string_view>
#include <thread>
#include <unistd.h>
#include <vector>
using namespace std;
// The caller also runs input, ordered output and consensus workers.
// Tie the live pair window to the compute pool. Preserve the 2048-pair
// boundary used for ordinal, evidence and family windows.
constexpr size_t chunk=2048,plain_slots=11,gzip_slots=9,limit=1<<24;
[[noreturn]] void fail(const char* msg){cerr<<msg<<"\n";_Exit(3);}
struct Batch{vector<char> data;vector<uint32_t> ends;size_t end=0,rows=0;uint64_t offset=0;
 vector<uint32_t> packed;vector<uint8_t> certified;
 uint64_t address(size_t j)const{
   return offset+(packed.empty()?(j?ends[4*j-1]:0):packed[j]);
 }
};
struct Channel{
 mutex lock;condition_variable changed;deque<Batch> ready,free;
 explicit Channel(size_t slots){for(size_t i=0;i<slots+2;i++)free.emplace_back();}
 Batch pop(deque<Batch>& q){unique_lock l(lock);changed.wait(l,[&]{return !q.empty();});Batch b=move(q.front());q.pop_front();return b;}
 void push(deque<Batch>& q,Batch b){{lock_guard g(lock);q.push_back(move(b));}changed.notify_all();}
};
#include "paired-input.hpp"
using View=string_view;
void loader(Channel& c,const char* path,const char* compressed,int spool,int side) try {
 int fd=-1;
 std::unique_ptr<fqinput::Prefetch> decoder;
 if(spool<0){fd=open(path,O_RDONLY);if(fd<0)fail("open");}
 else decoder=std::make_unique<fqinput::Prefetch>(compressed,side);
 using Clock=std::chrono::steady_clock;
 uint64_t small=0,position=0,calls=0,compact=0,rows=0;
 double format=0,io=0;
 std::unique_ptr<char[]> bytes;size_t capacity=0;
 vector<char> carry;bool eof=false;uint64_t off=0;
 for(;;){
  Batch b=c.pop(c.free);b.ends.resize(chunk*4);size_t filled=carry.size();
  // Retain storage at its high-water mark. Only [0,filled) has bytes
  // from this batch. Neither the newline finder nor carry sees stale bytes.
  if(b.data.size()<filled)b.data.resize(filled);
  copy(carry.begin(),carry.end(),b.data.begin()); carry.clear(); size_t i=0;unsigned lines=0;
  while(lines<chunk*4){
   while(i+32<=filled){
    auto v=_mm256_loadu_si256((const __m256i*)(b.data.data()+i));
    unsigned mask=_mm256_movemask_epi8(_mm256_cmpeq_epi8(v,_mm256_set1_epi8(10)));
    while(mask && lines<chunk*4){
     b.ends[lines++]=static_cast<uint32_t>(i+__builtin_ctz(mask)+1);mask&=mask-1;
    }
    if(lines==chunk*4){i=b.ends[lines-1];break;}
    i+=32;
   }
   if(lines==chunk*4)break;
   if(eof){while(i<filled&&lines<4*chunk){if(b.data[i++]=='\n')b.ends[lines++]=static_cast<uint32_t>(i);}break;}
   size_t old=filled;if(old+65536>limit)fail("batch size cap");
   if(b.data.size()<old+65536)b.data.resize(old+65536);
   ssize_t n=decoder ? decoder->get(b.data.data()+old,65536) : read(fd,b.data.data()+old,65536);
   if(n<0)fail("read");
   filled=old+size_t(n);eof=!n;
  }
  if(lines%4 || (i&&b.data[i-1]!='\n'))fail("incomplete FASTQ");
  carry.assign(b.data.begin()+i,b.data.begin()+filled);b.end=i;b.rows=lines/4;bool stop=!i;
  b.offset=off;off+=b.end;
  // Only release a complete batch after its donor bytes are readable.
  if(spool>=0 && b.rows){
   auto started=Clock::now();
   if(capacity<b.end){
     capacity=b.end+(65535-b.end%65536);
     bytes.reset(new char[capacity]);
   }
   b.offset=position;b.packed.resize(b.rows);b.certified.resize(b.rows);
   size_t start=0,used=0;
   for(size_t j=0;j<b.rows;++j){
     auto line=&b.ends[4*j];
     size_t h=line[0]-start-1,n=line[1]-line[0]-1;
     size_t end=line[3];
     if(end>b.end||end<=start||used>start)fail("packing span");
     auto raw=View(b.data.data()+start,end-start);
     b.packed[j]=uint32_t(used);
     // A short representation proves uppercase A/C/G/T/N and Phred
     // in [0,50]. Preserve literal data whenever it cannot be proved.
     size_t z=backing::save(bytes.get()+used,raw,h,n,side);
     if(!z||z>raw.size())fail("packing bound");
     b.certified[j]=(z<raw.size() && line[2]-line[1]==2 && line[3]-line[2]==n+1);
     if(z<raw.size()&&static_cast<unsigned char>(bytes[used+1])<2)++small;compact+=b.certified[j];++rows;
     used+=z;start=end;
   }
   if(start!=b.end||used>uint64_t(INT64_MAX)-position)fail("packing extent");
   auto packed=Clock::now();
   for(size_t sent=0;sent<used;){
     ssize_t k=write(spool,bytes.get()+sent,used-sent);++calls;
     if(k<0&&errno==EINTR)continue;
     if(k<=0)fail("packed mate write");
     sent+=size_t(k);
   }
   position+=used;
   format+=std::chrono::duration<double>(packed-started).count();
   io+=std::chrono::duration<double>(Clock::now()-packed).count();
  }
  c.push(c.ready,move(b));if(stop)break;

 }
 if(spool>=0)fprintf(stderr,"stream_owner side=%u calls=%llu bytes=%llu rows=%llu compact=%llu small=%llu format=%.5f write=%.5f\n",side,(unsigned long long)calls,(unsigned long long)position,(unsigned long long)rows,(unsigned long long)compact,(unsigned long long)small,format,io);
 if(fd>=0)close(fd);

} catch(const std::exception& e){if(spool>=0)fqinput::error(side,e.what());fail(e.what());}

View line(const char*& p,const char* end){
 auto e=(const char*)memchr(p,10,end-p);if(!e)fail("missing newline");View s(p,e-p);p=e+1;return s;
}
size_t token_end(View h){
 size_t i=0;
 for(;i+32<=h.size();i+=32){
  auto data=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(h.data()+i));
  auto ws=_mm256_or_si256(_mm256_cmpeq_epi8(data,_mm256_set1_epi8(32)),_mm256_cmpeq_epi8(data,_mm256_set1_epi8(9)));
  unsigned mask=_mm256_movemask_epi8(ws);if(mask)return i+__builtin_ctz(mask);
 }
 for(;i<h.size();++i)if(h[i]==' '||h[i]=='\t')break;
 return i;
}
struct Record{View id,seq,qual,header;};

#include "input-check.hpp"
Record checked_record(View h,View s,View sep,View q,unsigned side=0,size_t number=0,bool certified=false){
 size_t split=token_end(h);
 if(side)input_guard::inspect(h,s,sep,q,split,side,number,certified);
 if(h.empty()||h[0]!='@'||sep.empty()||sep[0]!='+'||q.size()!=s.size())fail("invalid record");
 auto id=h.substr(1,split-1);
 if(id.size()>=2&&id[id.size()-2]=='/'&&(id.back()=='1'||id.back()=='2'))id.remove_suffix(2);
 if(id.empty())fail("empty ID");return {id,s,q,h};
}
Record record(const char*& p,const char* e){
 auto h=line(p,e),s=line(p,e),sep=line(p,e),q=line(p,e);
 return checked_record(h,s,sep,q);
}
Record indexed_record(const Batch& b,size_t row,const char*& p,unsigned side,size_t number){
 auto end=b.ends.data()+4*row;const char* base=b.data.data();
 auto take=[&](uint32_t x){auto next=base+x;View v(p,size_t(next-p-1));p=next;return v;};
 auto h=take(end[0]),s=take(end[1]),sep=take(end[2]),q=take(end[3]);
 return checked_record(h,s,sep,q,side,number,!b.certified.empty()&&b.certified[row]);
}

#include <cstdlib>
#include <cstring>
static const bool write_decisions=[]{
  const auto* flag=std::getenv("FQ_PRIVATE_SKIP_REPORT");
  return !flag || std::strcmp(flag,"1")!=0;
}();
#include "emit.inc"
#include "donor.inc"
#include "guard.inc"
#include "remote-vote.inc"
#include "check-rows.hpp"
#include "preview.hpp"
#include "protect.hpp"
#include "veto.inc"
#include "epoch.inc"
#include "nominate.inc"
#include "delayed.inc"
#include "boundary.hpp"
#include "retained-overlap.inc"
#include "postvote-merge.inc"
#include "partitioned-family.hpp"
static FILE* rescues;
#include "tail.inc"
#include "discover.inc"
int main(int argc,char** argv){
 if(argc>1 && std::string_view(argv[1])=="--gzip-sample")return fqinput::prefix(argc,argv);
 if(argc!=5 && argc!=7)return 2;
 const char* compressed[2]={"",""};
 int spool[2]={-1,-1};
 if(argc==7)for(int j=0;j<2;++j){
   compressed[j]=argv[5+j];
   if(!*compressed[j])continue;
   spool[j]=open(argv[1+j],O_CREAT|O_EXCL|O_WRONLY|O_CLOEXEC,0600);
   if(spool[j]<0)fail("creating temporary reads");
 }
 View a2=argv[3];if(a2.size()<12)return 2;
 EarlierDonors earlier;int donor_fd[2]={open(argv[1],O_RDONLY),open(argv[2],O_RDONLY)};if(donor_fd[0]<0||donor_fd[1]<0)fail("donor input");
 size_t final_emitted,final_rows,final_bases;{
 rescues=fopen((string(argv[4])+"/rescues.bin").c_str(),"wbx");if(!rescues)fail("rescue log open");Sink out(argv[4],donor_fd);
 const size_t slots=(spool[0]<0 && spool[1]<0)?plain_slots:gzip_slots;
 Channel x(slots),y(slots);

 thread t1(loader,ref(x),argv[1],compressed[0],spool[0],1),t2(loader,ref(y),argv[2],compressed[1],spool[1],2);
 using Timer=chrono::steady_clock;
 auto started=Timer::now();array<array<double,5>,plain_slots> timers{};
 mutex claim;bool end=false;size_t tickets=0;atomic<size_t> emitted{0};atomic<size_t> rows{0},bases{0};vector<thread> workers;
 for(size_t k=0;k<slots;k++)workers.emplace_back([&,k]{
  size_t r=0,total=0,nout=0;array<string,5> output;
 ar::adapter_set adapters{{"AGATCGGAAGAGCACACGTCTGAACTCCAG",string(a2)}};
 ar::sequence_aligner aligner(adapters,ar::simd::instruction_set::avx2,.08);aligner.set_min_overlap(11);aligner.set_merge_threshold(11);ar::sequence_merger merger;
  for(;;){auto tick=Timer::now();auto record=[&](unsigned j){auto t=Timer::now();timers[k][j]+=chrono::duration<double>(t-tick).count();tick=t;};Batch a,b;size_t order;{lock_guard g(claim);if(end)break;order=tickets++;a=x.pop(x.ready);b=y.pop(y.ready);if(a.rows!=b.rows)fail("pair count mismatch");if(!a.rows){end=true;break;}}
   record(0);auto p=(const char*)a.data.data(),e=p+a.end,q=(const char*)b.data.data(),f=q+b.end;
   auto table=make_shared<FamilyBatch>(order);table->base[0]=a.offset;table->base[1]=b.offset;thread_local vector<pair<Record,Record>> input;

   thread_local vector<size_t> spans;spans.clear();input.clear();
   for(size_t j=0;j<a.rows;j++){
    const char* xp=p;const char* yp=q;const size_t number=order*chunk+j+1;auto u=indexed_record(a,j,p,1,number),v=indexed_record(b,j,q,2,number);if(u.id!=v.id)input_guard::error(2,number,"The mate IDs differ. Check the file order and pairing.");
    input.emplace_back(u,v);KeyRow key;uint32_t sum=0;auto span=certify_span(u,v,a2.substr(0,12),sum);spans.push_back(span);
    if(p-xp<=4096&&q-yp<=4096&&donor_key(u,v,a2,span,key.key)){
      key.eligible=true;key.loc={{{a.address(j),uint16_t(p-xp)},{b.address(j),uint16_t(q-yp)}}};
    }
    if(key.eligible&&span!=View::npos){key.loc.mate[0].span=static_cast<uint16_t>(span);key.loc.mate[0].sum=sum;}
    table->put(j,key);
   }
   record(1);auto snapshot=earlier.publish(table);record(2);
   EvidenceBlock evidence;evidence.family=table;local_evidence=&evidence;
   for(auto& channel:output)channel.clear();
   for(size_t j=0;j<a.rows;j++){auto& [u,v]=input[j];
    focal_rescued=false;const size_t o1=output[2].size(),o2=output[3].size();const size_t start=output[0].size();bool agreed=render(u,v,spans[j],output[0],output[1],evidence);if(agreed){++nout;size_t changed=View::npos;audit_direct(snapshot,order*chunk+j,table->rows[j],u,a2,donor_fd,output[0],start,changed);}
    else {fallback(u,v,aligner,merger,a2,output,donor_fd,snapshot,table->rows[j],order*chunk+j);}
    uint64_t k1=0,k2=0;
    const bool paired=output[2].size()>o1&&output[3].size()>o2;
    const bool has_key=encode_anchor(u.seq,k1)&&encode_anchor(v.seq,k2);
    if(output[0].size()!=start){AnchorRow t{};t.k1=k1;t.k2=k2;const bool enc=has_key;{t.raw1=a.address(j);t.raw2=b.address(j);if(agreed) {
      t.primary=evidence.last_sequence;
      t.length=static_cast<uint32_t>(spans[j]);
     } else {
      const auto seq=output[0].find('\n',start)+1;
      const auto end=output[0].find('\n',seq);
      if(!seq || end==string::npos || end>UINT32_MAX || end+(end-seq)+3>=output[0].size())
       fail("merged FASTQ span");
      t.primary=seq;
      t.length=static_cast<uint32_t>(end-seq);
     }nominate_merged(evidence,u,v,output[0],t.primary,t.length);if(enc && focal_rescued && fwrite(&t,sizeof(t),1,rescues)!=1)fail("rescue index");if(enc)evidence.anchors.push_back(t);else{t.k1=t.k2=0;evidence.exceptions.push_back(t);}}}
    if(paired){
      short_join::Proposal q{};
      if(short_join::candidate(u.seq,u.qual,v.seq,v.qual,q)||short_join::span_candidate(u.seq,v.seq,q)){
        q.before=start;q.left=o1;
        evidence.preview.joins.push_back(q);

      }
    }
    if(paired){nominate_pair(evidence,u,v,output,o1,o2);if(wants_vote(output[2],o1,output[3],o2))evidence.vote_refs.push_back({o1,o2});if(has_key)evidence.unmerged_refs.push_back({k1,k2,a.address(j),b.address(j),o1,o2});else {evidence.extra_refs.push_back({o1,o2});evidence.other.push_back({o1,a.address(j),b.address(j)});}}
    if(u.seq.size()>=20&&v.seq.size()>=20){if(!has_key){array<uint64_t,9> z{};z[0]=a.address(j);z[1]=b.address(j);z[2]=paired?o1:UINT64_MAX;z[3]=paired?o2:UINT64_MAX;memcpy(z.data()+4,u.seq.data(),20);memcpy((char*)(z.data()+4)+20,v.seq.data(),20);evidence.exceptional.push_back(z);}}
    total+=u.seq.size()+v.seq.size();}
   if(p!=e||q!=f)fail("invalid chunk");r+=a.rows;input.clear();x.push(x.free,move(a));y.push(y.free,move(b));record(3);
   out.put(order,output,move(evidence));record(4);
  }emitted+=nout;rows+=r;bases+=total;
 });
 for(auto& t:workers)t.join();t1.join();t2.join();for(int fd:spool)if(fd>=0&&close(fd))fail("closing backing");x.free.clear();y.free.clear();x.ready.clear();y.ready.clear();auto drained=Timer::now();out.finish(argv[4],donor_fd);
 auto ended=Timer::now();array<double,5> totals{};
 for(const auto& worker:timers)for(unsigned j=0;j<5;++j)totals[j]+=worker[j];
 fprintf(stderr,"stream_profile active=%.4f finish=%.4f input=%.4f pack=%.4f barrier=%.4f render=%.4f place=%.4f\n",
 chrono::duration<double>(drained-started).count(),chrono::duration<double>(ended-drained).count(),
 totals[0],totals[1],totals[2],totals[3],totals[4]);
final_emitted=emitted;final_rows=rows;final_bases=bases;}cout<<final_emitted<<'\t'<<final_rows<<'\t'<<final_bases<<'\n';
}
namespace adapterremoval{void terminate_on_bug(std::string_view s){std::cerr<<s<<'\n';std::abort();}}
