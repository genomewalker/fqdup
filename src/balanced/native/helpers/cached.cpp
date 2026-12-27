#include "backing.hpp"
#include <bits/stdc++.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include "packed.hpp"
using namespace std;
void require(bool b){if(!b)throw runtime_error("invalid input");}
struct FinalWindow {
 int fd;size_t bytes,base=0,size=0;char*data=nullptr;
 explicit FinalWindow(int f):fd(f){struct stat s;require(!fstat(fd,&s));bytes=s.st_size;}
 ~FinalWindow(){if(data)munmap(data,size);}
 const char* at(size_t off,size_t len){
  require(off<=bytes && len<=bytes-off);
  if(!data || off<base || off+len>base+size){
   if(data)require(!munmap(data,size));
   base=off/65536*65536;size=min(bytes-base,max(size_t(1<<20),off+len-base));
   data=(char*)mmap(nullptr,size,PROT_READ,MAP_PRIVATE,fd,base);require(data!=MAP_FAILED);
  }
  return data+(off-base);
 }
};
// Merged reads are immutable between F and the end of lookup. Keep one
// address range, dropping old page translations as each worker advances.
// An adjacent worker can fault the same page back without changing data.
struct SharedMerged {
 int fd; size_t bytes; char *base=nullptr;
 explicit SharedMerged(const char *path):fd(open(path,O_RDONLY)){
  struct stat st{};require(fd>=0&&!fstat(fd,&st)&&st.st_size>=0);bytes=st.st_size;
  if(bytes && sysconf(_SC_PAGESIZE)==4096){
   void *p=mmap(nullptr,bytes,PROT_READ,MAP_PRIVATE,fd,0);
   if(p!=MAP_FAILED)base=static_cast<char*>(p);
  }
 }
 ~SharedMerged(){if(base)munmap(base,bytes);close(fd);}
};
struct MergedCursor {
 SharedMerged& region;
 FinalWindow fallback;
 size_t begin=0,end=0;
 explicit MergedCursor(SharedMerged& r):region(r),fallback(r.fd){}
 void drop(){
  if(end>begin)require(!madvise(region.base+begin,end-begin,MADV_DONTNEED));
  begin=end=0;
 }
 const char *at(size_t off,size_t len){
  if(!region.base)return fallback.at(off,len);
  require(off<=region.bytes&&len<=region.bytes-off);
  if(off<begin || off+len>end){
   drop();begin=off & ~size_t(4095);
   end=begin+min(region.bytes-begin,max(size_t(1<<20),off-begin+len));
  }
  return region.base+off;
 }
};
// Sparse raw targets only need a four-line view or a complete packed
// record. Reuse a private buffer per input and keep the original grow loop.
struct RawWindow {
 int fd;size_t bytes,base=0,size=0;vector<char> buf;
 explicit RawWindow(int f):fd(f){struct stat st{};require(fd>=0&&!fstat(fd,&st)&&st.st_size>=0);bytes=st.st_size;}
 const char* at(size_t off,size_t len){
  require(off<=bytes&&len<=bytes-off);
  if(buf.empty()||off<base||off+len>base+size){
   base=off;size=len;buf.resize(size);
   for(size_t used=0;used<size;){
    ssize_t n=pread(fd,buf.data()+used,size-used,base+used);
    if(n<0&&errno==EINTR)continue;require(n>0);used+=size_t(n);
   }
  }
  return buf.data()+off-base;
 }
};
struct File{int fd;RawWindow win;backing::Record decoded;File(const char* p):fd(open(p,O_RDONLY)),win(fd){require(fd>=0);}~File(){close(fd);}};
struct Raw {string_view id,seq,qual;};
Raw get(File& f,size_t off){
 for(size_t span=512;;span*=2){require(off<f.win.bytes);size_t n=min(span,f.win.bytes-off);string_view buf(f.win.at(off,n),n);
 if(backing::coded(buf)){
   if(!backing::complete(buf)){require(n==span && n<f.win.bytes-off);continue;}
   buf=f.decoded.materialize(buf);
 }
 auto h=buf.find('\n'),e=buf.find('\n',h==buf.npos?h:h+1),p=buf.find('\n',e==buf.npos?e:e+1),q=buf.find('\n',p==buf.npos?p:p+1);
 if(q!=buf.npos){require(buf.front()=='@'&&buf[e+1]=='+'&&q-p==e-h);auto name=buf.substr(1,h-1);return {name.substr(0,name.find_first_of(" \t")),buf.substr(h+1,e-h-1),buf.substr(p+1,q-p-1)};}require(!backing::coded({f.win.at(off,1),1}) && n==span && n<f.win.bytes-off);}
}
string_view pair_id(string_view name){
 if(name.ends_with("/1")||name.ends_with("/2")) name.remove_suffix(2);
 return name;
}
struct Q{string id;unsigned j;char old;int code;bool done=false;};
struct Hash{using is_transparent=void;size_t operator()(string_view s)const{return hash<string_view>{}(s);}};
#include "range.hpp"
using Mark=compact_anchor::Mark;
struct Job{string path;bool canonical;Mark first,last;uint64_t start;};
struct Hit{uint64_t row;unsigned q;string id;};
int main(int argc,char**argv){
 require(argc==6);ifstream input(argv[1]);require(bool(input));vector<Q> qs;unordered_map<string,vector<unsigned>,Hash,equal_to<>> keys;unordered_set<unsigned> lengths;string id,seq;char old,alt;unsigned j;
 while(input>>id>>j>>seq>>old>>alt){require(seq.at(j)==old&&old!=alt);int code=string_view("ACGT").find(old);require(code>=0&&code<=3);unsigned i=qs.size();qs.push_back({id,j,old,code});lengths.insert(seq.size());for(char c:string("ACGTN")){seq[j]=c;keys[seq].push_back(i);}}
#include "filter.inc"
 require(input.eof());vector<Job> jobs;uint64_t start=0;
 for(auto name:{"anchors.packed","exception.packed"}){
 string path=string(argv[2])+"/"+name;ifstream in(path+".ranges",ios::binary);Mark prev{},m{};require(bool(in.read((char*)&prev,sizeof prev))&&prev.row==0&&prev.offset==8);
 while(in.read((char*)&m,sizeof m)){require(m.row>prev.row&&m.offset>prev.offset);jobs.push_back({path,name==string_view("anchors.packed"),prev,m,start});prev=m;}require(in.eof()&&in.gcount()==0);start+=prev.row;
 ifstream anchor(path,ios::binary);anchor.seekg(prev.offset);uint64_t terminator=1;require(bool(anchor.read((char*)&terminator,8))&&terminator==0&&anchor.peek()==EOF);
 }
 const unsigned workers=max(1u,min(8u,unsigned(jobs.size())));vector<thread> threads;vector<vector<Hit>> found(workers);atomic<unsigned> next{0};vector<atomic<uint64_t>> best(qs.size());for(auto& x:best)x.store(UINT64_MAX);vector<exception_ptr> errors(workers);
#include "group-build.inc"
 SharedMerged shared(argv[3]);
 const auto& lookup=grouped;const auto& lens=lengths;
 for(unsigned w=0;w<workers;w++)threads.emplace_back([&,w](){try{
 struct CacheSlot{unsigned id=UINT_MAX;uint64_t a=0,b=0;vector<unsigned> which;};array<CacheSlot,128> joinCache;
 vector<uint64_t> closed(groupCount,UINT64_MAX);
 MergedCursor merged(shared);File a(argv[4]),b(argv[5]);for(;;){unsigned n=next.fetch_add(1);if(n>=jobs.size())break;auto&job=jobs[n];
 compact_anchor::readrange(job.path,job.first,job.last,[&](const AnchorRow&r,uint64_t local){
 if(!lens.count(r.length))return;auto seq=string_view(merged.at(r.primary,r.length),r.length);auto tag=signature(seq);if(!(mask[tag>>6]&(uint64_t(1)<<(tag&63))))return;auto it=lookup.find(seq);if(it==lookup.end())return;
 bool read=false;Raw x,y;uint64_t row=job.start+local;
#include "cached-loop.inc"
 merged.drop();
 }catch(...){errors[w]=current_exception();}});for(auto&t:threads)t.join();for(auto&e:errors)if(e)rethrow_exception(e);
 vector<Hit> hits;for(auto&v:found)for(auto&h:v)if(best[h.q].load()==h.row)hits.push_back(move(h));
 sort(hits.begin(),hits.end(),[](auto&a,auto&b){return tie(a.row,a.q)<tie(b.row,b.q);});for(auto&h:hits)cout<<qs[h.q].id<<' '<<qs[h.q].j<<' '<<h.id<<'\n';
}
